// =========================================================================
// GVMC VISAKHAPATNAM SOLAR POWER SITE SUITABILITY DSS (2001 - 2026)
// Web App Only: 6-Factor AHP (0-1 Normalized) • Split-Panel Swipe
// 25-Yr OLS Trend • Auto-Loading Diagnostics + 3 Interactive Charts
// =========================================================================

// 1. STUDY AREA BOUNDARY (GVMC Wards Asset — lowercase 'projects/')
var wards = ee.FeatureCollection('projects/silver-binder-502416-p9/assets/OSMGVMCWards');
var aoi = wards.geometry();

// 2. STATIC TERRAIN FACTORS (SRTM 30m, normalized 0 = Poor, 1 = Ideal)
// Kept unclipped here for faster point diagnostics and lower memory usage
var srtm = ee.Image('USGS/SRTMGL1_003').select('elevation');
var slope = ee.Terrain.slope(srtm).rename('slope');
var aspect = ee.Terrain.aspect(srtm).rename('aspect');

// Slope score: 0° = 1.00, 20°+ = 0.00
var slopeScore = ee.Image(1)
  .subtract(slope.divide(20))
  .clamp(0, 1)
  .rename('slope_s');

// Aspect score: Flat or South (180°) = 1.00, E/W = 0.50, North (0°/360°) = 0.00
var aspectScore = aspect.subtract(180)
  .multiply(Math.PI / 180)
  .cos()
  .add(1)
  .divide(2)
  .where(slope.lt(2), 1.0)
  .clamp(0, 1)
  .rename('aspect_s');

// 3. GHSL HELPER & CACHE (5-year epochs: 2000–2030)
var ghslCache = {};
function nearestGhslEpoch(year) {
  var epochs = [2000, 2005, 2010, 2015, 2020, 2025, 2030];
  var best = epochs[0];
  var minDiff = Math.abs(year - best);
  for (var i = 1; i < epochs.length; i++) {
    var d = Math.abs(year - epochs[i]);
    if (d < minDiff) {
      minDiff = d;
      best = epochs[i];
    }
  }
  return best;
}

function getGhslGridScore(year) {
  var epoch = nearestGhslEpoch(year);
  if (!ghslCache[epoch]) {
    var built = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/' + epoch)
      .select('built_surface')
      .unmask(0);
    var builtNear = built.focalMean({radius: 3000, units: 'meters'});
    // Rewards open land near towns/grid lines; penalizes dense urban core
    ghslCache[epoch] = builtNear.subtract(20).divide(230).clamp(0, 1)
      .multiply(0.7).add(0.3)
      .where(built.gt(1500), 0.05)
      .rename('grid_s');
  }
  return ghslCache[epoch];
}

// 4. BUILD ANNUAL 6-FACTOR IMAGE (0-1 normalized, unclipped)
function getAnnualFactors(year) {
  // F1: Solar Irradiance (ERA5-Land monthly sum J/m^2)
  var solarCol = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR')
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(year, year, 'year'))
    .select('surface_solar_radiation_downwards_sum');

  var solarMeanJ = ee.Image(ee.Algorithms.If(
    solarCol.size().gt(0),
    solarCol.mean(),
    ee.Image.constant(0).selfMask().rename('surface_solar_radiation_downwards_sum')
  ));
  // Mean daily kWh/m^2/day & annualized kWh/m^2/yr (avoids partial-year dip in 2026)
  var solarKwh = solarMeanJ.divide(3600000 * 30.4375).rename('solar_kwh');
  var solarYr = solarMeanJ.multiply(12).divide(3600000).rename('solar_yr');
  var solarScore = solarKwh.subtract(4.2).divide(1.5).clamp(0, 1).rename('solar_s');

  // F3: Land Cover (MODIS MCD12Q1 available 2001-2024; newer years use 2024)
  var lcYear = Math.min(Math.max(year, 2001), 2024);
  var lc = ee.ImageCollection('MODIS/061/MCD12Q1')
    .filter(ee.Filter.calendarRange(lcYear, lcYear, 'year'))
    .first()
    .select('LC_Type1');
  var lcScore = lc.remap(
    [1,    2,    3,    4,    5,    6,    7,    8,    9,    10,   11,   12,   13,   14,   15,   16,   17],
    [0.10, 0.10, 0.10, 0.10, 0.10, 0.80, 0.80, 0.60, 0.60, 1.00, 0.10, 0.40, 0.25, 0.60, 0.10, 1.00, 0.00],
    0.10
  ).rename('lc_s');
  var waterMask = lc.neq(17);

  // F4: Grid / Urban-Edge Proxy (cached GHSL)
  var gridScore = getGhslGridScore(year);

  // F6: Daytime LST Thermal Efficiency (MOD11A2 scaled K -> Celsius)
  var lstCol = ee.ImageCollection('MODIS/061/MOD11A2')
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(year, year, 'year'))
    .select('LST_Day_1km');
  var lstC = ee.Image(ee.Algorithms.If(
    lstCol.size().gt(0),
    lstCol.mean().multiply(0.02).subtract(273.15),
    ee.Image.constant(0).selfMask().rename('LST_Day_1km')
  )).rename('lst_c');
  // 25°C = 1.00 (cooler = more efficient PV), 40°C+ = 0.00
  var lstScore = ee.Image(40).subtract(lstC).divide(15).clamp(0, 1).rename('lst_s');

  return ee.Image.cat([
    solarScore, slopeScore, lcScore, gridScore, aspectScore, lstScore,
    solarKwh, solarYr, slope, aspect, lstC
  ]).updateMask(waterMask);
}

var defaultWeights = {
  solar: 0.32,
  slope: 0.22,
  lc: 0.18,
  grid: 0.12,
  aspect: 0.10,
  lst: 0.06
};

function computeSSI(year, weights) {
  weights = weights || defaultWeights;
  var total = weights.solar + weights.slope + weights.lc +
              weights.grid + weights.aspect + weights.lst;
  var f = getAnnualFactors(year);
  var ssi = f.select('solar_s').multiply(weights.solar / total)
    .add(f.select('slope_s').multiply(weights.slope / total))
    .add(f.select('lc_s').multiply(weights.lc / total))
    .add(f.select('grid_s').multiply(weights.grid / total))
    .add(f.select('aspect_s').multiply(weights.aspect / total))
    .add(f.select('lst_s').multiply(weights.lst / total))
    .rename('ssi');
  return f.addBands(ssi);
}

// Reclassify continuous 0-1 SSI into 5 discrete zones (1..5)
function classifySSI(ssi) {
  return ee.Image(1)
    .where(ssi.gte(0.45), 2)
    .where(ssi.gte(0.55), 3)
    .where(ssi.gte(0.65), 4)
    .where(ssi.gte(0.73), 5)
    .updateMask(ssi.mask())
    .rename('zone');
}

// 25-Yr OLS Trend across 6 sample years (total change on 0-1 scale)
function computeOlsTrend(weights) {
  var sampleYears = [2001, 2006, 2011, 2016, 2021, 2026];
  var col = ee.ImageCollection(sampleYears.map(function(y) {
    var img = computeSSI(y, weights).select('ssi').toFloat();
    return ee.Image.constant(y).toFloat().rename('year').addBands(img);
  }));
  return col.reduce(ee.Reducer.linearFit()).select('scale').multiply(25).clip(aoi);
}

// 5. VISUALIZATION PALETTES & WARD OUTLINES
var zoneVis = {
  min: 1,
  max: 5,
  palette: ['#d73027', '#fc8d59', '#fee08b', '#91cf60', '#1a9850']
};
var trendVis = {
  min: -0.15,
  max: 0.15,
  palette: ['#b2182b', '#f7f7f7', '#2166ac']
};
var wardOutline = wards.style({color: '1e293b', fillColor: '00000000', width: 1.0});

// 6. INITIAL STATE
var yearsList = [];
for (var y = 2001; y <= 2026; y++) {
  yearsList.push(String(y));
}
var lastClickCoords = null;

// 7. BUILD SPLIT-PANEL MAPS
var leftMap = ui.Map();
var rightMap = ui.Map();
leftMap.setOptions('HYBRID');
rightMap.setOptions('HYBRID');
ui.Map.Linker([leftMap, rightMap]);

var splitPanel = ui.SplitPanel({
  firstPanel: leftMap,
  secondPanel: rightMap,
  wipe: true,
  style: {stretch: 'both'}
});

var leftLabel = ui.Label('2001 AHP Zones', {
  position: 'top-left',
  fontWeight: 'bold',
  backgroundColor: 'rgba(0,0,0,0.65)',
  color: 'white',
  padding: '5px 8px',
  margin: '10px'
});
var rightLabel = ui.Label('2026 AHP Zones', {
  position: 'top-right',
  fontWeight: 'bold',
  backgroundColor: 'rgba(0,0,0,0.65)',
  color: 'white',
  padding: '5px 8px',
  margin: '10px'
});
leftMap.add(leftLabel);
rightMap.add(rightLabel);

// 8. SIDEBAR UI
var sidebar = ui.Panel({
  style: {width: '360px', padding: '12px', backgroundColor: '#f8fafc'}
});

sidebar.add(ui.Label('GVMC Solar Suitability DSS', {
  fontWeight: 'bold',
  fontSize: '18px',
  color: '#0f172a',
  margin: '0 0 2px 0'
}));
sidebar.add(ui.Label('6-Factor AHP • 25-Yr OLS Trend • Ward-Level PV Screening (2001–2026)', {
  fontSize: '11px',
  color: '#475569',
  margin: '0 0 12px 0'
}));

// Mode selector
sidebar.add(ui.Label('1. Analytical Layer Mode', {fontWeight: 'bold', fontSize: '12px'}));
var modeSelect = ui.Select({
  items: ['5-Class Suitability Zones', '25-Yr OLS Trend (2001–2026)'],
  value: '5-Class Suitability Zones',
  style: {stretch: 'horizontal', margin: '0 0 10px 0'}
});
sidebar.add(modeSelect);

// Year selectors
var leftYearSelect = ui.Select({items: yearsList, value: '2001', style: {width: '125px'}});
var rightYearSelect = ui.Select({items: yearsList, value: '2026', style: {width: '125px'}});
sidebar.add(ui.Panel([
  ui.Panel([ui.Label('Left Year', {fontSize: '11px', color: '#475569'}), leftYearSelect]),
  ui.Panel([ui.Label('Right Year', {fontSize: '11px', color: '#475569'}), rightYearSelect])
], ui.Panel.Layout.Flow('horizontal'), {margin: '0 0 10px 0'}));

// Quick-Jump Case Studies
sidebar.add(ui.Label('2. Quick-Jump Case Studies', {fontWeight: 'bold', fontSize: '12px'}));
var hotspots = {
  'GVMC Overview':                  null,
  'Gajuwaka (Industrial Belt)':     [83.2167, 17.7000, 12],
  'Pendurthi (Suburban Corridor)':  [83.1943, 17.7977, 12],
  'Bheemunipatnam (Coastal North)': [83.4525, 17.8889, 12]
};
var hotspotSelect = ui.Select({
  items: Object.keys(hotspots),
  placeholder: 'Fly to a GVMC hotspot...',
  style: {stretch: 'horizontal', margin: '0 0 10px 0'},
  onChange: function(name) {
    var loc = hotspots[name];
    if (loc === null) {
      leftMap.centerObject(aoi);
    } else {
      leftMap.setCenter(loc[0], loc[1], loc[2]);
    }
  }
});
sidebar.add(hotspotSelect);

// Legend Panel
var legendPanel = ui.Panel({
  style: {padding: '8px', backgroundColor: 'white', border: '1px solid #cbd5e1', margin: '0 0 10px 0'}
});
function renderLegend(mode) {
  legendPanel.clear();
  if (mode === '5-Class Suitability Zones') {
    legendPanel.add(ui.Label('Solar Suitability Index (SSI, 0–1)', {fontWeight: 'bold', fontSize: '11px'}));
    var labels = [
      'Very Low (< 0.45)',
      'Low (0.45 – 0.55)',
      'Moderate (0.55 – 0.65)',
      'High (0.65 – 0.73)',
      'Very High (≥ 0.73)'
    ];
    for (var i = 0; i < 5; i++) {
      legendPanel.add(ui.Panel([
        ui.Label('', {backgroundColor: zoneVis.palette[i], padding: '7px', margin: '0 6px 2px 0'}),
        ui.Label(labels[i], {fontSize: '11px', margin: '1px 0'})
      ], ui.Panel.Layout.Flow('horizontal')));
    }
  } else {
    legendPanel.add(ui.Label('25-Yr SSI Change (OLS Trend)', {fontWeight: 'bold', fontSize: '11px'}));
    legendPanel.add(ui.Thumbnail({
      image: ee.Image.pixelLonLat().select(0),
      params: {bbox: [0, 0, 1, 0.1], dimensions: '280x14', min: 0, max: 1, palette: trendVis.palette},
      style: {stretch: 'horizontal', margin: '4px 0'}
    }));
    legendPanel.add(ui.Panel([
      ui.Label('-0.15 (Decline)', {fontSize: '10px', stretch: 'horizontal', textAlign: 'left'}),
      ui.Label('0.00 (Stable)', {fontSize: '10px', stretch: 'horizontal', textAlign: 'center'}),
      ui.Label('+0.15 (Gain)', {fontSize: '10px', stretch: 'horizontal', textAlign: 'right'})
    ], ui.Panel.Layout.Flow('horizontal'), {stretch: 'horizontal'}));
  }
}
sidebar.add(legendPanel);

// Collapsible AHP Weight Sliders
var slidersPanel = ui.Panel({
  style: {shown: false, padding: '6px', backgroundColor: 'white', border: '1px solid #cbd5e1'}
});
var toggleWeightsBtn = ui.Button({
  label: 'Adjust AHP Weights (Sensitivity Analysis) ▾',
  style: {stretch: 'horizontal', margin: '0 0 4px 0'},
  onClick: function() {
    var shown = !slidersPanel.style().get('shown');
    slidersPanel.style().set('shown', shown);
    toggleWeightsBtn.setLabel('Adjust AHP Weights (Sensitivity Analysis) ' + (shown ? '▴' : '▾'));
  }
});
function makeSlider(label, val) {
  var s = ui.Slider({min: 0, max: 1, value: val, step: 0.02, style: {stretch: 'horizontal'}});
  slidersPanel.add(ui.Label(label, {fontSize: '11px', margin: '4px 0 0 0'}));
  slidersPanel.add(s);
  return s;
}
var sSolar  = makeSlider('Solar Irradiance (ERA5-Land)', defaultWeights.solar);
var sSlope  = makeSlider('Slope (SRTM)', defaultWeights.slope);
var sLc     = makeSlider('Land Cover (MODIS)', defaultWeights.lc);
var sGrid   = makeSlider('Grid / Urban-Edge Proxy (GHSL)', defaultWeights.grid);
var sAspect = makeSlider('Aspect / Orientation (SRTM)', defaultWeights.aspect);
var sLst    = makeSlider('Thermal Efficiency / LST (MODIS)', defaultWeights.lst);

function getCurrentWeights() {
  var w = {
    solar: sSolar.getValue(),
    slope: sSlope.getValue(),
    lc: sLc.getValue(),
    grid: sGrid.getValue(),
    aspect: sAspect.getValue(),
    lst: sLst.getValue()
  };
  var sum = w.solar + w.slope + w.lc + w.grid + w.aspect + w.lst;
  return sum > 0 ? w : defaultWeights;
}
var applyWeightsBtn = ui.Button({
  label: 'Apply Weights & Refresh Map',
  style: {stretch: 'horizontal', margin: '6px 0 2px 0'}
});
slidersPanel.add(applyWeightsBtn);
sidebar.add(toggleWeightsBtn);
sidebar.add(slidersPanel);

// Area Calculator Button & Output
var areaOutput = ui.Panel({style: {margin: '4px 0 8px 0'}});
var areaBtn = ui.Button({
  label: 'Calculate GVMC Zone Area (sq km)',
  style: {stretch: 'horizontal', margin: '6px 0 2px 0'},
  onClick: function() {
    areaOutput.clear();
    areaOutput.add(ui.Label('Computing Right Year zone areas...', {fontSize: '11px', color: '#475569'}));
    var rYear = parseInt(rightYearSelect.getValue(), 10);
    var zones = classifySSI(computeSSI(rYear, getCurrentWeights()).select('ssi'));
    var areaImg = ee.Image.pixelArea().divide(1e6).rename('area_km2').addBands(zones);
    var stats = areaImg.reduceRegion({
      reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'zone'}),
      geometry: aoi,
      scale: 250,
      maxPixels: 1e9,
      bestEffort: true,
      tileScale: 8
    });
    stats.get('groups').evaluate(function(groups, err) {
      areaOutput.clear();
      if (err || !groups) {
        if (err) { print('Area error:', err); }
        areaOutput.add(ui.Label('Could not compute area. Try again.', {fontSize: '11px', color: '#b91c1c'}));
        return;
      }
      var names = {1: 'Very Low', 2: 'Low', 3: 'Moderate', 4: 'High', 5: 'Very High'};
      areaOutput.add(ui.Label('GVMC Area Breakdown (' + rYear + ', approx. km²):', {fontWeight: 'bold', fontSize: '11px'}));
      groups.forEach(function(g) {
        areaOutput.add(ui.Label('• ' + (names[g.zone] || 'Zone ' + g.zone) + ': ' + g.sum.toFixed(1) + ' km²', {fontSize: '11px'}));
      });
    });
  }
});
sidebar.add(areaBtn);
sidebar.add(areaOutput);

// Click-Anywhere Diagnostics Panel
var diagPanel = ui.Panel({
  style: {padding: '8px', backgroundColor: 'white', border: '1px solid #cbd5e1', margin: '4px 0 12px 0'}
});
diagPanel.add(ui.Label(
  'Loading initial diagnostics... Scroll down to view all 3 charts.',
  {fontSize: '11px', color: '#475569'}
));
sidebar.add(diagPanel);

// 9. UPDATE MAPS FUNCTION (clips only for final map display)
function updateMaps() {
  var mode = modeSelect.getValue();
  var lYear = parseInt(leftYearSelect.getValue(), 10);
  var rYear = parseInt(rightYearSelect.getValue(), 10);
  var weights = getCurrentWeights();
  renderLegend(mode);

  if (mode === '5-Class Suitability Zones') {
    var leftZones = classifySSI(computeSSI(lYear, weights).select('ssi')).clip(aoi);
    var rightZones = classifySSI(computeSSI(rYear, weights).select('ssi')).clip(aoi);
    leftMap.layers().reset([
      ui.Map.Layer(leftZones, zoneVis, lYear + ' Solar Suitability'),
      ui.Map.Layer(wardOutline, {}, 'GVMC Ward Boundaries')
    ]);
    rightMap.layers().reset([
      ui.Map.Layer(rightZones, zoneVis, rYear + ' Solar Suitability'),
      ui.Map.Layer(wardOutline, {}, 'GVMC Ward Boundaries')
    ]);
    leftLabel.setValue(lYear + ' AHP Zones');
    rightLabel.setValue(rYear + ' AHP Zones');
  } else {
    var rightZonesRef = classifySSI(computeSSI(rYear, weights).select('ssi')).clip(aoi);
    var trendImg = computeOlsTrend(weights);
    leftMap.layers().reset([
      ui.Map.Layer(trendImg, trendVis, '25-Yr OLS Trend'),
      ui.Map.Layer(wardOutline, {}, 'GVMC Ward Boundaries')
    ]);
    rightMap.layers().reset([
      ui.Map.Layer(rightZonesRef, zoneVis, rYear + ' AHP Zones'),
      ui.Map.Layer(wardOutline, {}, 'GVMC Ward Boundaries')
    ]);
    leftLabel.setValue('25-Yr OLS Trend');
    rightLabel.setValue(rYear + ' AHP Zones');
  }
}

// Helper: find readable ward name from common attribute columns
function getWardLabel(props) {
  if (!props) { return null; }
  var keys = ['name', 'Name', 'NAME', 'WARD_NAME', 'Ward_Name', 'ward_name', 'WARD_NO', 'Ward_No', 'ward_no', 'ref', 'WARD'];
  for (var i = 0; i < keys.length; i++) {
    if (props[keys[i]] !== undefined && props[keys[i]] !== null && String(props[keys[i]]).trim() !== '') {
      return String(props[keys[i]]);
    }
  }
  return null;
}

// Helper: format lat/lon like "17.8198°N, 83.3631°E"
function formatCoords(lat, lon) {
  var ns = lat >= 0 ? '°N' : '°S';
  var ew = lon >= 0 ? '°E' : '°W';
  return Math.abs(lat).toFixed(4) + ns + ', ' + Math.abs(lon).toFixed(4) + ew;
}

// Helper: client-side linear OLS regression over valid points
function computeOLS(points) {
  var n = points.length;
  if (n < 2) { return null; }
  var sumX = 0;
  var sumY = 0;
  for (var i = 0; i < n; i++) {
    sumX += points[i].year;
    sumY += points[i].val;
  }
  var meanX = sumX / n;
  var meanY = sumY / n;
  var num = 0;
  var den = 0;
  for (var j = 0; j < n; j++) {
    var dx = points[j].year - meanX;
    num += dx * (points[j].val - meanY);
    den += dx * dx;
  }
  if (den === 0) { return null; }
  var slopeVal = num / den;
  var intercept = meanY - slopeVal * meanX;
  return {slope: slopeVal, intercept: intercept, perDecade: slopeVal * 10};
}

// 10. CLICK HANDLER — SUMMARY HEADER + ALL 3 DIAGNOSTIC CHARTS
function handleMapClick(coords) {
  lastClickCoords = {lat: coords.lat, lon: coords.lon};
  var pt = ee.Geometry.Point([coords.lon, coords.lat]);
  var lYear = parseInt(leftYearSelect.getValue(), 10);
  var rYear = parseInt(rightYearSelect.getValue(), 10);
  var weights = getCurrentWeights();

  diagPanel.clear();
  diagPanel.add(ui.Label(
    'Loading 25-year diagnostics for ' + formatCoords(coords.lat, coords.lon) + '...',
    {fontSize: '11px', color: '#475569'}
  ));

  var yearlyRequests = [];
  for (var yr = 2001; yr <= 2026; yr++) {
    var stats = computeSSI(yr, weights).reduceRegion({
      reducer: ee.Reducer.first(),
      geometry: pt,
      scale: 250
    });
    yearlyRequests.push(stats.set('year', yr));
  }

  var matchingWards = wards.filterBounds(pt);
  var wardProps = ee.Dictionary(ee.Algorithms.If(
    matchingWards.size().gt(0),
    matchingWards.first().toDictionary(),
    ee.Dictionary({})
  ));

  ee.Dictionary({
    series: ee.List(yearlyRequests),
    ward: wardProps
  }).evaluate(function(res, err) {
    diagPanel.clear();
    if (err || !res || !res.series) {
      if (err) { print('Diagnostics error:', err); }
      diagPanel.add(ui.Label(
        'Could not retrieve pixel diagnostics. Click another land pixel or check the Console.',
        {fontSize: '11px', color: '#b91c1c'}
      ));
      return;
    }

    var rows = res.series;
    var rRow = null;
    var lRow = null;
    var validSSI = [];
    var ssiMin = 1;
    var ssiMax = 0;

    for (var i = 0; i < rows.length; i++) {
      var row = rows[i];
      if (row.year === rYear) { rRow = row; }
      if (row.year === lYear) { lRow = row; }
      if (row.ssi !== null && row.ssi !== undefined) {
        validSSI.push({year: row.year, val: row.ssi});
        if (row.ssi < ssiMin) { ssiMin = row.ssi; }
        if (row.ssi > ssiMax) { ssiMax = row.ssi; }
      }
    }

    if (!rRow || rRow.ssi === null || rRow.ssi === undefined) {
      diagPanel.add(ui.Label(
        'No land data at this point (outside GVMC wards or water body). Click any colored pixel.',
        {fontSize: '11px', color: '#b91c1c'}
      ));
      return;
    }

    var ols = computeOLS(validSSI);
    var wardName = getWardLabel(res.ward);

    // Header Line 1: Selected Point (+ Ward if present)
    diagPanel.add(ui.Label(
      'Selected Point: ' + formatCoords(coords.lat, coords.lon) + (wardName ? ' (' + wardName + ')' : ''),
      {fontWeight: 'bold', fontSize: '12px', color: '#0f172a', margin: '0 0 3px 0'}
    ));

    // Header Line 2: "2001: 0.47 → 2026: 0.54 (+15.3%) | Trend: +0.007/dec"
    var summaryParts = [];
    if (lRow && lRow.ssi !== null && lRow.ssi !== undefined) {
      var pctText = '';
      if (lRow.ssi > 0) {
        var pct = ((rRow.ssi - lRow.ssi) / lRow.ssi) * 100;
        pctText = ' (' + (pct >= 0 ? '+' : '') + pct.toFixed(1) + '%)';
      }
      summaryParts.push(lYear + ': ' + lRow.ssi.toFixed(2) + ' → ' + rYear + ': ' + rRow.ssi.toFixed(2) + pctText);
    } else {
      summaryParts.push(rYear + ' SSI: ' + rRow.ssi.toFixed(2));
    }
    if (ols) {
      summaryParts.push('Trend: ' + (ols.perDecade >= 0 ? '+' : '') + ols.perDecade.toFixed(3) + '/dec');
    }
    diagPanel.add(ui.Label(summaryParts.join(' | '), {
      fontWeight: 'bold',
      fontSize: '11px',
      color: '#1e3a8a',
      margin: '0 0 8px 0'
    }));

    try {
      // --- GRAPH 1: 25-Year Solar Suitability (with OLS Trend) ---
      if (validSSI.length >= 2) {
        var lineTable = [['Year', 'SSI', 'OLS Trend']];
        for (var k = 0; k < validSSI.length; k++) {
          var ptY = validSSI[k];
          var fit = ols ? (ols.intercept + ols.slope * ptY.year) : ptY.val;
          lineTable.push([ptY.year, Number(ptY.val.toFixed(3)), Number(fit.toFixed(3))]);
        }
        var vMin = Math.max(0, Math.floor((ssiMin - 0.08) * 10) / 10);
        var vMax = Math.min(1, Math.ceil((ssiMax + 0.08) * 10) / 10);
        if (vMax - vMin < 0.25) {
          var mid = (vMin + vMax) / 2;
          vMin = Math.max(0, mid - 0.15);
          vMax = Math.min(1, mid + 0.15);
        }

        var lineChart = ui.Chart(lineTable)
          .setChartType('LineChart')
          .setOptions({
            title: '25-Year Solar Suitability (with OLS Trend)',
            titleTextStyle: {fontSize: 11, bold: true, color: '#0f172a'},
            legend: {position: 'none'},
            series: {
              0: {color: '#1d4ed8', lineWidth: 2},
              1: {color: '#991b1b', lineWidth: 2}
            },
            hAxis: {format: '####', gridlines: {count: 5}, textStyle: {fontSize: 10}},
            vAxis: {title: 'SSI', titleTextStyle: {fontSize: 10}, viewWindow: {min: vMin, max: vMax}, textStyle: {fontSize: 10}},
            chartArea: {left: 44, right: 12, top: 34, bottom: 26, width: '80%', height: '62%'},
            height: 175
          });
        lineChart.style().set({stretch: 'horizontal'});
        diagPanel.add(lineChart);
      }

      // --- GRAPH 2: Factor Scores (0 = Poor, 1 = Ideal) ---
      var barTable = [
        ['Factor', 'Score'],
        ['Irradiance',    rRow.solar_s  != null ? Number(rRow.solar_s.toFixed(2))  : 0],
        ['Slope',         rRow.slope_s  != null ? Number(rRow.slope_s.toFixed(2))  : 0],
        ['Land Cover',    rRow.lc_s     != null ? Number(rRow.lc_s.toFixed(2))     : 0],
        ['Grid Access',   rRow.grid_s   != null ? Number(rRow.grid_s.toFixed(2))   : 0],
        ['Aspect',        rRow.aspect_s != null ? Number(rRow.aspect_s.toFixed(2)) : 0],
        ['Thermal (LST)', rRow.lst_s    != null ? Number(rRow.lst_s.toFixed(2))    : 0]
      ];
      var barChart = ui.Chart(barTable)
        .setChartType('BarChart')
        .setOptions({
          title: rYear + ' Factor Scores (0 = Poor, 1 = Ideal)',
          titleTextStyle: {fontSize: 11, bold: true, color: '#0f172a'},
          legend: {position: 'none'},
          colors: ['#34a89a'],
          hAxis: {viewWindow: {min: 0, max: 1}, ticks: [0, 0.5, 1], format: '0.0', textStyle: {fontSize: 10}},
          vAxis: {textStyle: {fontSize: 10}},
          chartArea: {left: 86, right: 14, top: 30, bottom: 24, width: '66%', height: '66%'},
          height: 180
        });
      barChart.style().set({stretch: 'horizontal'});
      diagPanel.add(barChart);

      // --- GRAPH 3: Annual Solar Driver (ERA5-Land, kWh/m²/yr) ---
      var colTable = [['Year', 'kWh/m²/yr']];
      for (var m = 0; m < rows.length; m++) {
        if (rows[m].solar_yr !== null && rows[m].solar_yr !== undefined) {
          colTable.push([rows[m].year, Number(rows[m].solar_yr.toFixed(0))]);
        }
      }
      if (colTable.length > 1) {
        var colChart = ui.Chart(colTable)
          .setChartType('ColumnChart')
          .setOptions({
            title: 'Annual Solar Driver (ERA5-Land, kWh/m²/yr)',
            titleTextStyle: {fontSize: 11, bold: true, color: '#0f172a'},
            legend: {position: 'none'},
            colors: ['#4a86c5'],
            bar: {groupWidth: '65%'},
            hAxis: {format: '####', gridlines: {count: 5}, textStyle: {fontSize: 10}},
            vAxis: {title: 'kWh/m²/yr', titleTextStyle: {fontSize: 10}, viewWindow: {min: 0}, textStyle: {fontSize: 10}},
            chartArea: {left: 48, right: 12, top: 30, bottom: 26, width: '78%', height: '62%'},
            height: 175
          });
        colChart.style().set({stretch: 'horizontal'});
        diagPanel.add(colChart);
      }
    } catch (chartErr) {
      print('Chart rendering error:', chartErr);
      diagPanel.add(ui.Label('Chart error: ' + chartErr.message, {fontSize: '11px', color: '#b91c1c'}));
    }

    // Compact raw physical readings below the charts
    diagPanel.add(ui.Label(
      rYear + ' Values — Solar: ' + (rRow.solar_kwh != null ? rRow.solar_kwh.toFixed(2) : 'N/A') + ' kWh/m²/day' +
      ' | Slope: ' + (rRow.slope != null ? rRow.slope.toFixed(1) : 'N/A') + '°' +
      ' | Aspect: ' + (rRow.aspect != null ? rRow.aspect.toFixed(0) : 'N/A') + '°' +
      ' | LST: ' + (rRow.lst_c != null ? rRow.lst_c.toFixed(1) : 'N/A') + ' °C',
      {fontSize: '10px', color: '#475569', margin: '4px 0 0 0'}
    ));
  });
}

function refreshChartsIfSelected() {
  if (lastClickCoords !== null) {
    handleMapClick(lastClickCoords);
  }
}

leftMap.onClick(handleMapClick);
rightMap.onClick(handleMapClick);

// Hook UI listeners
modeSelect.onChange(updateMaps);
leftYearSelect.onChange(function() { updateMaps(); refreshChartsIfSelected(); });
rightYearSelect.onChange(function() { updateMaps(); refreshChartsIfSelected(); });
applyWeightsBtn.onClick(function() { updateMaps(); refreshChartsIfSelected(); });

// Mount layout
ui.root.clear();
ui.root.add(ui.Panel([sidebar, splitPanel], ui.Panel.Layout.Flow('horizontal'), {stretch: 'both'}));
leftMap.centerObject(aoi);
updateMaps();

// Auto-load summary & all 3 diagnostic graphs on startup
// (If this point reports "No land data", swap to {lat: 17.7977, lon: 83.1943})
handleMapClick({lat: 17.8198, lon: 83.3631});
