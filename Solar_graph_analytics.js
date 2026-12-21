// =========================================================================
// GVMC VISAKHAPATNAM SOLAR POWER SITE SUITABILITY — GRAPH & STATS ANALYTICS
// Final Standalone Version (Memory-Safe 2-Yr Batches + Clean Chart Labels)
// Console Charts (1–7), OLS / Mann-Kendall / Sen's Slope & Drive Exports
// (Uses the exact same weights, 0–1 normalization & cutoffs as the Web App)
// =========================================================================

// 1. CONFIGURATION & STUDY AREA
var START_YEAR = 2001;
var END_YEAR   = 2026;
var BATCH_SIZE = 2; // Lower to 1 if any batch ever hits a memory error

var wards = ee.FeatureCollection('projects/silver-binder-502416-p9/assets/OSMGVMCWards');
var aoi   = wards.geometry();

// Same AHP weights as the Web App (sum = 1.00)
var weights = {
  solar:  0.32,
  slope:  0.22,
  lc:     0.18,
  grid:   0.12,
  aspect: 0.10,
  lst:    0.06
};

// 3 case-study coordinates for multi-site trend comparison
var caseSites = [
  {name: 'Gajuwaka (Industrial)', shortName: 'Gajuwaka',    lon: 83.2167, lat: 17.7000},
  {name: 'Pendurthi (Suburban)',  shortName: 'Pendurthi',   lon: 83.1943, lat: 17.7977},
  {name: 'Anandapuram (North)',   shortName: 'Anandapuram', lon: 83.3631, lat: 17.8198}
];

// 2. STATIC TERRAIN FACTORS (SRTM 30m, 0 = Poor, 1 = Ideal)
var srtm   = ee.Image('USGS/SRTMGL1_003').select('elevation');
var slope  = ee.Terrain.slope(srtm).rename('slope');
var aspect = ee.Terrain.aspect(srtm).rename('aspect');

var slopeScore = ee.Image(1)
  .subtract(slope.divide(20))
  .clamp(0, 1)
  .rename('slope_s');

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
    ghslCache[epoch] = builtNear.subtract(20).divide(230).clamp(0, 1)
      .multiply(0.7).add(0.3)
      .where(built.gt(1500), 0.05)
      .rename('grid_s');
  }
  return ghslCache[epoch];
}

// 4. ANNUAL 6-FACTOR & COMPOSITE SSI BUILDER (unclipped for lower memory use)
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
  var solarKwh   = solarMeanJ.divide(3600000 * 30.4375).rename('solar_kwh');
  var solarYr    = solarMeanJ.multiply(12).divide(3600000).rename('solar_yr');
  var solarScore = solarKwh.subtract(4.2).divide(1.5).clamp(0, 1).rename('solar_s');

  // F3: Land Cover (MODIS MCD12Q1 available 2001–2024; newer years use 2024)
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

  // F4: Grid / Urban-Edge Proxy (GHSL)
  var gridScore = getGhslGridScore(year);

  // F6: Daytime LST Thermal Efficiency (MODIS MOD11A2 scaled K -> Celsius)
  var lstCol = ee.ImageCollection('MODIS/061/MOD11A2')
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(year, year, 'year'))
    .select('LST_Day_1km');
  var lstC = ee.Image(ee.Algorithms.If(
    lstCol.size().gt(0),
    lstCol.mean().multiply(0.02).subtract(273.15),
    ee.Image.constant(0).selfMask().rename('LST_Day_1km')
  )).rename('lst_c');
  var lstScore = ee.Image(40).subtract(lstC).divide(15).clamp(0, 1).rename('lst_s');

  return ee.Image.cat([
    solarScore, slopeScore, lcScore, gridScore, aspectScore, lstScore,
    solarKwh, solarYr, slope, aspect, lstC
  ]).updateMask(waterMask);
}

function computeSSI(year) {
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

function classifySSI(ssi) {
  return ee.Image(1)
    .where(ssi.gte(0.45), 2)
    .where(ssi.gte(0.55), 3)
    .where(ssi.gte(0.65), 4)
    .where(ssi.gte(0.73), 5)
    .updateMask(ssi.mask())
    .rename('zone');
}

// 5. STATISTICAL HELPERS (OLS, R², Pearson r, Mann-Kendall & Sen's Slope)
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
  var ssTot = 0;
  for (var j = 0; j < n; j++) {
    var dx = points[j].year - meanX;
    var dy = points[j].val - meanY;
    num += dx * dy;
    den += dx * dx;
    ssTot += dy * dy;
  }
  if (den === 0) { return null; }
  var slopeVal  = num / den;
  var intercept = meanY - slopeVal * meanX;
  var ssRes = 0;
  for (var k = 0; k < n; k++) {
    var resid = points[k].val - (intercept + slopeVal * points[k].year);
    ssRes += resid * resid;
  }
  var r  = (ssTot > 0) ? (num / Math.sqrt(den * ssTot)) : 0;
  var r2 = (ssTot > 0) ? (1 - ssRes / ssTot) : 0;
  return {
    slope: slopeVal,
    intercept: intercept,
    perDecade: slopeVal * 10,
    r: r,
    r2: r2
  };
}

function normalTailQ(z) {
  var az = Math.abs(z);
  var t = 1 / (1 + 0.2316419 * az);
  var phi = Math.exp(-0.5 * az * az) / Math.sqrt(2 * Math.PI);
  return phi * t * (
    0.319381530 +
    t * (-0.356563782 +
    t * (1.781477937 +
    t * (-1.821255978 +
    t * 1.330274429)))
  );
}

function computeMannKendallSen(points) {
  var n = points.length;
  if (n < 4) { return null; }
  var s = 0;
  var slopes = [];
  for (var i = 0; i < n - 1; i++) {
    for (var j = i + 1; j < n; j++) {
      var dy = points[j].val - points[i].val;
      var dx = points[j].year - points[i].year;
      if (dy > 0) { s += 1; }
      else if (dy < 0) { s -= 1; }
      if (dx !== 0) { slopes.push(dy / dx); }
    }
  }
  var vals = points.map(function(p) { return p.val.toFixed(6); }).sort();
  var tieTerm = 0;
  var count = 1;
  for (var k = 1; k <= vals.length; k++) {
    if (k < vals.length && vals[k] === vals[k - 1]) {
      count += 1;
    } else {
      if (count > 1) {
        tieTerm += count * (count - 1) * (2 * count + 5);
      }
      count = 1;
    }
  }
  var varS = (n * (n - 1) * (2 * n + 5) - tieTerm) / 18;
  var z = 0;
  if (varS > 0) {
    if (s > 0) { z = (s - 1) / Math.sqrt(varS); }
    else if (s < 0) { z = (s + 1) / Math.sqrt(varS); }
  }
  var p = Math.min(1, 2 * normalTailQ(z));
  slopes.sort(function(a, b) { return a - b; });
  var mid = Math.floor(slopes.length / 2);
  var sen = (slopes.length % 2 === 0)
    ? (slopes[mid - 1] + slopes[mid]) / 2
    : slopes[mid];

  return {s: s, z: z, p: p, senPerYr: sen, senPerDec: sen * 10};
}

function getWardLabel(props, fallbackIdx) {
  if (props) {
    var keys = ['name', 'Name', 'NAME', 'WARD_NAME', 'Ward_Name', 'ward_name', 'WARD_NO', 'Ward_No', 'ward_no', 'ref', 'WARD'];
    for (var i = 0; i < keys.length; i++) {
      if (props[keys[i]] !== undefined && props[keys[i]] !== null && String(props[keys[i]]).trim() !== '') {
        return String(props[keys[i]]);
      }
    }
  }
  return 'Ward ' + fallbackIdx;
}

// 6. QUICK MAP PREVIEW (clip only for display & GeoTIFF exports)
var ssi2001Img = computeSSI(START_YEAR);
var ssi2026Img = computeSSI(END_YEAR);
var zones2026  = classifySSI(ssi2026Img.select('ssi')).clip(aoi);

var trendSampleYears = [2001, 2006, 2011, 2016, 2021, 2026];
var trendCol = ee.ImageCollection(trendSampleYears.map(function(y) {
  return ee.Image.constant(y).toFloat().rename('year')
    .addBands(computeSSI(y).select('ssi').toFloat());
}));
var olsTrendImg = trendCol.reduce(ee.Reducer.linearFit()).select('scale').multiply(25).clip(aoi);

Map.centerObject(aoi, 10);
Map.setOptions('HYBRID');
Map.addLayer(zones2026, {
  min: 1, max: 5,
  palette: ['#d73027', '#fc8d59', '#fee08b', '#91cf60', '#1a9850']
}, '2026 Solar Suitability Zones');
Map.addLayer(olsTrendImg, {
  min: -0.15, max: 0.15,
  palette: ['#b2182b', '#f7f7f7', '#2166ac']
}, '25-Yr OLS SSI Trend', false);
Map.addLayer(wards.style({color: '1e293b', fillColor: '00000000', width: 1}), {}, 'GVMC Ward Boundaries');

// 7. SEQUENTIAL 2-YEAR BATCHING FOR 2001–2026 STATS & GRAPHS 1–4, 6
print('=======================================================');
print('GVMC SOLAR SUITABILITY — GRAPH & STATISTICAL ANALYTICS');
print('Period: ' + START_YEAR + '–' + END_YEAR + ' (2024 MCD12Q1 & 2025 GHSL used for 2026)');
print('Running memory-safe 2-year batches (~20–40 sec total)...');
print('Tip: Click the ↗ pop-out icon on any chart to download PNG/SVG/CSV.');
print('=======================================================');

var hotspotFC = ee.FeatureCollection(caseSites.map(function(s) {
  return ee.Feature(ee.Geometry.Point([s.lon, s.lat]), {site_name: s.name});
}));

var statBands = [
  'ssi', 'solar_s', 'slope_s', 'lc_s', 'grid_s', 'aspect_s', 'lst_s',
  'solar_kwh', 'solar_yr', 'lst_c'
];

var allYears = [];
for (var yLoop = START_YEAR; yLoop <= END_YEAR; yLoop++) {
  allYears.push(yLoop);
}
var allRows = [];
var allHotspotRows = [];

function buildYearRequest(yr) {
  var img = (yr === START_YEAR) ? ssi2001Img :
            (yr === END_YEAR)   ? ssi2026Img : computeSSI(yr);

  var meanDict = img.select(statBands).reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: aoi,
    scale: 1000,
    maxPixels: 1e9,
    bestEffort: true,
    tileScale: 8
  }).set('year', yr);

  var siteSamples = img.select('ssi').reduceRegions({
    collection: hotspotFC,
    reducer: ee.Reducer.first(),
    scale: 250,
    tileScale: 4
  });

  var siteList = siteSamples.toList(caseSites.length).map(function(f) {
    var feat = ee.Feature(f);
    return ee.Dictionary({
      name: feat.get('site_name'),
      val: feat.get('first')
    });
  });

  return ee.Dictionary({
    year: yr,
    mean: meanDict,
    sites: siteList
  });
}

function renderAnnualGraphsAndStats(rows, hsRows) {
  if (!rows || rows.length === 0) {
    print('No annual data returned.');
    return;
  }

  var firstRow = rows[0];
  var lastRow  = rows[rows.length - 1];
  var ssiPts   = [];
  var solarPts = [];
  var lstPts   = [];

  for (var i = 0; i < rows.length; i++) {
    var r = rows[i];
    if (r.ssi != null)      { ssiPts.push({year: r.year, val: r.ssi}); }
    if (r.solar_yr != null) { solarPts.push({year: r.year, val: r.solar_yr}); }
    if (r.lst_c != null)    { lstPts.push({year: r.year, val: r.lst_c}); }
  }

  var olsSSI = computeOLS(ssiPts);
  var mkSSI  = computeMannKendallSen(ssiPts);
  var olsSol = computeOLS(solarPts);
  var olsLst = computeOLS(lstPts);

  print('--- 1. GVMC-WIDE TREND SUMMARY (2001–2026) ---');
  if (firstRow.ssi != null && lastRow.ssi != null) {
    var pctChange = ((lastRow.ssi - firstRow.ssi) / firstRow.ssi) * 100;
    print('Mean SSI: ' + firstRow.ssi.toFixed(3) + ' (' + START_YEAR + ')  →  ' +
          lastRow.ssi.toFixed(3) + ' (' + END_YEAR + ')  [' +
          (pctChange >= 0 ? '+' : '') + pctChange.toFixed(2) + '%]');
  }
  if (olsSSI) {
    print('SSI OLS Trend: ' + (olsSSI.perDecade >= 0 ? '+' : '') + olsSSI.perDecade.toFixed(4) +
          ' / decade  |  r = ' + olsSSI.r.toFixed(3) + '  |  R² = ' + olsSSI.r2.toFixed(3));
  }
  if (mkSSI) {
    print('SSI Mann-Kendall: S = ' + mkSSI.s + '  |  Z = ' + mkSSI.z.toFixed(2) +
          '  |  p = ' + mkSSI.p.toFixed(4) +
          (mkSSI.p < 0.05 ? ' (Significant, p<0.05)' : ' (Not significant, p≥0.05)'));
    print('SSI Sen\'s Slope: ' + (mkSSI.senPerDec >= 0 ? '+' : '') + mkSSI.senPerDec.toFixed(4) + ' / decade');
  }
  if (olsSol) {
    print('Solar Irradiance OLS Trend: ' + (olsSol.perDecade >= 0 ? '+' : '') +
          olsSol.perDecade.toFixed(1) + ' kWh/m²/yr per decade (R² = ' + olsSol.r2.toFixed(3) + ')');
  }
  if (olsLst) {
    print('Daytime LST OLS Trend: ' + (olsLst.perDecade >= 0 ? '+' : '') +
          olsLst.perDecade.toFixed(2) + ' °C per decade (R² = ' + olsLst.r2.toFixed(3) + ')');
  }

  // GRAPH 1: 25-Year Mean SSI with OLS Trendline
  if (ssiPts.length >= 2) {
    var ssiTable = [['Year', 'Mean SSI', 'OLS Trend']];
    for (var a = 0; a < ssiPts.length; a++) {
      var ptA = ssiPts[a];
      var fit = olsSSI ? (olsSSI.intercept + olsSSI.slope * ptA.year) : ptA.val;
      ssiTable.push([ptA.year, Number(ptA.val.toFixed(4)), Number(fit.toFixed(4))]);
    }
    print(ui.Chart(ssiTable).setChartType('LineChart').setOptions({
      title: 'Graph 1: GVMC Mean SSI (2001–2026) & OLS Trend',
      titleTextStyle: {fontSize: 11, bold: true},
      series: {
        0: {color: '#1d4ed8', lineWidth: 2, pointSize: 3},
        1: {color: '#b91c1c', lineWidth: 2, pointSize: 0, lineDashStyle: [6, 3]}
      },
      hAxis: {title: 'Year', format: '####', gridlines: {count: 6}, textStyle: {fontSize: 10}},
      vAxis: {title: 'Mean SSI (0–1)', textStyle: {fontSize: 10}},
      chartArea: {left: 56, right: 16, top: 46, bottom: 48},
      legend: {position: 'top', textStyle: {fontSize: 10}},
      height: 280
    }));
  }

  // GRAPH 2: Annual Solar Irradiance Driver (ERA5-Land, kWh/m²/yr)
  var solTable = [['Year', 'kWh/m²/yr']];
  for (var b = 0; b < solarPts.length; b++) {
    solTable.push([solarPts[b].year, Number(solarPts[b].val.toFixed(1))]);
  }
  if (solTable.length > 1) {
    print(ui.Chart(solTable).setChartType('ColumnChart').setOptions({
      title: 'Graph 2: Annual Solar Irradiance (kWh/m²/yr)',
      titleTextStyle: {fontSize: 11, bold: true},
      colors: ['#d97706'],
      legend: {position: 'none'},
      hAxis: {title: 'Year', format: '####', gridlines: {count: 6}, textStyle: {fontSize: 10}},
      vAxis: {title: 'kWh/m²/yr', viewWindow: {min: 0}, textStyle: {fontSize: 10}},
      chartArea: {left: 58, right: 16, top: 42, bottom: 48},
      height: 270
    }));
  }

  // GRAPH 3: Annual Daytime LST (MOD11A2, °C)
  var lstTable = [['Year', 'Daytime LST (°C)']];
  for (var c = 0; c < lstPts.length; c++) {
    lstTable.push([lstPts[c].year, Number(lstPts[c].val.toFixed(2))]);
  }
  if (lstTable.length > 1) {
    print(ui.Chart(lstTable).setChartType('LineChart').setOptions({
      title: 'Graph 3: Annual Daytime LST (MOD11A2, °C)',
      titleTextStyle: {fontSize: 11, bold: true},
      colors: ['#dc2626'],
      lineWidth: 2,
      pointSize: 3,
      legend: {position: 'none'},
      hAxis: {title: 'Year', format: '####', gridlines: {count: 6}, textStyle: {fontSize: 10}},
      vAxis: {title: 'LST (°C)', textStyle: {fontSize: 10}},
      chartArea: {left: 52, right: 16, top: 42, bottom: 48},
      height: 270
    }));
  }

  // GRAPH 4: 6-Factor Score Comparison (2001 vs. 2026) — Slanted Short Labels
  var factorTable = [
    ['Factor', String(START_YEAR), String(END_YEAR)],
    ['Irradiance', Number((firstRow.solar_s  != null ? firstRow.solar_s  : 0).toFixed(3)), Number((lastRow.solar_s  != null ? lastRow.solar_s  : 0).toFixed(3))],
    ['Slope',      Number((firstRow.slope_s  != null ? firstRow.slope_s  : 0).toFixed(3)), Number((lastRow.slope_s  != null ? lastRow.slope_s  : 0).toFixed(3))],
    ['Land Cover', Number((firstRow.lc_s     != null ? firstRow.lc_s     : 0).toFixed(3)), Number((lastRow.lc_s     != null ? lastRow.lc_s     : 0).toFixed(3))],
    ['Grid Proxy', Number((firstRow.grid_s   != null ? firstRow.grid_s   : 0).toFixed(3)), Number((lastRow.grid_s   != null ? lastRow.grid_s   : 0).toFixed(3))],
    ['Aspect',     Number((firstRow.aspect_s != null ? firstRow.aspect_s : 0).toFixed(3)), Number((lastRow.aspect_s != null ? lastRow.aspect_s : 0).toFixed(3))],
    ['LST',        Number((firstRow.lst_s    != null ? firstRow.lst_s    : 0).toFixed(3)), Number((lastRow.lst_s    != null ? lastRow.lst_s    : 0).toFixed(3))]
  ];
  print(ui.Chart(factorTable).setChartType('ColumnChart').setOptions({
    title: 'Graph 4: 6-Factor Scores — ' + START_YEAR + ' vs. ' + END_YEAR,
    titleTextStyle: {fontSize: 11, bold: true},
    colors: ['#64748b', '#0d9488'],
    hAxis: {
      title: 'AHP Factor (0 = Poor, 1 = Ideal)',
      slantedText: true,
      slantedTextAngle: 35,
      showTextEvery: 1,
      textStyle: {fontSize: 10}
    },
    vAxis: {title: 'Mean Score', viewWindow: {min: 0, max: 1}, textStyle: {fontSize: 10}},
    chartArea: {left: 52, right: 16, top: 48, bottom: 78},
    legend: {position: 'top', textStyle: {fontSize: 10}},
    height: 300
  }));

  // GRAPH 6: Multi-Site Case Study Comparison (short legend names, null-safe)
  var hsHeader = ['Year'];
  for (var sIdx = 0; sIdx < caseSites.length; sIdx++) {
    hsHeader.push(caseSites[sIdx].shortName);
  }
  var hsTable = [hsHeader];
  for (var h = 0; h < hsRows.length; h++) {
    var valMap = {};
    var items = hsRows[h].sites || [];
    for (var it = 0; it < items.length; it++) {
      if (items[it] && items[it].name) {
        valMap[items[it].name] = items[it].val;
      }
    }
    var rec = [hsRows[h].year];
    for (var s2 = 0; s2 < caseSites.length; s2++) {
      var v = valMap[caseSites[s2].name];
      rec.push(v != null ? Number(v.toFixed(3)) : null);
    }
    hsTable.push(rec);
  }
  print(ui.Chart(hsTable).setChartType('LineChart').setOptions({
    title: 'Graph 6: Multi-Site SSI Comparison (2001–2026)',
    titleTextStyle: {fontSize: 11, bold: true},
    colors: ['#dc2626', '#2563eb', '#16a34a'],
    lineWidth: 2,
    pointSize: 3,
    hAxis: {title: 'Year', format: '####', gridlines: {count: 6}, textStyle: {fontSize: 10}},
    vAxis: {title: 'SSI (0–1)', textStyle: {fontSize: 10}},
    chartArea: {left: 54, right: 16, top: 48, bottom: 48},
    legend: {position: 'top', maxLines: 2, textStyle: {fontSize: 10}},
    height: 280
  }));

  // Register annual CSV export straight from computed rows (zero extra memory)
  var annualExportFC = ee.FeatureCollection(rows.map(function(rowObj) {
    return ee.Feature(null, rowObj);
  }));
  Export.table.toDrive({
    collection: annualExportFC,
    description: 'GVMC_Solar_Annual_Stats_2001_2026',
    folder: 'GEE_Solar_Exports',
    fileFormat: 'CSV'
  });
  print('All 26 years finished! Open the Tasks tab to run the 4 Drive exports.');
}

function fetchNextBatch(startIdx) {
  if (startIdx >= allYears.length) {
    renderAnnualGraphsAndStats(allRows, allHotspotRows);
    return;
  }
  var batchYears = allYears.slice(startIdx, startIdx + BATCH_SIZE);
  var batchList = ee.List(batchYears.map(buildYearRequest));

  batchList.evaluate(function(batchRes, err) {
    if (err || !batchRes) {
      print('Annual batch error (' + batchYears.join(', ') + '):', err);
      return;
    }
    for (var i = 0; i < batchRes.length; i++) {
      allRows.push(batchRes[i].mean);
      allHotspotRows.push({
        year: batchRes[i].year,
        sites: batchRes[i].sites
      });
    }
    fetchNextBatch(startIdx + BATCH_SIZE);
  });
}

fetchNextBatch(0);

// 8. ZONE AREA CHANGE ANALYSIS (2001 vs. 2026) — GRAPH 5 + TABLE
function getZoneAreaDict(img) {
  var z = classifySSI(img.select('ssi'));
  var areaImg = ee.Image.pixelArea().divide(1e6).rename('area_km2').addBands(z);
  return areaImg.reduceRegion({
    reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'zone'}),
    geometry: aoi,
    scale: 250,
    maxPixels: 1e9,
    bestEffort: true,
    tileScale: 8
  }).get('groups');
}

ee.Dictionary({
  a2001: getZoneAreaDict(ssi2001Img),
  a2026: getZoneAreaDict(ssi2026Img)
}).evaluate(function(res, err) {
  if (err || !res) {
    print('Zone area calculation error:', err);
    return;
  }
  function toMap(groups) {
    var m = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0};
    if (!groups) { return m; }
    for (var i = 0; i < groups.length; i++) {
      m[groups[i].zone] = groups[i].sum;
    }
    return m;
  }
  var m01 = toMap(res.a2001);
  var m26 = toMap(res.a2026);
  var tot01 = m01[1] + m01[2] + m01[3] + m01[4] + m01[5];
  var tot26 = m26[1] + m26[2] + m26[3] + m26[4] + m26[5];
  var zNames = {
    1: 'Very Low (<0.45)',
    2: 'Low (0.45–0.55)',
    3: 'Moderate (0.55–0.65)',
    4: 'High (0.65–0.73)',
    5: 'Very High (≥0.73)'
  };
  var zShort = {
    1: 'Very Low',
    2: 'Low',
    3: 'Moderate',
    4: 'High',
    5: 'Very High'
  };

  print('--- 2. SUITABILITY ZONE AREA CHANGE (approx. km²) ---');
  var areaTable = [['Zone', String(START_YEAR), String(END_YEAR)]];
  for (var z = 1; z <= 5; z++) {
    var diff = m26[z] - m01[z];
    var p01 = tot01 > 0 ? (m01[z] / tot01 * 100) : 0;
    var p26 = tot26 > 0 ? (m26[z] / tot26 * 100) : 0;
    print(zNames[z] + ':  ' + m01[z].toFixed(1) + ' km² (' + p01.toFixed(1) + '%)  →  ' +
          m26[z].toFixed(1) + ' km² (' + p26.toFixed(1) + '%)  |  Δ = ' +
          (diff >= 0 ? '+' : '') + diff.toFixed(1) + ' km²');
    areaTable.push([zShort[z], Number(m01[z].toFixed(1)), Number(m26[z].toFixed(1))]);
  }
  print(ui.Chart(areaTable).setChartType('ColumnChart').setOptions({
    title: 'Graph 5: Zone Area — ' + START_YEAR + ' vs. ' + END_YEAR + ' (sq km)',
    titleTextStyle: {fontSize: 11, bold: true},
    colors: ['#94a3b8', '#16a34a'],
    hAxis: {
      title: 'Suitability Class',
      slantedText: true,
      slantedTextAngle: 35,
      showTextEvery: 1,
      textStyle: {fontSize: 10}
    },
    vAxis: {title: 'Area (sq km)', viewWindow: {min: 0}, textStyle: {fontSize: 10}},
    chartArea: {left: 56, right: 16, top: 48, bottom: 78},
    legend: {position: 'top', textStyle: {fontSize: 10}},
    height: 300
  }));
});

// 9. WARD-WISE 2026 RANKING — GRAPH 7 + TOP 10 TABLE
var wardsWithSSI = ssi2026Img.select([
  'ssi', 'solar_s', 'slope_s', 'lc_s', 'grid_s', 'aspect_s', 'lst_s', 'solar_kwh', 'lst_c'
]).reduceRegions({
  collection: wards,
  reducer: ee.Reducer.mean(),
  scale: 500,
  tileScale: 8
});

wardsWithSSI.filter(ee.Filter.notNull(['ssi']))
  .sort('ssi', false)
  .limit(15)
  .evaluate(function(fc, err) {
    if (err || !fc || !fc.features || fc.features.length === 0) {
      print('Ward ranking error:', err);
      return;
    }
    print('--- 3. TOP 10 GVMC WARDS BY 2026 MEAN SSI ---');
    var barTable = [['Ward', 'Mean 2026 SSI']];
    for (var i = 0; i < fc.features.length; i++) {
      var props = fc.features[i].properties;
      var label = getWardLabel(props, i + 1);
      var ssiVal = props.ssi != null ? Number(props.ssi.toFixed(3)) : 0;
      if (i < 10) {
        print((i + 1) + '. ' + label + ' — SSI: ' + ssiVal.toFixed(3) +
              '  (Solar: ' + (props.solar_kwh != null ? props.solar_kwh.toFixed(2) : 'N/A') +
              ' kWh/m²/day, LST: ' + (props.lst_c != null ? props.lst_c.toFixed(1) : 'N/A') + ' °C)');
      }
      barTable.push([label, ssiVal]);
    }
    print(ui.Chart(barTable).setChartType('BarChart').setOptions({
      title: 'Graph 7: Top 15 Wards by Mean 2026 SSI',
      titleTextStyle: {fontSize: 11, bold: true},
      colors: ['#15803d'],
      legend: {position: 'none'},
      hAxis: {title: 'Mean SSI (0–1)', viewWindow: {min: 0, max: 1}, textStyle: {fontSize: 10}},
      vAxis: {textStyle: {fontSize: 9}},
      chartArea: {left: 110, right: 18, top: 42, bottom: 46},
      height: 400
    }));
  });

// 10. DRIVE EXPORT TASKS (Annual CSV registers automatically after batches finish)
Export.table.toDrive({
  collection: wardsWithSSI,
  description: 'GVMC_Solar_Ward_Suitability_2026',
  folder: 'GEE_Solar_Exports',
  fileFormat: 'CSV'
});

Export.image.toDrive({
  image: zones2026.toByte(),
  description: 'GVMC_Solar_Zones_2026_GeoTIFF',
  folder: 'GEE_Solar_Exports',
  region: aoi,
  scale: 100,
  maxPixels: 1e9
});

Export.image.toDrive({
  image: olsTrendImg.toFloat(),
  description: 'GVMC_Solar_OLS_Trend_2001_2026_GeoTIFF',
  folder: 'GEE_Solar_Exports',
  region: aoi,
  scale: 250,
  maxPixels: 1e9
});
