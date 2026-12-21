# gvmc-solar-suitability-dss
GVMC Visakhapatnam Solar Power Site Suitability DSS (2001–2026) — GEE 6-Factor AHP
# GVMC Visakhapatnam 25-Year Solar Power Site Suitability DSS (2001–2026)

An interactive **Google Earth Engine (GEE)** Web App tracking 25 years of dynamic solar power site suitability across Greater Visakhapatnam Municipal Corporation (GVMC), Andhra Pradesh, on a normalized `0–1` scale.

**Live Web App:** https://allamsettysusmita-oss.github.io/gvmc-solar-suitability-dss/  
**Direct Earth Engine App:** https://silver-binder-502416-p9.projects.earthengine.app/view/vizagsolarpower25years

## Key Features

- **Synced Swipe Comparison:** Compare any two years between `2001` and `2026` side by side.
- **6-Factor Dynamic AHP Model:** Combines static terrain factors (slope and aspect) with annual solar irradiance, land cover, urban-edge/grid proxy, and land surface temperature (LST) drivers.
- **25-Year OLS Linear Trend:** Pixel-wise regression (`ee.Reducer.linearFit`) across sampled years (`2001, 2006, 2011, 2016, 2021, 2026`) to separate persistent suitability shifts from single-year weather swings.
- **Quick-Jump Case Studies & Zone Area:** Jumps directly to GVMC hotspots (`Gajuwaka`, `Pendurthi`, `Bheemunipatnam`, and `GVMC Overview`) and computes approximate area (`sq km`) for each 5-class suitability zone (Very Low to Very High).
- **Live Sensitivity Sliders:** Adjust all 6 AHP weights in real time (auto-normalized to 100%) and refresh the suitability map, trend layer, and charts.
- **Point Diagnostics:** Click any land pixel inside GVMC wards for `%` change, decade trend, 6-factor score breakdown, 25-year ERA5-Land solar irradiance history, and physical readings (`kWh/m²/day`, slope, aspect, LST).

## Datasets Used

| Factor | Dataset | Resolution | Default Weight |
| :--- | :--- | :--- | :--- |
| Solar Irradiance | ERA5-Land Monthly (`ECMWF/ERA5_LAND/MONTHLY_AGGR`) | ~11.1 km | 32% |
| Terrain Slope | USGS SRTM (`SRTMGL1_003`) | 30 m | 22% |
| Land Cover | MODIS (`MODIS/061/MCD12Q1`, 2001–2024*) | 500 m | 18% |
| Grid / Urban-Edge Proxy | GHSL (`JRC/GHSL/P2023A/GHS_BUILT_S`, 5-yr epochs) | 100 m | 12% |
| Terrain Aspect | USGS SRTM (`SRTMGL1_003`) | 30 m | 10% |
| Thermal Efficiency (LST) | MODIS (`MODIS/061/MOD11A2`, daytime) | 1 km | 6% |

*\*`2024` MCD12Q1 land cover is reused for `2025–2026`; water bodies are masked out.*

## How to Run in GEE Code Editor

1. Open [`Solar_power_webapp.js`](Solar_power_webapp.js) and copy the code (or open [`Solar_graph_analytics.js`](Solar_graph_analytics.js) for standalone analytics, charts, and Drive exports).
2. Paste it into the [Google Earth Engine Code Editor](https://code.earthengine.google.com/).
3. Replace the `wards` asset path (`projects/silver-binder-502416-p9/assets/OSMGVMCWards`) with your own region of interest (or keep the public GVMC wards boundary) and click **Run**.

## Limitations & Future Work

This model is a **ward-level screening tool** for ground-mounted solar PV suitability, not a parcel-level engineering or yield study. Because irradiance (`~11.1 km`) and land cover (`500 m`) inputs are relatively coarse, candidate sites should be verified on the ground. Future iterations can integrate actual electrical substation and transmission-line vectors, CRZ coastal setbacks, defense/port restrictions, reserved forest boundaries, and parcel-level cadastral data.

## App Screenshots

![GVMC Solar Suitability DSS Overview](images/app_overview.png)
![GVMC Solar Suitability DSS - View 1](images/Screenshot%20%28133%29.png)

![GVMC Solar Suitability DSS - View 2](images/Screenshot%20%28134%29.png)

![GVMC Solar Suitability DSS - View 3](images/Screenshot%20%28135%29.png)
