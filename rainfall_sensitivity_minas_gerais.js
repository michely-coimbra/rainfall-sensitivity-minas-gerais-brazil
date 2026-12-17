// =====================================================================
// How Sensitive Is Vegetation to Rainfall in Minas Gerais, Brazil?
// Author: Michely Coimbra
// Course project: GIS 512: Introduction to Environmental Remote Sensing, NC State University
// =====================================================================
//
// QUESTION
// When Minas Gerais (my home state) gets more rain than usual, does it
// get greener, and where is that effect strongest?
//
// Minas Gerais spans several biomes: Atlantic Forest in the east and
// south, Cerrado (savanna) across the center and west, and drier
// Caatinga-like vegetation in the north. Where plants are limited by
// water, a wet year should make them noticeably greener. Where water is
// rarely limiting, extra rain should matter less.
//
// DATASETS
// - Vegetation: VIIRS Vegetation Indices, 16-day, 500 m (NASA/VIIRS/002/VNP13A1)
// - Climate:    ERA5-Land monthly aggregates (ECMWF/ERA5_LAND/MONTHLY_AGGR)
// - Boundary:   FAO GAUL level 1 (Minas Gerais, Brazil)
//
// TIME RANGE: 2012-2024 (VIIRS starts in 2012)
//
// METHOD (summary)
// 1. Mask low-quality VIIRS pixels and build annual median EVI.
// 2. Sum monthly ERA5-Land precipitation into annual totals.
// 3. Turn both into anomalies (each year minus the 2012-2024 mean).
// 4. Per pixel, regress EVI anomaly on precipitation anomaly across the
//    13 years. The slope is the vegetation's sensitivity to rainfall.
// 5. Map the slope and the correlation, and plot state-wide averages.
// =====================================================================


// ---------------------------------------------------------------------
// 1. Study area: Minas Gerais
// ---------------------------------------------------------------------
var tb_gaul1 = ee.FeatureCollection('FAO/GAUL/2015/level1');
var tb_minas = tb_gaul1.filter(ee.Filter.and(
  ee.Filter.eq('ADM0_NAME', 'Brazil'),
  ee.Filter.eq('ADM1_NAME', 'Minas Gerais')
));
var geom_minas = tb_minas.geometry();

Map.centerObject(tb_minas, 6);

var sq_years = ee.List.sequence(2012, 2024);


// ---------------------------------------------------------------------
// 2. VIIRS EVI: quality mask and annual medians
// ---------------------------------------------------------------------
// pixel_reliability: 0 = good, 1 = marginal, 2 = snow/ice, 3 = cloudy
var GoodQualityEVI = function(image){
  var good = image.select('pixel_reliability').lt(2);
  // EVI in this collection is already in normal units (about -0.2 to 1),
  // so no scale factor is applied.
  return image.select('EVI')
    .updateMask(good)
    .copyProperties(image, ['system:time_start']);
};

var ic_evi = ee.ImageCollection('NASA/VIIRS/002/VNP13A1')
  .filterDate('2012-01-01', '2025-01-01')
  .filterBounds(geom_minas)
  .map(GoodQualityEVI);

print('VIIRS images:', ic_evi.size());

var ic_annual_evi = ee.ImageCollection(sq_years.map(function(year){
  return ic_evi.filter(ee.Filter.calendarRange(year, year, 'year'))
    .median()
    .rename('evi')
    .set('year', year);
}));

var im_evi_mean = ic_annual_evi.mean();

Map.addLayer(im_evi_mean.clip(tb_minas),
  {min: 0.1, max: 0.6, palette: ['brown', 'yellow', 'green', 'darkgreen']},
  'Mean annual EVI 2012-2024', false);


// ---------------------------------------------------------------------
// 3. ERA5-Land precipitation: annual totals (mm)
// ---------------------------------------------------------------------
var ic_precip = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR')
  .filterDate('2012-01-01', '2025-01-01')
  .filterBounds(geom_minas)
  .select('total_precipitation_sum');  // meters per month

var ic_annual_precip = ee.ImageCollection(sq_years.map(function(year){
  return ic_precip.filter(ee.Filter.calendarRange(year, year, 'year'))
    .sum()
    .multiply(1000)            // m -> mm
    .rename('precip_mm')
    .set('year', year);
}));

var im_precip_mean = ic_annual_precip.mean();

Map.addLayer(im_precip_mean.clip(tb_minas),
  {min: 600, max: 1800, palette: ['white', 'lightblue', 'blue', 'darkblue']},
  'Mean annual precipitation 2012-2024 (mm)', false);


// ---------------------------------------------------------------------
// 4. Anomalies and per-pixel regression
// ---------------------------------------------------------------------
// Two-band image per year: band 1 = X (precip anomaly, in 100 mm units),
// band 2 = Y (EVI anomaly). linearFit() expects exactly this order.
var BuildRegressionInput = function(year){
  var im_p = ic_annual_precip.filter(ee.Filter.eq('year', year)).first()
    .subtract(im_precip_mean)
    .divide(100)
    .rename('precip_anom_100mm');
  var im_e = ic_annual_evi.filter(ee.Filter.eq('year', year)).first()
    .subtract(im_evi_mean)
    .rename('evi_anom');
  return im_p.addBands(im_e).set('year', year);
};

var ic_regression_input = ee.ImageCollection(sq_years.map(BuildRegressionInput));

// Slope = change in EVI for every 100 mm of extra rain
var im_sensitivity = ic_regression_input
  .reduce(ee.Reducer.linearFit())
  .select('scale')
  .clip(tb_minas);

// Correlation (r) and p-value for the same relationship
var im_corr = ic_regression_input
  .reduce(ee.Reducer.pearsonsCorrelation())
  .clip(tb_minas);


// ---------------------------------------------------------------------
// 5. Maps
// ---------------------------------------------------------------------
// Set the color stretch from the data (2nd-98th percentile), so the map
// is readable whatever the range of slopes turns out to be.
im_sensitivity.reduceRegion({
  reducer: ee.Reducer.percentile([2, 98]),
  geometry: geom_minas,
  scale: 5000,
  maxPixels: 1e10,
  bestEffort: true
}).evaluate(function(p){
  var lo = (p.scale_p2 !== undefined) ? p.scale_p2 : p.p2;
  var hi = (p.scale_p98 !== undefined) ? p.scale_p98 : p.p98;
  var lim = Math.max(Math.abs(lo), Math.abs(hi));
  print('Sensitivity color stretch: ±' + lim.toFixed(4) + ' EVI per 100 mm');

  Map.addLayer(im_sensitivity,
    {min: -lim, max: lim, palette: ['red', 'orange', 'white', 'lightgreen', 'darkgreen']},
    'Vegetation sensitivity to rainfall (EVI per 100 mm)');

  // Outline drawn last so it sits on top
  Map.addLayer(ee.Image().paint(tb_minas, 0, 2), {palette: ['black']}, 'Minas Gerais');
});

Map.addLayer(im_corr.select('correlation'),
  {min: -1, max: 1, palette: ['red', 'white', 'darkgreen']},
  'Correlation (r) EVI vs. rainfall', false);

// Pixels where the relationship is statistically significant (p < 0.05)
Map.addLayer(im_corr.select('p-value').lt(0.05).selfMask(),
  {palette: ['black']}, 'Significant at p < 0.05', false);


// ---------------------------------------------------------------------
// 6. State-wide averages: scatterplot and regression
// ---------------------------------------------------------------------
var fc_annual_means = ee.FeatureCollection(ic_regression_input.map(function(image){
  var means = image.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: geom_minas,
    scale: 5000,
    maxPixels: 1e10,
    bestEffort: true
  });
  return ee.Feature(null, means).set('year', image.get('year'));
}));

print('State-wide annual anomalies:', fc_annual_means);

print('State-wide regression (scale = slope):',
  fc_annual_means.reduceColumns({
    reducer: ee.Reducer.linearFit(),
    selectors: ['precip_anom_100mm', 'evi_anom']
  }));

var scatter_chart = ui.Chart.feature.byFeature(
    fc_annual_means, 'precip_anom_100mm', ['evi_anom'])
  .setChartType('ScatterChart')
  .setOptions({
    title: 'Minas Gerais: annual EVI vs. rainfall anomalies (2012-2024)',
    hAxis: {title: 'Precipitation anomaly (100 mm)'},
    vAxis: {title: 'EVI anomaly'},
    pointSize: 6,
    colors: ['darkgreen'],
    legend: {position: 'right'},  // shows the trendline's R²
    trendlines: {0: {showR2: true, visibleInLegend: true, color: 'gray'}}
  });
print(scatter_chart);


// =====================================================================
// INTERPRETATION
// =====================================================================
// Positive slope: greener in wet years, browner in dry years. The
//   vegetation is water-limited.
// Slope near zero: rainfall changes have little effect on greenness,
//   because water is rarely limiting or other factors dominate.
// Negative slope: greener in drier years. This can happen where clouds
//   or waterlogging limit growth in very wet years, or where land use
//   (e.g., irrigated or harvested crops) overrides the climate signal.
//
// Expected pattern: stronger sensitivity in the drier north and in the
// Cerrado, weaker sensitivity in the wetter Atlantic Forest regions.
//
// RESULTS
// - Sensitivity is strongest and most consistently positive in the
//   north and northeast (Norte de Minas, Jequitinhonha Valley), the
//   driest parts of the state, where Cerrado grades into Caatinga-like
//   vegetation. Most statistically significant pixels (p < 0.05) are in
//   the north-central and northern part of the state.
// - Negative slopes appear in the Triangulo Mineiro (west) and parts of
//   the south, both heavily farmed. Few of these pixels are significant,
//   so this pattern is weak. Crop calendars, harvests, or irrigation may
//   override the rainfall signal there (hypothesis, not tested).
// - State-wide: slope = 0.0022 EVI per 100 mm, R² = 0.13 (r ≈ 0.36,
//   p ≈ 0.23, n = 13 years). Not significant, because regions that
//   respond in opposite ways cancel out in the state average.
//
// LIMITATIONS
// - 13 years is a short record, so many pixels will not be significant.
// - ERA5-Land (~11 km) is much coarser than VIIRS (500 m).
// - Calendar-year totals do not line up exactly with the wet season
//   (roughly October-March), so a water-year analysis could be tested.
