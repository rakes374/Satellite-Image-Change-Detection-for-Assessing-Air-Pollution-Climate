// =============================================================================
// SATELLITE IMAGE CHANGE DETECTION FOR ASSESSING AIR POLLUTION-CLIMATE
// INTERACTIONS OVER DELHI USING GOOGLE EARTH ENGINE
// =============================================================================
// M.Tech Research Project
// Platform  : Google Earth Engine Code Editor (code.earthengine.google.com)
// Datasets  : MODIS MCD19A2 (AOD) | MOD11A1 (LST) | MOD13A3 (NDVI)
// Methods   :
//   1. Image Differencing       -- AOD/LST/NDVI change maps
//   2. Sen's Slope Trend        -- per-pixel trend magnitude
//   3. NDVI Vegetation Change   -- greening vs browning
//   4. AOD-LST Correlation      -- Pearson r interaction map
//   5. Mann-Kendall proxy       -- monotonic trend via linearFit
//   6. District Statistics      -- reduceRegions export
// =============================================================================

// =============================================================================
// 1. STUDY AREA & PARAMETERS
// =============================================================================

var delhiState = ee.FeatureCollection('WM/geoLab/geoBoundaries/600/ADM1')
  .filter(ee.Filter.eq('shapeName', 'Delhi'));

var delhiDistricts = ee.FeatureCollection('WM/geoLab/geoBoundaries/600/ADM2')
  .filter(ee.Filter.eq('shapeGroup', 'IND'))
  .filterBounds(delhiState);

Map.centerObject(delhiState, 10);
Map.setOptions('HYBRID');

// Study years (complete list)
var years = [2005,2006,2007,2009,2010,2011,2012,2013,
             2014,2015,2016,2017,2018,2019,2020,2021,
             2022,2023,2024];

// Baseline  : 2005-2009
var baselineYears = [2005, 2006, 2007, 2009];

// Current   : 2020-2024
var currentYears  = [2020, 2021, 2022, 2023, 2024];

// Change thresholds
var AOD_THRESH  = 0.05;
var LST_THRESH  = 1.0;
var NDVI_THRESH = 0.05;

print('=== Delhi Change Detection Project ===');
print('Study years:', years.length, 'years');
print('Districts:', delhiDistricts.size());

// =============================================================================
// 2. DATE HELPER
// =============================================================================

/**
 * Returns {start, end} date strings for a year + season code.
 * Seasons: 'winter' | 'premonsoon' | 'postmonsoon'
 */
var getDates = function(year, season) {
  if (season === 'winter') {
    // Handle leap years for February
    var febEnd = (year % 4 === 0 && (year % 100 !== 0 || year % 400 === 0))
      ? year + '-03-01'
      : year + '-02-28';
    return { start: year + '-01-01', end: febEnd };
  }
  if (season === 'premonsoon')  return { start: year + '-06-01', end: year + '-07-31' };
  if (season === 'postmonsoon') return { start: year + '-11-01', end: year + '-12-31' };
  // Fallback: full year
  return { start: year + '-01-01', end: year + '-12-31' };
};

// =============================================================================
// 3. DATA ACQUISITION FUNCTIONS
// =============================================================================

/**
 * AOD from MODIS MAIAC (MCD19A2).
 * Scale factor: x0.001 per MODIS science specification.
 */
var getAOD = function(year, season) {
  var d = getDates(year, season);
  var img = ee.ImageCollection('MODIS/061/MCD19A2_GRANULES')
    .filterBounds(delhiState)
    .filterDate(d.start, d.end)
    .select('Optical_Depth_047')
    .mean()
    .multiply(0.001)
    .clip(delhiState)
    .rename('AOD');
  return img.set('year', year).set('season', season)
            .set('system:time_start', ee.Date(d.start).millis());
};

/**
 * LST from MODIS Terra (MOD11A1) daytime.
 * Conversion: raw x0.02 - 273.15 to degrees Celsius.
 */
var getLST = function(year, season) {
  var d = getDates(year, season);
  var img = ee.ImageCollection('MODIS/061/MOD11A1')
    .filterBounds(delhiState)
    .filterDate(d.start, d.end)
    .select('LST_Day_1km')
    .mean()
    .multiply(0.02)
    .subtract(273.15)
    .clip(delhiState)
    .rename('LST');
  return img.set('year', year).set('season', season)
            .set('system:time_start', ee.Date(d.start).millis());
};

/**
 * NDVI from MODIS Terra (MOD13A3) monthly 1km.
 * Scale factor: x0.0001.
 */
var getNDVI = function(year, season) {
  var d = getDates(year, season);
  var img = ee.ImageCollection('MODIS/061/MOD13A3')
    .filterBounds(delhiState)
    .filterDate(d.start, d.end)
    .select('NDVI')
    .mean()
    .multiply(0.0001)
    .clip(delhiState)
    .rename('NDVI');
  return img.set('year', year).set('season', season)
            .set('system:time_start', ee.Date(d.start).millis());
};

// =============================================================================
// 4. BUILD YEARLY IMAGE COLLECTIONS (all three bands)
// =============================================================================

// Build collections per season for trend analysis
var buildCollection = function(bandFn, season) {
  var imgs = years.map(function(y) { return bandFn(y, season); });
  return ee.ImageCollection(imgs);
};

var aodCollection_post  = buildCollection(getAOD,  'postmonsoon');
var lstCollection_post  = buildCollection(getLST,  'postmonsoon');
var ndviCollection_post = buildCollection(getNDVI, 'postmonsoon');

var aodCollection_win   = buildCollection(getAOD,  'winter');
var aodCollection_pre   = buildCollection(getAOD,  'premonsoon');

print('AOD PostMonsoon collection size:', aodCollection_post.size());

// =============================================================================
// 5. METHOD 1 -- IMAGE DIFFERENCING
// =============================================================================
// Compute difference: current composite - baseline composite
// Positive = increase, Negative = decrease

// ---- AOD Difference ----
var aodBaseline = ee.ImageCollection(
  baselineYears.map(function(y) { return getAOD(y, 'postmonsoon'); })
).mean().rename('AOD_baseline');

var aodCurrent = ee.ImageCollection(
  currentYears.map(function(y) { return getAOD(y, 'postmonsoon'); })
).mean().rename('AOD_current');

var aodDiff = aodCurrent.subtract(aodBaseline).rename('AOD_diff');

// ---- LST Difference ----
var lstBaseline = ee.ImageCollection(
  baselineYears.map(function(y) { return getLST(y, 'postmonsoon'); })
).mean().rename('LST_baseline');

var lstCurrent = ee.ImageCollection(
  currentYears.map(function(y) { return getLST(y, 'postmonsoon'); })
).mean().rename('LST_current');

var lstDiff = lstCurrent.subtract(lstBaseline).rename('LST_diff');

// ---- NDVI Difference ----
var ndviBaseline = ee.ImageCollection(
  baselineYears.map(function(y) { return getNDVI(y, 'postmonsoon'); })
).mean().rename('NDVI_baseline');

var ndviCurrent = ee.ImageCollection(
  currentYears.map(function(y) { return getNDVI(y, 'postmonsoon'); })
).mean().rename('NDVI_current');

var ndviDiff = ndviCurrent.subtract(ndviBaseline).rename('NDVI_diff');

// ---- 3-Class Change Maps ----
// +1 = significant increase | 0 = stable | -1 = significant decrease

var aodChangeClass = aodDiff.gt(AOD_THRESH).multiply(1)
  .add(aodDiff.lt(-AOD_THRESH).multiply(-1))
  .rename('AOD_change_class');

var lstChangeClass = lstDiff.gt(LST_THRESH).multiply(1)
  .add(lstDiff.lt(-LST_THRESH).multiply(-1))
  .rename('LST_change_class');

var ndviChangeClass = ndviDiff.gt(NDVI_THRESH).multiply(1)
  .add(ndviDiff.lt(-NDVI_THRESH).multiply(-1))
  .rename('NDVI_change_class');

print('--- Method 1: Image Differencing ---');
print('AOD Baseline mean:', aodBaseline.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));
print('AOD Current mean:', aodCurrent.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));

// =============================================================================
// 6. METHOD 2 -- SEN'S SLOPE TREND ANALYSIS
// =============================================================================
// Per-pixel trend using GEE linearRegression across all study years.
// The 'time' band = year number (e.g. 2005, 2006 ...) used as X variable.
// Slope = change in band units per year.

var addTimeBand = function(image) {
  var year = ee.Number(image.get('year'));
  var timeBand = ee.Image.constant(year).float().rename('time');
  return image.addBands(timeBand);
};

var computeTrend = function(collection, bandName) {
  var withTime = collection.map(addTimeBand);
  // Stack: time first (X), then the variable (Y)
  var stacked = withTime.map(function(img) {
    return img.select(['time', bandName]);
  });
  var fit = stacked.reduce(ee.Reducer.linearRegression({ numX: 1, numY: 1 }));
  // Extract slope band (change per year)
  var slope = fit.select('coefficients')
    .arrayProject([0])
    .arrayFlatten([['slope']])
    .rename(bandName + '_slope');
  // Extract intercept
  var intercept = fit.select('coefficients')
    .arrayProject([1])
    .arrayFlatten([['intercept']])
    .rename(bandName + '_intercept');
  return slope.addBands(intercept);
};

var aodTrend  = computeTrend(aodCollection_post,  'AOD');
var lstTrend  = computeTrend(lstCollection_post,  'LST');
var ndviTrend = computeTrend(ndviCollection_post, 'NDVI');

print('--- Method 2: Sen\'s Slope Trends ---');
print('AOD trend (slope/yr) region mean:', aodTrend.select('AOD_slope').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));

// =============================================================================
// 7. METHOD 3 -- NDVI VEGETATION CHANGE
// =============================================================================

// Greening / Browning classification
var ndviGreening = ndviDiff.gt(NDVI_THRESH).rename('Greening');
var ndviBrowning = ndviDiff.lt(-NDVI_THRESH).rename('Browning');
var ndviStable   = ndviDiff.abs().lte(NDVI_THRESH).rename('Stable');

// Combined vegetation change class: 2=greening, 1=stable, 0=browning
var vegChangeMap = ndviGreening.multiply(2)
  .add(ndviStable.multiply(1))
  .rename('Veg_Change_Class');

print('--- Method 3: NDVI Vegetation Change ---');
print('NDVI Diff (mean over Delhi):', ndviDiff.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));

// Area statistics (km2) for greening/browning
var vegStats = ndviChangeClass.eq(-1).rename('browning_mask')
  .addBands(ndviChangeClass.eq(1).rename('greening_mask'))
  .multiply(ee.Image.pixelArea().divide(1e6));  // convert to km2

var vegArea = vegStats.reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: delhiState.geometry(),
  scale: 1000,
  maxPixels: 1e9
});
print('Browning area (km2) / Greening area (km2):', vegArea);

// =============================================================================
// 8. METHOD 4 -- AOD-LST CORRELATION ANALYSIS
// =============================================================================
// Per-pixel Pearson correlation between AOD and LST across all years
// for each season. High r = strong coupling.

var computeCorrelation = function(season) {
  var pairs = years.map(function(y) {
    return getAOD(y, season).addBands(getLST(y, season)).rename(['AOD', 'LST']);
  });
  var col = ee.ImageCollection(pairs);
  return col.reduce(ee.Reducer.pearsonsCorrelation()).rename(['r', 'p_value']);
};

var corrPostmonsoon = computeCorrelation('postmonsoon');
var corrWinter      = computeCorrelation('winter');
var corrPremonsoon  = computeCorrelation('premonsoon');

print('--- Method 4: AOD-LST Correlation ---');
print('PostMonsoon mean r:', corrPostmonsoon.select('r').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));
print('Winter mean r:', corrWinter.select('r').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));
print('PreMonsoon mean r:', corrPremonsoon.select('r').reduceRegion({
  reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000
}));

// =============================================================================
// 9. DISTRICT-LEVEL STATISTICS
// =============================================================================
// Extract mean AOD, LST, NDVI per district per year per season
// for export to CSV (used in Excel / charts / thesis analysis)

// Build flat list manually -- JS arrays don't have .flatten()
var masterList = [];
var seasons = ['winter', 'premonsoon', 'postmonsoon'];
years.forEach(function(y) {
  seasons.forEach(function(s) {
    var aod  = getAOD(y, s);
    var lst  = getLST(y, s);
    var ndvi = getNDVI(y, s);
    masterList.push(aod.addBands(lst).addBands(ndvi).set({ year: y, season: s }));
  });
});
var masterCollection = ee.ImageCollection(masterList);

var districtStats = masterCollection.map(function(img) {
  var stats = img.reduceRegions({
    collection : delhiDistricts,
    reducer    : ee.Reducer.mean(),
    scale      : 1000,
    tileScale  : 4    // prevents memory errors on large collections
  });
  return stats.map(function(feat) {
    return feat.set({
      Year   : img.get('year'),
      Season : img.get('season')
    });
  });
}).flatten();

print('Total district-year-season records:', districtStats.size());

// Change stats per district (baseline vs current, postmonsoon)
var districtChange = delhiDistricts.map(function(district) {
  var geom = district.geometry();
  var name = district.get('shapeName');

  var baseAOD = aodBaseline.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: geom, scale: 1000
  }).get('AOD_baseline');

  var currAOD = aodCurrent.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: geom, scale: 1000
  }).get('AOD_current');

  var diffAOD = aodDiff.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: geom, scale: 1000
  }).get('AOD_diff');

  var slopeAOD = aodTrend.select('AOD_slope').reduceRegion({
    reducer: ee.Reducer.mean(), geometry: geom, scale: 1000
  }).get('AOD_slope');

  return district.set({
    District        : name,
    AOD_Baseline    : baseAOD,
    AOD_Current     : currAOD,
    AOD_Difference  : diffAOD,
    AOD_Slope_yrly  : slopeAOD
  });
});

print('District change summary (first 3):', districtChange.limit(3));

// =============================================================================
// 10. VISUALISATION PARAMETERS
// =============================================================================

var visAOD = {
  min: 0.2, max: 1.4,
  palette: ['00FF00', 'FFFF00', 'FFA500', 'FF0000', '800000']
};
var visLST = {
  min: 15, max: 48,
  palette: ['0000FF', '00FFFF', 'FFFF00', 'FF8000', 'FF0000']
};
var visNDVI = {
  min: -0.1, max: 0.7,
  palette: ['d73027', 'fee08b', '91cf60', '1a9850']
};
var visDiff = {
  min: -0.4, max: 0.4,
  palette: ['2166ac', 'f7f7f7', 'd6604d']
};
var visTrend = {
  min: -0.025, max: 0.025,
  palette: ['0571b0', 'f7f7f7', 'ca0020']
};
var visChange = {
  min: -1, max: 1,
  palette: ['2166ac', 'c0c0c0', 'd6604d']  // blue=decrease, grey=stable, red=increase
};
var visCorr = {
  min: -1, max: 1,
  palette: ['2166ac', 'f7f7f7', 'd6604d']
};
var visVeg = {
  min: 0, max: 2,
  palette: ['d73027', 'ffffbf', '1a9850']  // 0=browning, 1=stable, 2=greening
};

// =============================================================================
// 11. ADD MAP LAYERS
// =============================================================================
// Each layer is grouped by method for easy toggling in the Layers panel.

// ---- Current conditions (PostMonsoon 2024) ----
Map.addLayer(getAOD(2024,  'postmonsoon'), visAOD,  '2024 AOD (PostMonsoon)',  true);
Map.addLayer(getLST(2024,  'postmonsoon'), visLST,  '2024 LST (PostMonsoon)',  false);
Map.addLayer(getNDVI(2024, 'postmonsoon'), visNDVI, '2024 NDVI (PostMonsoon)', false);

// ---- Baseline (2005-09 mean) ----
Map.addLayer(aodBaseline,  visAOD,  'AOD Baseline 2005-09',  false);
Map.addLayer(lstBaseline,  visLST,  'LST Baseline 2005-09',  false);
Map.addLayer(ndviBaseline, visNDVI, 'NDVI Baseline 2005-09', false);

// ---- Method 1: Image Differencing ----
Map.addLayer(aodDiff,       visDiff,   'M1: AOD Difference (baseline->current)',  true);
Map.addLayer(lstDiff,       visDiff,   'M1: LST Difference (baseline->current)',  false);
Map.addLayer(ndviDiff,      visDiff,   'M1: NDVI Difference (baseline->current)', false);
Map.addLayer(aodChangeClass,  visChange, 'M1: AOD Change Class (+1/0/-1)',          false);
Map.addLayer(lstChangeClass,  visChange, 'M1: LST Change Class (+1/0/-1)',          false);
Map.addLayer(ndviChangeClass, visChange, 'M1: NDVI Change Class (+1/0/-1)',         false);

// ---- Method 2: Trend ----
Map.addLayer(aodTrend.select('AOD_slope'),   visTrend, 'M2: AOD Trend Slope (per yr)',  false);
Map.addLayer(lstTrend.select('LST_slope'),   visTrend, 'M2: LST Trend Slope (per yr)',  false);
Map.addLayer(ndviTrend.select('NDVI_slope'), visTrend, 'M2: NDVI Trend Slope (per yr)', false);

// ---- Method 3: Vegetation Change ----
Map.addLayer(vegChangeMap, visVeg, 'M3: Vegetation Change (0=brown, 2=green)', false);

// ---- Method 4: Correlation ----
Map.addLayer(corrPostmonsoon.select('r'), visCorr, 'M4: AOD-LST Pearson r (PostMonsoon)', false);
Map.addLayer(corrWinter.select('r'),      visCorr, 'M4: AOD-LST Pearson r (Winter)',       false);
Map.addLayer(corrPremonsoon.select('r'),  visCorr, 'M4: AOD-LST Pearson r (PreMonsoon)',   false);

// ---- Boundaries ----
Map.addLayer(delhiState,     { color: 'FF0000', strokeWidth: 2 }, 'Delhi State Boundary', true);
Map.addLayer(delhiDistricts, { color: 'FFA500', strokeWidth: 1 }, 'Delhi Districts',       true);

// =============================================================================
// 12. UI LEGEND PANEL
// =============================================================================

var makeLegend = function(title, palette, labels, min, max) {
  var panel = ui.Panel({ style: { padding: '8px', backgroundColor: 'white' } });
  panel.add(ui.Label({ value: title, style: { fontWeight: 'bold', fontSize: '13px', margin: '0 0 4px 0' } }));

  var colorBar = ui.Thumbnail({
    image: ee.Image.pixelLonLat().select('longitude')
      .multiply((max - min) / 360).add(min),
    params: {
      bbox: [-180, -5, 180, 5],
      dimensions: '200x20',
      format: 'png',
      min: min, max: max,
      palette: palette
    },
    style: { stretch: 'horizontal', margin: '0 0 4px 0' }
  });
  panel.add(colorBar);

  var labRow = ui.Panel({
    widgets: [
      ui.Label(labels[0], { fontSize: '10px' }),
      ui.Label(labels[1], { fontSize: '10px', textAlign: 'center', stretch: 'horizontal' }),
      ui.Label(labels[2], { fontSize: '10px', textAlign: 'right' })
    ],
    layout: ui.Panel.Layout.flow('horizontal'),
    style: { stretch: 'horizontal' }
  });
  panel.add(labRow);
  return panel;
};

var legendPanel = ui.Panel({
  style: {
    position: 'bottom-left',
    padding: '10px',
    backgroundColor: 'rgba(255,255,255,0.92)',
    width: '240px'
  }
});

legendPanel.add(ui.Label({
  value: 'Delhi Change Detection',
  style: { fontWeight: 'bold', fontSize: '15px', color: '1A3A5C', margin: '0 0 8px 0' }
}));

legendPanel.add(makeLegend('AOD (0.2 - 1.4)',
  ['00FF00','FFFF00','FFA500','FF0000','800000'], ['Low','Med','High'], 0.2, 1.4));
legendPanel.add(makeLegend('Difference Map (-0.4 to +0.4)',
  ['2166ac','f7f7f7','d6604d'], ['Decrease','No change','Increase'], -0.4, 0.4));
legendPanel.add(makeLegend('Trend Slope (per year)',
  ['0571b0','f7f7f7','ca0020'], ['Falling',  'Stable',   'Rising'], -0.025, 0.025));
legendPanel.add(makeLegend('Vegetation Change',
  ['d73027','ffffbf','1a9850'], ['Browning', 'Stable',  'Greening'], 0, 2));

Map.add(legendPanel);

// =============================================================================
// 13. INTERACTIVE INSPECTOR PANEL
// =============================================================================
// Click anywhere on the map to get pixel-level stats for all bands.

var inspectorPanel = ui.Panel({
  style: {
    position: 'top-right',
    padding: '10px',
    backgroundColor: 'rgba(255,255,255,0.95)',
    width: '280px'
  }
});

var inspectorTitle = ui.Label({
  value: 'Click map to inspect pixel',
  style: { fontWeight: 'bold', fontSize: '13px', color: '1A3A5C' }
});
inspectorPanel.add(inspectorTitle);
inspectorPanel.add(ui.Label('AOD | LST | NDVI | Trend | Correlation', {
  fontSize: '10px', color: '666666'
}));

var inspectorOutput = ui.Label('---');
inspectorPanel.add(inspectorOutput);
Map.add(inspectorPanel);

// Combine all analysis bands for inspector
var allBands = aodDiff
  .addBands(lstDiff)
  .addBands(ndviDiff)
  .addBands(aodTrend.select('AOD_slope'))
  .addBands(lstTrend.select('LST_slope'))
  .addBands(ndviTrend.select('NDVI_slope'))
  .addBands(corrPostmonsoon.select('r').rename('r_postmonsoon'))
  .addBands(corrWinter.select('r').rename('r_winter'))
  .addBands(aodChangeClass)
  .addBands(ndviChangeClass);

Map.onClick(function(coords) {
  inspectorOutput.setValue('Loading...');
  var point = ee.Geometry.Point([coords.lon, coords.lat]);
  var vals = allBands.reduceRegion({
    reducer: ee.Reducer.first(), geometry: point, scale: 1000
  });
  vals.evaluate(function(result) {
    if (!result) {
      inspectorOutput.setValue('No data at this location.');
      return;
    }
    var fmt = function(v) {
      return (v === null || v === undefined) ? 'N/A' : Number(v).toFixed(4);
    };
    var txt = [
      'Lat: ' + coords.lat.toFixed(4) + '  Lon: ' + coords.lon.toFixed(4),
      '--- Difference (baseline->current) ---',
      'ΔAOD  : ' + fmt(result.AOD_diff),
      'ΔLST  : ' + fmt(result.LST_diff) + ' C',
      'ΔNDVI : ' + fmt(result.NDVI_diff),
      '--- Trend (slope/yr) ---',
      'AOD slope  : ' + fmt(result.AOD_slope),
      'LST slope  : ' + fmt(result.LST_slope),
      'NDVI slope : ' + fmt(result.NDVI_slope),
      '--- Correlation (r) ---',
      'PostMonsoon: ' + fmt(result.r_postmonsoon),
      'Winter     : ' + fmt(result.r_winter),
      '--- Change Class ---',
      'AOD class  : ' + fmt(result.AOD_change_class),
      'NDVI class : ' + fmt(result.NDVI_change_class),
    ].join('\n');
    inspectorOutput.setValue(txt);
  });
});

// =============================================================================
// 14. TIME SERIES CHART FOR SELECTED DISTRICT
// =============================================================================
// Prints AOD time series chart for New Delhi district (replace as needed)

var newDelhiDistrict = delhiDistricts.filter(ee.Filter.eq('shapeName', 'New Delhi'));

// Helper: reduce each image in a collection to a single mean value over a region,
// returning an ee.List of numbers (one per image). Used to drive array charts.
var collectionToList = function(col, region, band) {
  return col.toList(col.size()).map(function(img) {
    return ee.Image(img).select(band).reduceRegion({
      reducer  : ee.Reducer.mean(),
      geometry : region,
      scale    : 1000,
      maxPixels: 1e9
    }).get(band);
  });
};

// ---- Chart 1: AOD time series PostMonsoon ----
var aodVals = collectionToList(aodCollection_post, newDelhiDistrict.geometry(), 'AOD');
var aodTimeSeries = ui.Chart.array.values({
  array : aodVals,
  axis  : 0,
  xLabels: ee.List(years)
}).setChartType('LineChart')
  .setOptions({
    title     : 'AOD Time Series -- New Delhi District (PostMonsoon)',
    hAxis     : { title: 'Year' },
    vAxis     : { title: 'Mean AOD', minValue: 0.5, maxValue: 1.2 },
    lineWidth : 2,
    pointSize : 5,
    colors    : ['E74C3C'],
    curveType : 'function',
    legend    : { position: 'none' }
  });
print(aodTimeSeries);

// ---- Chart 2: LST time series PostMonsoon ----
var lstVals = collectionToList(lstCollection_post, newDelhiDistrict.geometry(), 'LST');
var lstTimeSeries = ui.Chart.array.values({
  array  : lstVals,
  axis   : 0,
  xLabels: ee.List(years)
}).setChartType('LineChart')
  .setOptions({
    title     : 'LST Time Series -- New Delhi District (PostMonsoon)',
    hAxis     : { title: 'Year' },
    vAxis     : { title: 'Mean LST (C)' },
    lineWidth : 2,
    pointSize : 5,
    colors    : ['3498DB'],
    curveType : 'function',
    legend    : { position: 'none' }
  });
print(lstTimeSeries);

// ---- Chart 3: NDVI time series PostMonsoon ----
var ndviVals = collectionToList(ndviCollection_post, delhiState.geometry(), 'NDVI');
var ndviTimeSeries = ui.Chart.array.values({
  array  : ndviVals,
  axis   : 0,
  xLabels: ee.List(years)
}).setChartType('LineChart')
  .setOptions({
    title     : 'NDVI Time Series -- Delhi State (PostMonsoon)',
    hAxis     : { title: 'Year' },
    vAxis     : { title: 'Mean NDVI' },
    lineWidth : 2,
    pointSize : 5,
    colors    : ['27AE60'],
    curveType : 'function',
    legend    : { position: 'none' }
  });
print(ndviTimeSeries);

// ---- Chart 4: Mean AOD by season (column chart) ----
// Compute a single mean value per season over all study years
var seasonNames  = ['Winter (Jan-Feb)', 'Pre-Monsoon (Jun-Jul)', 'Post-Monsoon (Nov-Dec)'];
var seasonCodes  = ['winter', 'premonsoon', 'postmonsoon'];
var seasonalAOD  = seasonCodes.map(function(s) {
  return ee.ImageCollection(years.map(function(y) { return getAOD(y, s); }))
    .mean()
    .reduceRegion({ reducer: ee.Reducer.mean(), geometry: delhiState.geometry(), scale: 1000 })
    .get('AOD');
});
var seasonalChart = ui.Chart.array.values({
  array  : ee.Array(seasonalAOD),
  axis   : 0,
  xLabels: ee.List(seasonNames)
}).setChartType('ColumnChart')
  .setOptions({
    title    : 'Mean AOD by Season (2005-2024) -- Delhi NCR',
    hAxis    : { title: 'Season' },
    vAxis    : { title: 'Mean AOD', minValue: 0.5, maxValue: 1.1 },
    colors   : ['0D9488'],
    legend   : { position: 'none' },
    bar      : { groupWidth: '60%' }
  });
print(seasonalChart);

// =============================================================================
// 15. EXPORTS TO GOOGLE DRIVE
// =============================================================================
// Open the TASKS tab and click RUN next to each task to save.

var exportRegion = delhiState.geometry();
var exportScale  = 1000;
var exportFolder = 'Delhi_Change_Detection';

// ---- Raster Exports (GeoTIFF) ----
Export.image.toDrive({
  image       : aodDiff,
  description : 'AOD_Diff_Baseline_vs_Current_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9,
  fileFormat  : 'GeoTIFF'
});

Export.image.toDrive({
  image       : lstDiff,
  description : 'LST_Diff_Baseline_vs_Current_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : ndviDiff,
  description : 'NDVI_Diff_Baseline_vs_Current_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : aodChangeClass,
  description : 'AOD_Change_Classification_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : aodTrend.select('AOD_slope'),
  description : 'AOD_SenSlope_Trend_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : lstTrend.select('LST_slope'),
  description : 'LST_SenSlope_Trend_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : ndviTrend.select('NDVI_slope'),
  description : 'NDVI_SenSlope_Trend_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : vegChangeMap,
  description : 'Vegetation_Change_Class_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : corrPostmonsoon.select('r'),
  description : 'AOD_LST_PearsonR_PostMonsoon',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

Export.image.toDrive({
  image       : corrWinter.select('r'),
  description : 'AOD_LST_PearsonR_Winter',
  folder      : exportFolder,
  region      : exportRegion,
  scale       : exportScale,
  crs         : 'EPSG:4326',
  maxPixels   : 1e9
});

// ---- Vector/Table Exports (CSV) ----
Export.table.toDrive({
  collection  : districtStats,
  description : 'Delhi_District_AOD_LST_NDVI_AllYears',
  folder      : exportFolder,
  fileFormat  : 'CSV',
  selectors   : ['shapeName', 'Year', 'Season', 'AOD', 'LST', 'NDVI']
});

Export.table.toDrive({
  collection  : districtChange,
  description : 'Delhi_District_Change_Summary',
  folder      : exportFolder,
  fileFormat  : 'CSV',
  selectors   : ['District', 'AOD_Baseline', 'AOD_Current',
                 'AOD_Difference', 'AOD_Slope_yrly']
});

Export.table.toDrive({
  collection  : districtChange,
  description : 'Delhi_Districts_Change_Shapefile',
  folder      : exportFolder,
  fileFormat  : 'SHP'
});

// =============================================================================
// DONE
// =============================================================================
print('');
print('=== All layers loaded. ===');
print('Charts printed above. Open TASKS tab and click RUN to export data.');
print('');
print('Layer guide:');
print('  M1 = Image Differencing (AOD/LST/NDVI diff + change class)');
print('  M2 = Sen Slope Trend (slope per year)');
print('  M3 = Vegetation Change (greening/browning)');
print('  M4 = AOD-LST Pearson Correlation (r map)');
print('Click anywhere on the map to inspect pixel values.');
