# Manduwala Forest Canopy Moisture (NDMI) & Greenness (NDVI) — Google Earth Engine Preprocessing Script

**Study Area:** Manduwala, western Dehradun, Uttarakhand, India (`~30.360°N, 77.930°E`, WGS84 / EPSG:4326)  
**Observation Period:** 2019–2026 (Pre-monsoon and Post-monsoon composites)  
**Sampling Design:** 300 sample points (150 in Zone 1, 150 in Zone 2; 2,400 point-year records across 8 years)

## Usage Notes

* Replace the placeholder `randomPoints` block in Section 6 with your saved 300-point `FeatureCollection` (`point_id`, `zone`, `lat`, `lon`) so point identifiers and coordinates align directly with your local dataset.
* Adjust the seasonal date windows (`04-15` to `05-20` for pre-monsoon; `10-15` to `11-15` for post-monsoon), cloud/shadow mask rules, terrain elevation product, or rainfall dataset if your original GEE run used different parameters.

## Google Earth Engine Script (JavaScript)

```javascript
// ============================================================================
// MANDUWALA FOREST CANOPY MOISTURE (NDMI) & GREENNESS (NDVI) PREPROCESSING
// Study area: Manduwala, western Dehradun, Uttarakhand, India (~30.360°N, 77.930°E)
// Period: 2019–2026 (Pre-monsoon & Post-monsoon composites)
// ============================================================================

// 1. Define nested rectangular study zones (WGS84 / EPSG:4326)
var zone1Geom = ee.Geometry.Polygon([[
  [77.915, 30.352],
  [77.945, 30.352],
  [77.945, 30.368],
  [77.915, 30.368],
  [77.915, 30.352]
]], null, false);

var zone2Geom = ee.Geometry.Polygon([[
  [77.920, 30.356],
  [77.940, 30.356],
  [77.940, 30.364],
  [77.920, 30.364],
  [77.920, 30.356]
]], null, false);

var studyBounds = zone1Geom.buffer(1000).bounds();

// 2. Sentinel-2 SR cloud/shadow mask (SCL band) & spectral indices
function maskS2sr(img) {
  var scl = img.select('SCL');
  // Keep valid surface/vegetation/soil classes; mask saturated, cloud shadow,
  // medium/high cloud probability, cirrus, and snow/ice
  var clearMask = scl.neq(1)
    .and(scl.neq(3))
    .and(scl.neq(7))
    .and(scl.neq(8))
    .and(scl.neq(9))
    .and(scl.neq(10))
    .and(scl.neq(11));

  var ndvi = img.normalizedDifference(['B8', 'B4'])
    .rename('NDVI')
    .updateMask(clearMask);

  var ndmi = img.normalizedDifference(['B8', 'B11'])
    .rename('NDMI')
    .updateMask(clearMask);

  return img.addBands([ndvi, ndmi])
    .updateMask(clearMask)
    .copyProperties(img, ['system:time_start']);
}

function buildSeasonalComposite(year, startMMDD, endMMDD, prefix) {
  var startDate = ee.Date.fromYMD(year, ee.Number.parse(startMMDD.split('-')[0]), ee.Number.parse(startMMDD.split('-')[1]));
  var endDate = ee.Date.fromYMD(year, ee.Number.parse(endMMDD.split('-')[0]), ee.Number.parse(endMMDD.split('-')[1]));

  var col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(studyBounds)
    .filterDate(startDate, endDate)
    .map(maskS2sr);

  var count = col.size();
  var dates = col.aggregate_array('system:time_start').map(function(t) {
    return ee.Date(t).format('YYYY-MM-dd');
  });

  // Median composite across clear pixels
  var comp = col.median().select(['NDMI', 'NDVI'], [prefix + '_NDMI', prefix + '_NDVI']);
  return {
    image: comp,
    sceneCount: count,
    dates: dates
  };
}

// 3. Topographic covariates (SRTM 30 m -> elevation, slope_deg, northness, eastness)
var dem = ee.Image('USGS/SRTMGL1_003').select('elevation');
var terrain = ee.Terrain.products(dem);
var slopeDeg = terrain.select('slope').rename('slope_deg');
var aspectRad = terrain.select('aspect').multiply(Math.PI / 180);
var northness = aspectRad.cos().rename('northness');
var eastness = aspectRad.sin().rename('eastness');
var topoStack = dem.addBands([slopeDeg, northness, eastness]);

// 4. ESA WorldCover (10 m) land-cover class & distance to non-tree cover (class != 10)
var worldCover = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map').rename('lc_class');
var treeMask = worldCover.eq(10);
var nonTreeMask = worldCover.neq(10);
var distNonTreeM = nonTreeMask.not().fastDistanceTransform(256).sqrt()
  .multiply(ee.Image.pixelArea().sqrt())
  .rename('dist_non_tree_m');

// 5. Annual monsoon rainfall (CHIRPS daily: June–September)
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY');

// 6. Build annual point-year feature collection across 2019–2026
var years = ee.List.sequence(2019, 2026);

// Example: if using an existing FeatureCollection of 300 points with 'point_id' and 'zone',
// replace `samplePoints` below with your imported points asset/collection.
var z1Points = ee.FeatureCollection.randomPoints({
  region: zone1Geom,
  points: 150,
  seed: 42
}).map(function(f) {
  return f.set({'zone': 1});
});

var z2Points = ee.FeatureCollection.randomPoints({
  region: zone2Geom,
  points: 150,
  seed: 84
}).map(function(f) {
  return f.set({'zone': 2});
});

var samplePoints = z1Points.merge(z2Points).map(function(f, idx) {
  var coords = f.geometry().coordinates();
  return f.set({
    'point_id': ee.String('PT_').cat(ee.Number(idx).format('%03d')),
    'lon': coords.get(0),
    'lat': coords.get(1)
  });
});

var panelFC = ee.FeatureCollection(years.map(function(y) {
  y = ee.Number(y);
  // Pre-monsoon window (late April – mid May) & Post-monsoon window (mid Oct – mid Nov)
  var pre = buildSeasonalComposite(y, '04-15', '05-20', 'pre');
  var post = buildSeasonalComposite(y, '10-15', '11-15', 'post');

  var rainTotal = chirps
    .filterBounds(studyBounds)
    .filterDate(ee.Date.fromYMD(y, 6, 1), ee.Date.fromYMD(y, 9, 30).advance(1, 'day'))
    .sum()
    .rename('monsoon_rain_mm');

  var yearStack = pre.image
    .addBands(post.image)
    .addBands(rainTotal)
    .addBands(topoStack)
    .addBands(worldCover)
    .addBands(distNonTreeM)
    .addBands(ee.Image.constant(y).toInt().rename('year'));

  return yearStack.sampleRegions({
    collection: samplePoints,
    scale: 10,
    geometries: false
  });
})).flatten();

// 7. Export table to Google Drive
Export.table.toDrive({
  collection: panelFC,
  description: 'Manduwala_Forest_Moisture_Enriched_2019_2026',
  fileFormat: 'CSV'
});
```
