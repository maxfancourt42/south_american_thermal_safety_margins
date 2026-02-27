var modis_terra_raw = ee.ImageCollection("MODIS/061/MOD11A1"),
    modis_aqua_raw = ee.ImageCollection("MODIS/061/MYD11A1"),
    amazon_domain = ee.Image("users/MaxFancourt/AmazonENSOSifAssests/AmazonExtent"),
    ROI = 
    /* color: #d63000 */
    /* shown: false */
    /* displayProperties: [
      {
        "type": "rectangle"
      }
    ] */
    ee.Geometry.Polygon(
        [[[-91.34811998123214, 15.330829013367625],
          [-91.34811998123214, -56.87058321370964],
          [-27.891088731232145, -56.87058321370964],
          [-27.891088731232145, 15.330829013367625]]], null, false),
    plots = ee.FeatureCollection("projects/ee-maxfancourt/assets/doc_2026_publication_data/ARBOLES_plot_coordinates_rounded"),
    hgfc = ee.Image("UMD/hansen/global_forest_change_2023_v1_11");



// Global script variables 
var forest_cover_threshold = 95; // Determines how much forest a pixel must contain for it to be called forest and included
var buffer_distance = 500; // Distance plot points are buffered 
var years = ee.List.sequence(2015, 2024,1); // For maps that are averaged over years define the years to average over
var years_full = ee.List.sequence(2002, 2024,1); // For maps that are averaged over the full time period years define the years to average over

// Define thresholds and convert to kelvin
var k_to_dc = 273.15;
var Av_lowland_Amazon_t50 = 47.76408 + k_to_dc;
var Av_lowland_Amazon_t5 = 40.23461 + k_to_dc;
var Av_SA_exWAYSPD_t50 = 47.43895 + k_to_dc;
var Av_SA_exWAYSPD_t5 = 40.5749 + k_to_dc;
var Av_warmest_site_VCR_t50 = 48.44641 + k_to_dc;
var Av_warmest_site_VCR_t5 = 40.04364 + k_to_dc;
var Av_below1000m_t50 = 47.68087 + k_to_dc;
var Av_below1000m_t5 = 40.58174 + k_to_dc;

// Folder to place exports
var foldername = ee.String("Threshold_").cat(ee.Number(forest_cover_threshold).format('%02d')).cat("_files");

// From hansen dataset get 2000 remove all forest lost and add all forest gained
var forest2000 = hgfc.select("treecover2000").gte(forest_cover_threshold).selfMask();
var finalforest = forest2000.subtract(hgfc.select("loss").eq(1)).add(hgfc.select("gain").eq(1)).eq(1).selfMask();

// Calculate total area of forested pixels and export for use in calculating percentages 
var forested_area = finalforest.multiply(ee.Image.pixelArea());
var forested_area_summed = forested_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,forested_area_summed)]), 
                      description: ee.String('forest_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

// Function declarations
// MODIS quality filtering and unit conversion
var bitwiseExtract = function(input, fromBit, toBit) {
  var maskSize = ee.Number(1).add(toBit).subtract(fromBit);
  var mask = ee.Number(1).leftShift(maskSize).subtract(1); 
  return input.rightShift(fromBit).bitwiseAnd(mask);
};

// Apply QA mask looking at modis QA data 
// Bits 0-1 <= 1 (LST produced of both good and other quality)
// Bits 2-5 = 0 (Highest quality data only)
// Bits 4-5 Ignore, any value is ok
// Bits 6-7 = 0 (Average LST error ≤ 1K)
var applyQaMask = function(image) {
  var lst = image.select('LST_Day_1km').multiply(0.02).float();
  var detailedqa = image.select('QC_Day');
  var qaMask = bitwiseExtract(detailedqa, 0, 1).lte(1);
  var usefulness = bitwiseExtract(detailedqa, 2, 3).lte(0);
  var mask = qaMask.and(usefulness);
  return ee.Image(lst).updateMask(mask).copyProperties(image, image.propertyNames());
};

var bufferBy = function(size) {
  return function(feature) {
    return feature.buffer(size);   
  };
};

// Part 1 - Extract time series of land surface temperature for each plot, buffered by user defined amount
// Add all uploaded plots to the map for visulisation
Map.addLayer(plots,{},"plots");

// Apply QA flags to MODIS dataset
var modis_aqua = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2002, 2002, 'year').not());

// Buffer all points in dataset by user defined number (buffer should be provided in metres)
var points10000buffer = plots.map(bufferBy(buffer_distance));
// Add all buffered points to the map for visulisation
Map.addLayer(points10000buffer,{},"buffered points");

// Visualise positions of grid cells and plots
Map.addLayer(modis_aqua.filter(ee.Filter.calendarRange(2020,2020,'year')),{},"modis_aqua", false);

// Reduce modis data to a time series for each buffered point
var reduced = modis_aqua.map(function(image){
  return image.reduceRegions({
    collection:points10000buffer, 
    reducer:ee.Reducer.mean(), 
    scale: 1000
  });
});

// Export reduced data to google drive 
Export.table.toDrive({
  collection: reduced.flatten(),
  description: ee.String('time_series_data_500m_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  fileFormat: 'CSV',
  selectors: ['Plot_code', 'mean', 'system:index'],
  folder: foldername.getInfo()
});

// Part 2 - Create a temp range map for the Amazon domain
// Reduce using percentile reduce 
var percentiles = modis_aqua.reduce(ee.Reducer.percentile([2.5, 97.5])).updateMask(finalforest);

// Add 2.5 and 97.5 percentiles to map for visualisation
Map.addLayer(percentiles.select("LST_Day_1km_p3"),{},"LST_Day_1km_p2.5");
Map.addLayer(percentiles.select("LST_Day_1km_p98"),{},"LST_Day_1km_p97.5");

var subtracted = percentiles.select("LST_Day_1km_p98").subtract(percentiles.select("LST_Day_1km_p3"));

// Calculate 95% max range 
Export.image.toDrive({
  image: percentiles.select("LST_Day_1km_p3"),
  description: ee.String('LST_Day_1km_lower_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 1070000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Calculate 95% max range 
Export.image.toDrive({
  image: percentiles.select("LST_Day_1km_p98"),
  description: ee.String('LST_Day_1km_upper_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 1070000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Calculate 95% max range 
Export.image.toDrive({
  image: subtracted,
  description: ee.String('difference_LST_Day_1km_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 1070000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Part 3 - Create Mean and Max Annual Temperature Map for Region of interest, using only post 2015 data
var modis_mat_data = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2015, 2024,'year'));
var modis_ma = modis_mat_data.mean().updateMask(finalforest);

// Export MAT to drive 
Export.image.toDrive({
  image: modis_ma,
  description: ee.String('mean_LST_1km_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 1070000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Max annual temperature Map
// Calculate the max annual temperature for each year from 2015-2024 and then average
var calculate_max_by_year = function(year){
  return modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(year,year,'year')).max();
};
var max_by_year = ee.ImageCollection(years.map(calculate_max_by_year));
var mean_max_by_year = max_by_year.mean().updateMask(finalforest);

// Export mean_max_annual to drive 
Export.image.toDrive({
  image: mean_max_by_year,
  description: ee.String('mean_max_annual_temp_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 1070000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});


// Part 4 - Mean temperature of the warmest month on average, 2015 onwards only 
// Take modis aqua daily data and convert to monthly averages, using only data from 2015 onwards 
var months = ee.List.sequence(1,12,1);
var modis_aqua_filtered_qa = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2015,2024,'year'));
var CreateMonthlyAverages = function(month) {
  var temp = ee.Image(modis_aqua_filtered_qa.filter(ee.Filter.calendarRange(month,month,'month')).mean().set('system:time_start',ee.Date.fromYMD(2000,month,15).millis())).updateMask(finalforest);
  return temp.addBands(ee.Image.constant(month).toFloat()).select(["LST_Day_1km","constant"],["LST_Day_1km","month"]);
};
var monthly_averages = ee.ImageCollection(months.map(CreateMonthlyAverages));
var warmest_month = monthly_averages.select("LST_Day_1km").reduce(ee.Reducer.max());

// Export MAT to drive 
Export.image.toDrive({
  image: warmest_month,
  description: ee.String('mean_LST_of_warmest_month_only_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 1070000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Part 5 - Number of times that each pixel surpasses threshold 
// Take modis aqua daily data, apply QA mask, and filter to target years
var modis_aqua_filtered_qa = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2015, 2024,'year'));

// go through collection and use threshold temperature to convert image to a binary image 1 = greater than threshold, 0 = less than treshold. 
var ApplyThresholdToCollection = function(collection, threshold){
  // define internal function 
  var ApplyThreshold = function(image){
    return image.gte(threshold);
  };
  return collection.map(ApplyThreshold).sum().updateMask(finalforest).updateMask(amazon_domain);
};

var Av_lowland_Amazon_t50_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_lowland_Amazon_t50);
var Av_lowland_Amazon_t5_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_lowland_Amazon_t5);
var Av_SA_exWAYSPD_t50_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_SA_exWAYSPD_t50);
var Av_SA_exWAYSPD_t5_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_SA_exWAYSPD_t5);
var Av_warmest_site_VCR_t50_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_warmest_site_VCR_t50);
var Av_warmest_site_VCR_t5_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_warmest_site_VCR_t5);
var Av_below1000m_t50_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_below1000m_t50);
var Av_below1000m_t5_sum = ApplyThresholdToCollection(modis_aqua_filtered_qa, Av_below1000m_t5);

// sum entire collection to calculate the total number of days that pixel is greater than the threshold
Map.addLayer(Av_lowland_Amazon_t50_sum,{},"Av_lowland_Amazon_t50_sum", false);
Map.addLayer(Av_lowland_Amazon_t5_sum,{},"Av_lowland_Amazon_t5_sum", false);
Map.addLayer(Av_SA_exWAYSPD_t50_sum,{},"Av_SA_exWAYSPD_t50_sum", false);
Map.addLayer(Av_SA_exWAYSPD_t5_sum,{},"Av_SA_exWAYSPD_t5_sum", false);
Map.addLayer(Av_warmest_site_VCR_t50_sum,{},"Av_warmest_site_VCR_t50_sum", false);
Map.addLayer(Av_warmest_site_VCR_t5_sum,{},"Av_warmest_site_VCR_t5_sum", false);
Map.addLayer(Av_below1000m_t50_sum,{},"t5_warmest_site_sum", false);
Map.addLayer(Av_below1000m_t5_sum,{},"t50_warmest_site_sum", false);

// Export images to drive 
Export.image.toDrive({
  image: Av_lowland_Amazon_t50_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_lowland_Amazon_t50_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_lowland_Amazon_t5_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_lowland_Amazon_t5_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_SA_exWAYSPD_t50_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_SA_exWAYSPD_t50_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_SA_exWAYSPD_t5_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_SA_exWAYSPD_t5_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_warmest_site_VCR_t50_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_warmest_site_VCR_t50_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_warmest_site_VCR_t5_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_warmest_site_VCR_t5_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_below1000m_t50_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_below1000m_t50_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000 , 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: Av_below1000m_t5_sum.toInt().updateMask(amazon_domain).unmask(-99),
  description: ee.String('Av_below1000m_t5_threshold_crossed_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});


// Reduce the collections to count the number of pixels that are greater than 0, multiply by the pixel area, and then sum the entire collection 
// Create area image 
var Av_lowland_Amazon_t50_sum_area = Av_lowland_Amazon_t50_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_lowland_Amazon_t5_sum_area = Av_lowland_Amazon_t5_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_SA_exWAYSPD_t50_sum_area = Av_SA_exWAYSPD_t50_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_SA_exWAYSPD_t5_sum_area = Av_SA_exWAYSPD_t5_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_warmest_site_VCR_t50_sum_area = Av_warmest_site_VCR_t50_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_warmest_site_VCR_t5_sum_area = Av_warmest_site_VCR_t5_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_below1000m_t50_sum_area = Av_below1000m_t50_sum.gt(0).multiply(ee.Image.pixelArea());
var Av_below1000m_t5_sum_area = Av_below1000m_t5_sum.gt(0).multiply(ee.Image.pixelArea());

// Sum total area and export 
var Av_lowland_Amazon_t50_sum_area_summed = Av_lowland_Amazon_t50_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_lowland_Amazon_t5_sum_area_summed = Av_lowland_Amazon_t5_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_SA_exWAYSPD_t50_sum_area_summed = Av_SA_exWAYSPD_t50_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_SA_exWAYSPD_t5_sum_area_summed = Av_SA_exWAYSPD_t5_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_warmest_site_VCR_t50_sum_area_summed = Av_warmest_site_VCR_t50_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_warmest_site_VCR_t5_sum_area_summed = Av_warmest_site_VCR_t5_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_below1000m_t50_sum_area_summed = Av_below1000m_t50_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
var Av_below1000m_t5_sum_summed = Av_below1000m_t5_sum_area.reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});

Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_lowland_Amazon_t50_sum_area_summed)]), 
                      description: ee.String('Av_lowland_Amazon_t50_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_lowland_Amazon_t5_sum_area_summed)]), 
                      description: ee.String('Av_lowland_Amazon_t5_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_SA_exWAYSPD_t50_sum_area_summed)]), 
                      description: ee.String('Av_SA_exWAYSPD_t50_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_SA_exWAYSPD_t5_sum_area_summed)]), 
                      description: ee.String('Av_SA_exWAYSPD_t5_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_warmest_site_VCR_t50_sum_area_summed)]), 
                      description: ee.String('Av_warmest_site_VCR_t50_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_warmest_site_VCR_t5_sum_area_summed)]), 
                      description: ee.String('Av_warmest_site_VCR_t5_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_below1000m_t50_sum_area_summed)]), 
                      description: ee.String('Av_below1000m_t50_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null,Av_below1000m_t5_sum_summed)]), 
                      description: ee.String('Av_below1000m_t5_threshold_crossed_area_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

// Part 6 - Create tables that show the % of forested areas surpassing thresholds for the whle timeseries (2002 - 2024 on an annual basis), if a pixel crosses threshold mulitple times a year, this still counts just as one
var ApplyThresholdToCollectionSumOncePerYear = function(collection, threshold, years){
  // Go through and apply threshold to all images
  var apply_threshold = function(image){
    return image.addBands(image.gte(threshold)).select(["LST_Day_1km", "LST_Day_1km_1"],["LST_Day_1km", "threshold"]).select("threshold").updateMask(finalforest).updateMask(amazon_domain);
  };
  var treshold_applied = collection.map(apply_threshold).select("threshold");

  // Filter to each year and sum 
  var __sum_by_year__ = function(year){
    return ee.ImageCollection(treshold_applied.filter(ee.Filter.calendarRange(year, year, 'year'))).sum().gte(1).set('system:time_start',ee.Date.fromYMD(year,6,15).millis());
  };
  var sum_by_year_applied = ee.ImageCollection(years.map(__sum_by_year__));
  
  // Sum by each year and export to a common table
  var output2002 = sum_by_year_applied.filter(ee.Filter.calendarRange(2002, 2002, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2003 = sum_by_year_applied.filter(ee.Filter.calendarRange(2003, 2003, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2004 = sum_by_year_applied.filter(ee.Filter.calendarRange(2004, 2004, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2005 = sum_by_year_applied.filter(ee.Filter.calendarRange(2005, 2005, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2006 = sum_by_year_applied.filter(ee.Filter.calendarRange(2006, 2006, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2007 = sum_by_year_applied.filter(ee.Filter.calendarRange(2007, 2007, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2008 = sum_by_year_applied.filter(ee.Filter.calendarRange(2008, 2008, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2009 = sum_by_year_applied.filter(ee.Filter.calendarRange(2009, 2009, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2010 = sum_by_year_applied.filter(ee.Filter.calendarRange(2010, 2010, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2011 = sum_by_year_applied.filter(ee.Filter.calendarRange(2011, 2011, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2012 = sum_by_year_applied.filter(ee.Filter.calendarRange(2012, 2012, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2013 = sum_by_year_applied.filter(ee.Filter.calendarRange(2013, 2013, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2014 = sum_by_year_applied.filter(ee.Filter.calendarRange(2014, 2014, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2015 = sum_by_year_applied.filter(ee.Filter.calendarRange(2015, 2015, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2016 = sum_by_year_applied.filter(ee.Filter.calendarRange(2016, 2016, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2017 = sum_by_year_applied.filter(ee.Filter.calendarRange(2017, 2017, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2018 = sum_by_year_applied.filter(ee.Filter.calendarRange(2018, 2018, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2019 = sum_by_year_applied.filter(ee.Filter.calendarRange(2019, 2019, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2020 = sum_by_year_applied.filter(ee.Filter.calendarRange(2020, 2020, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2021 = sum_by_year_applied.filter(ee.Filter.calendarRange(2021, 2021, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2022 = sum_by_year_applied.filter(ee.Filter.calendarRange(2022, 2022, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2023 = sum_by_year_applied.filter(ee.Filter.calendarRange(2023, 2023, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  var output2024 = sum_by_year_applied.filter(ee.Filter.calendarRange(2024, 2024, 'year')).sum().toInt().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: ROI, scale: 1000, maxPixels : 1e18});
  
  var export_2002 = ee.Feature(null).set({"year": 2002, "threshold": output2002.get("threshold")});
  var export_2003 = ee.Feature(null).set({"year": 2003, "threshold": output2003.get("threshold")});
  var export_2004 = ee.Feature(null).set({"year": 2004, "threshold": output2004.get("threshold")});
  var export_2005 = ee.Feature(null).set({"year": 2005, "threshold": output2005.get("threshold")});
  var export_2006 = ee.Feature(null).set({"year": 2006, "threshold": output2006.get("threshold")});
  var export_2007 = ee.Feature(null).set({"year": 2007, "threshold": output2007.get("threshold")});
  var export_2008 = ee.Feature(null).set({"year": 2008, "threshold": output2008.get("threshold")});
  var export_2009 = ee.Feature(null).set({"year": 2009, "threshold": output2009.get("threshold")});
  var export_2010 = ee.Feature(null).set({"year": 2010, "threshold": output2010.get("threshold")});
  var export_2011 = ee.Feature(null).set({"year": 2011, "threshold": output2011.get("threshold")});
  var export_2012 = ee.Feature(null).set({"year": 2012, "threshold": output2012.get("threshold")});
  var export_2013 = ee.Feature(null).set({"year": 2013, "threshold": output2013.get("threshold")});
  var export_2014 = ee.Feature(null).set({"year": 2014, "threshold": output2014.get("threshold")});
  var export_2015 = ee.Feature(null).set({"year": 2015, "threshold": output2015.get("threshold")});
  var export_2016 = ee.Feature(null).set({"year": 2016, "threshold": output2016.get("threshold")});
  var export_2017 = ee.Feature(null).set({"year": 2017, "threshold": output2017.get("threshold")});
  var export_2018 = ee.Feature(null).set({"year": 2018, "threshold": output2018.get("threshold")});
  var export_2019 = ee.Feature(null).set({"year": 2019, "threshold": output2019.get("threshold")});
  var export_2020 = ee.Feature(null).set({"year": 2020, "threshold": output2020.get("threshold")});
  var export_2021 = ee.Feature(null).set({"year": 2021, "threshold": output2021.get("threshold")});
  var export_2022 = ee.Feature(null).set({"year": 2022, "threshold": output2022.get("threshold")});
  var export_2023 = ee.Feature(null).set({"year": 2023, "threshold": output2023.get("threshold")});
  var export_2024 = ee.Feature(null).set({"year": 2024, "threshold": output2024.get("threshold")});
  
  return ee.FeatureCollection([export_2002, export_2003, export_2004, export_2005, export_2006, export_2007, export_2008, export_2009, export_2010, export_2011, export_2012, export_2013, export_2014, export_2015, export_2016, export_2017, export_2018, export_2019, export_2020, export_2021, export_2022, export_2023, export_2024]);
};

// Take the thresholded data 
// Take modis aqua daily data, apply QA mask, and filter to target years
var modis_aqua_filtered_qa = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2002, 2024,'year'));

// Apply threshold function to convert images to binaries depending on whether each image crosses the threshold or not
var Av_lowland_Amazon_t50_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_lowland_Amazon_t50, years_full);
var Av_lowland_Amazon_t5_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_lowland_Amazon_t5, years_full);
var Av_SA_exWAYSPD_t50_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_SA_exWAYSPD_t50, years_full);
var Av_SA_exWAYSPD_t5_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_SA_exWAYSPD_t5, years_full);
var Av_warmest_site_VCR_t50_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_warmest_site_VCR_t50, years_full);
var Av_warmest_site_VCR_t5_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_warmest_site_VCR_t5, years_full);
var Av_below1000m_t50_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_below1000m_t50, years_full);
var Av_below1000m_t5_sum = ApplyThresholdToCollectionSumOncePerYear(modis_aqua_filtered_qa, Av_below1000m_t5, years_full);

// Export to drive
Export.table.toDrive({collection: Av_lowland_Amazon_t50_sum, 
                      description: ee.String('Av_lowland_Amazon_t50_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: Av_lowland_Amazon_t5_sum, 
                      description: ee.String('Av_lowland_Amazon_t5_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: Av_SA_exWAYSPD_t50_sum, 
                      description: ee.String('Av_SA_exWAYSPD_t50_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: Av_SA_exWAYSPD_t5_sum, 
                      description: ee.String('Av_SA_exWAYSPD_t5_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });

Export.table.toDrive({collection: Av_warmest_site_VCR_t50_sum, 
                      description: ee.String('Av_warmest_site_VCR_t50_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: Av_warmest_site_VCR_t5_sum, 
                      description: ee.String('Av_warmest_site_VCR_t5_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: Av_below1000m_t50_sum, 
                      description: ee.String('Av_below1000m_t50_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      
Export.table.toDrive({collection: Av_below1000m_t5_sum, 
                      description: ee.String('Av_below1000m_t5_annual_threshold_sum_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
                      folder: foldername.getInfo()
                      });
                      

// Part 7 - Thermal Safety Margin Maps 
// Map of upper 95th percentile for each forest pixel using 2015-2024 LST minus the AV lowland Amazon Thresholds
// Prepare modis data  
var modis_aqua_filtered_qa = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2015, 2024,'year'));

// Reduce to upper percentile 
var percentiles = modis_aqua_filtered_qa.reduce(ee.Reducer.percentile([97.5])).updateMask(finalforest).updateMask(amazon_domain);

// Select the upper percentile and create the required added 
var global_upper_percentile = percentiles.select("LST_Day_1km_p98");

// Create the layers for export 
var upper95_minus_av_lowland_t50 = global_upper_percentile.subtract(Av_lowland_Amazon_t50);
var upper95_minus_av_lowland_t5 = global_upper_percentile.subtract(Av_lowland_Amazon_t5);

// Export
Export.image.toDrive({
  image: upper95_minus_av_lowland_t50,
  description: ee.String('upper95_minus_av_lowland_t50_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: upper95_minus_av_lowland_t5,
  description: ee.String('upper95_minus_av_lowland_t5_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Map of Amax, max recorded temp for each forest pixel for each year between 2015-2024, averaged across this time period minus the Av_lowland_Amazon thresholds
var modis_aqua_filtered_qa = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2015, 2024,'year'));

// Find the max pixel value per year
var max_pixel_per_by_year = function(year){
  return modis_aqua_filtered_qa.filter(ee.Filter.calendarRange(year, year,'year')).max();
};
var averaged_max_pixel_value = ee.ImageCollection(years.map(max_pixel_per_by_year)).mean().updateMask(finalforest).updateMask(amazon_domain);

// Find average and subtract thresholds to create export images 
var amax_minus_av_lowland_t50 = averaged_max_pixel_value.subtract(Av_lowland_Amazon_t50);

var amax_minus_av_lowland_t5 = averaged_max_pixel_value.subtract(Av_lowland_Amazon_t5);

// Export
Export.image.toDrive({
  image: amax_minus_av_lowland_t50,
  description: ee.String('amax_minus_av_lowland_t50_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: amax_minus_av_lowland_t5,
  description: ee.String('amax_minus_av_lowland_t5_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

// Map of absolute max recorded temperature for each pixel, minus the Av_lowland_Amazon thresholds
var modis_aqua_filtered_qa = modis_aqua_raw.map(applyQaMask).filter(ee.Filter.calendarRange(2015, 2024,'year'));

// Find the highest value per pixel
var absolute_max_pixel_value = modis_aqua_filtered_qa.max().updateMask(finalforest).updateMask(amazon_domain);

// Subtract the thresholds to create export images
var absolute_max_minus_av_lowland_t50 = absolute_max_pixel_value.subtract(Av_lowland_Amazon_t50);

var absolute_max_pixel_av_lowland_t5 = absolute_max_pixel_value.subtract(Av_lowland_Amazon_t5);

// Export
Export.image.toDrive({
  image: absolute_max_minus_av_lowland_t50,
  description: ee.String('absolute_max_minus_av_lowland_t50_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});

Export.image.toDrive({
  image: absolute_max_pixel_av_lowland_t5,
  description: ee.String('absolute_max_pixel_av_lowland_t5_').cat(ee.Number(forest_cover_threshold).format('%02d')).getInfo(),
  maxPixels : 10000000000000, 
  scale: 1000,
  region: ROI,
  folder: foldername.getInfo()
});