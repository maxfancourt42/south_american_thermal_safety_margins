var ERA5 = ee.ImageCollection("ECMWF/ERA5_LAND/HOURLY"),
    ERA5monthly = ee.ImageCollection("ECMWF/ERA5_LAND/MONTHLY"),
    ROI = 
    /* color: #d63000 */
    /* shown: false */
    /* displayProperties: [
      {
        "type": "rectangle"
      }
    ] */
    ee.Geometry.Polygon(
        [[[-74.62435301588121, -0.20272332588520903],
          [-74.62435301588121, -15.818177459421076],
          [-49.48763426588121, -15.818177459421076],
          [-49.48763426588121, -0.20272332588520903]]], null, false),
    plots = ee.FeatureCollection("projects/ee-maxfancourt/assets/doc_2026_publication_data/ARBOLES_plot_coordinates_rounded");


// Selected air temp 2m from monhtly ERA5 image collection
var airtempmonthly = ERA5monthly.select("temperature_2m");

// Calculate mean temperature for each month using past five years of data 
var months = ee.List.sequence(1,12,1);
var airtempmonthlyfiltered = airtempmonthly.filter(ee.Filter.calendarRange(2022-5,2024,'year'));

var CreateMonthlyAverages = function(month) {
  var temp = ee.Image(airtempmonthlyfiltered.filter(ee.Filter.calendarRange(month,month,'month')).mean().set('system:time_start',ee.Date.fromYMD(2000,month,15).millis())).clip(ROI);
  return temp.addBands(ee.Image.constant(month).toFloat()).addBands(temp.multiply(ee.Number(-1))).select(["temperature_2m","constant","temperature_2m_1"],["temperature_2m","month","temperature_2m_inverse"]);
};

var monthlyaverages = ee.ImageCollection(months.map(CreateMonthlyAverages));
print(monthlyaverages);

Map.addLayer(monthlyaverages.select("temperature_2m"),{},"monthlyaverages");

Map.addLayer(monthlyaverages.qualityMosaic("temperature_2m").reproject('EPSG:4326', null, 10000),{},"MonthofMax");
Map.addLayer(monthlyaverages.qualityMosaic("temperature_2m_inverse").reproject('EPSG:4326', null, 10000),{},"MonthofMin");

// Add plots to map
Map.addLayer(plots,{},"Plots");

// Convert the hourly data to daily min
// filter daily data to five year time frame
var airtemphourlyfiltered = ERA5.filter(ee.Filter.calendarRange(2022-5,2024,'year'));
// Calculate the difference in days 
var startdate = ee.Date.fromYMD(2022-5, 1, 1);
var enddate = ee.Date.fromYMD(2022, 12, 31);

var difference = enddate.difference(startdate,"days");
var daysequence = ee.List.sequence(1,difference,1);

// function to calculate min-max
var ConvertToDailyMinMax = function(currentday) {
  var currentenddate = startdate.advance(currentday,"days");
  // Get current month and year 
  return ERA5.select("temperature_2m").filter(ee.Filter.date(currentenddate, currentenddate.advance(1,"days"))).reduce(ee.Reducer.minMax()).set('system:time_start',currentenddate.millis());
};

var minmaxdailyIC = ee.ImageCollection(daysequence.map(ConvertToDailyMinMax));

// Calculate mean/SD monthly min and max temperatures
var months = ee.List.sequence(1,12,1);
var CreateMonthlyAveragesMinMax = function(month) {
  var tempmaxmean = ee.Image(minmaxdailyIC.select("temperature_2m_max").filter(ee.Filter.calendarRange(month,month,'month')).mean().set('system:time_start',ee.Date.fromYMD(2000,month,15).millis())).clip(ROI);
  var tempmaxstd = ee.Image(minmaxdailyIC.select("temperature_2m_max").filter(ee.Filter.calendarRange(month,month,'month')).reduce(ee.Reducer.stdDev()).set('system:time_start',ee.Date.fromYMD(2000,month,15).millis())).clip(ROI);
  var tempminmean = ee.Image(minmaxdailyIC.select("temperature_2m_min").filter(ee.Filter.calendarRange(month,month,'month')).mean().set('system:time_start',ee.Date.fromYMD(2000,month,15).millis())).clip(ROI);
  var tempminstd = ee.Image(minmaxdailyIC.select("temperature_2m_min").filter(ee.Filter.calendarRange(month,month,'month')).reduce(ee.Reducer.stdDev()).set('system:time_start',ee.Date.fromYMD(2000,month,15).millis())).clip(ROI);
  var meanmonthlyoverall = ee.Image(airtempmonthlyfiltered.select("temperature_2m").filter(ee.Filter.calendarRange(month,month,'month')).mean().set('system:time_start',ee.Date.fromYMD(2000,month,15).millis()))
  return tempmaxmean.addBands(tempmaxstd).addBands(tempminmean).addBands(tempminstd).addBands(meanmonthlyoverall);
};

var output = ee.ImageCollection(months.map(CreateMonthlyAveragesMinMax));

var GetPointsValueFromLayer = function(feature){
  // Get jan data 
  var jantempmaxmean = output.filter(ee.Filter.calendarRange(1,1,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var febtempmaxmean = output.filter(ee.Filter.calendarRange(2,2,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var martempmaxmean = output.filter(ee.Filter.calendarRange(3,3,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var aprtempmaxmean = output.filter(ee.Filter.calendarRange(4,4,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var maytempmaxmean = output.filter(ee.Filter.calendarRange(5,5,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var juntempmaxmean = output.filter(ee.Filter.calendarRange(6,6,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var jultempmaxmean = output.filter(ee.Filter.calendarRange(7,7,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var augtempmaxmean = output.filter(ee.Filter.calendarRange(8,8,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var septempmaxmean = output.filter(ee.Filter.calendarRange(9,9,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var octtempmaxmean = output.filter(ee.Filter.calendarRange(10,10,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var novtempmaxmean = output.filter(ee.Filter.calendarRange(11,11,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  var dectempmaxmean = output.filter(ee.Filter.calendarRange(12,12,'month')).first().reduceRegion(ee.Reducer.mean(), feature.geometry(), 10000);
  
  //set the value to the feature as a property
  return feature.set({"1tempmaxmean": jantempmaxmean.get('temperature_2m_max'),
    "1tempmaxstd": jantempmaxmean.get('temperature_2m_max_stdDev'),
    "1tempminmean": jantempmaxmean.get('temperature_2m_min'),
    "1tempminstd": jantempmaxmean.get('temperature_2m_min_stdDev'),
    "1meanmonthly": jantempmaxmean.get('temperature_2m'),
    
    "2tempmaxmean": febtempmaxmean.get('temperature_2m_max'),
    "2tempmaxstd": febtempmaxmean.get('temperature_2m_max_stdDev'),
    "2tempminmean": febtempmaxmean.get('temperature_2m_min'),
    "2tempminstd": febtempmaxmean.get('temperature_2m_min_stdDev'),
    "2meanmonthly": febtempmaxmean.get('temperature_2m'),
    
    "3tempmaxmean": martempmaxmean.get('temperature_2m_max'),
    "3tempmaxstd": martempmaxmean.get('temperature_2m_max_stdDev'),
    "3tempminmean": martempmaxmean.get('temperature_2m_min'),
    "3tempminstd": martempmaxmean.get('temperature_2m_min_stdDev'),
    "3meanmonthly": martempmaxmean.get('temperature_2m'),
    
    "4tempmaxmean": aprtempmaxmean.get('temperature_2m_max'),
    "4tempmaxstd": aprtempmaxmean.get('temperature_2m_max_stdDev'),
    "4tempminmean": aprtempmaxmean.get('temperature_2m_min'),
    "4tempminstd": aprtempmaxmean.get('temperature_2m_min_stdDev'),
    "4meanmonthly": aprtempmaxmean.get('temperature_2m'),
    
    "5tempmaxmean": maytempmaxmean.get('temperature_2m_max'),
    "5tempmaxstd": maytempmaxmean.get('temperature_2m_max_stdDev'),
    "5tempminmean": maytempmaxmean.get('temperature_2m_min'),
    "5tempminstd": maytempmaxmean.get('temperature_2m_min_stdDev'),
    "5meanmonthly": maytempmaxmean.get('temperature_2m'),
    
    "6tempmaxmean": juntempmaxmean.get('temperature_2m_max'),
    "6tempmaxstd": juntempmaxmean.get('temperature_2m_max_stdDev'),
    "6tempminmean": juntempmaxmean.get('temperature_2m_min'),
    "6tempminstd": juntempmaxmean.get('temperature_2m_min_stdDev'),
    "6meanmonthly": juntempmaxmean.get('temperature_2m'),
    
    "7tempmaxmean": jultempmaxmean.get('temperature_2m_max'),
    "7tempmaxstd": jultempmaxmean.get('temperature_2m_max_stdDev'),
    "7tempminmean": jultempmaxmean.get('temperature_2m_min'),
    "7tempminstd": jultempmaxmean.get('temperature_2m_min_stdDev'),
    "7meanmonthly": jultempmaxmean.get('temperature_2m'),
    
    "8tempmaxmean": augtempmaxmean.get('temperature_2m_max'),
    "8tempmaxstd": augtempmaxmean.get('temperature_2m_max_stdDev'),
    "8tempminmean": augtempmaxmean.get('temperature_2m_min'),
    "8tempminstd": augtempmaxmean.get('temperature_2m_min_stdDev'),
    "8meanmonthly": augtempmaxmean.get('temperature_2m'),
    
    "9tempmaxmean": septempmaxmean.get('temperature_2m_max'),
    "9tempmaxstd": septempmaxmean.get('temperature_2m_max_stdDev'),
    "9tempminmean": septempmaxmean.get('temperature_2m_min'),
    "9tempminstd": septempmaxmean.get('temperature_2m_min_stdDev'),
    "9meanmonthly": septempmaxmean.get('temperature_2m'),
    
    "10tempmaxmean": octtempmaxmean.get('temperature_2m_max'),
    "10tempmaxstd": octtempmaxmean.get('temperature_2m_max_stdDev'),
    "10tempminmean": octtempmaxmean.get('temperature_2m_min'),
    "10tempminstd": octtempmaxmean.get('temperature_2m_min_stdDev'),
    "10meanmonthly": octtempmaxmean.get('temperature_2m'),
    
    "11tempmaxmean": novtempmaxmean.get('temperature_2m_max'),
    "11tempmaxstd": novtempmaxmean.get('temperature_2m_max_stdDev'),
    "11tempminmean": novtempmaxmean.get('temperature_2m_min'),
    "11tempminstd": novtempmaxmean.get('temperature_2m_min_stdDev'),
    "11meanmonthly": novtempmaxmean.get('temperature_2m'),
    
    "12tempmaxmean": dectempmaxmean.get('temperature_2m_max'),
    "12tempmaxstd": dectempmaxmean.get('temperature_2m_max_stdDev'),
    "12tempminmean": dectempmaxmean.get('temperature_2m_min'),
    "12tempminstd": dectempmaxmean.get('temperature_2m_min_stdDev'),
    "12meanmonthly": dectempmaxmean.get('temperature_2m'),
  });
};

// Convert the table to a feature collection for use
var tableFC = ee.FeatureCollection(plots);
var results = tableFC.map(GetPointsValueFromLayer);
print(results);
Export.table.toDrive(results);

