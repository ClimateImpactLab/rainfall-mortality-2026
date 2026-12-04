#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <filesystem>
#include <stdio.h>
#include <mpi.h>
#include <tiffio.h>
#include <geotiffio.h>
#include <xtiffio.h>
#include <datastr/GeographicMap.h>
#include <datastr/NetCDFGeographicMap.h>
#include <datastr/ConstantGeographicMap.h>
#include <datastr/DelayedTemporalGeographicMap.h>
#include <datastr/DelayedPartialConfidenceTemporalGeographicMap.h>
#include <datastr/TimeSeries.h>
#include <datastr/DividedRange.h>
#include <datastr/FileFormats.h>
#include <metrics/OLS.h>
#include <measure/Inds.h>
#include <memory/SerializationTools.h>
#include "../hydronet/HydroNet.h"
#include "../hydronet/HydroRun.h"
#include "../hydronet/ConstantForcing.h"
#include "../hydronet/NetCDFForcing.h"
#include "../hydronet/TemperatureForcing.h"
#include "../hydronet/NetCDFOutput.h"

const int originalFirstYear = 1950;
const int originalFirstMonth = 1;
const int finalYear = 2025;
const int finalMonth = 12;

const bool regenerate = false;
const bool skipExistingOutput = true;

std::filesystem::path outputDirectory =
  "/project/cil/gcp/climate/ERA5-LAND-GLOBAL/processed/daily";

std::filesystem::path datadir = "/home/jrising/flooding";

using namespace openworld;

std::vector<std::string> parseCsvLine(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    bool quoted = false;

    for (size_t i = 0; i < line.size(); ++i) {
        char c = line[i];

        if (c == '"') {
            // RFC-style escaped quote: ""
            if (quoted && i + 1 < line.size() && line[i + 1] == '"') {
                field += '"';
                ++i;
            } else {
                quoted = !quoted;
            }
        } else if (c == ',' && !quoted) {
            fields.push_back(field);
            field.clear();
        } else {
            field += c;
        }
    }

    if (quoted)
        throw std::runtime_error("Unclosed quote in CSV row.");

    fields.push_back(field);
    return fields;
}

std::vector<HydroOutputNode*> loadKnownOutputNodes(string filepath) {
    std::ifstream file(filepath);
    if (!file)
      throw std::runtime_error("Could not open: " + filepath);
    
    std::string line;
    // Read the very first line for headers
    if (!std::getline(file, line))
      throw runtime_error("Error: File is empty");

    int latIdx = -1, lonIdx = -1;

    // Identify column indexes for 'lat' and 'lon'
    auto headers = parseCsvLine(line);
    for (int i = 0; i < static_cast<int>(headers.size()); ++i) {
      std::string& header = headers[i];
      header.erase(std::remove_if(header.begin(), header.end(),
				  [](unsigned char c) { return std::isspace(c); }),
		   header.end());

      if (header == "lat") latIdx = i;
      if (header == "lon") lonIdx = i;
    }

    // Validate that both columns exist
    if (latIdx == -1 || lonIdx == -1)
      throw runtime_error("Error: Could not find 'lat' or 'lon' columns in header.");

    std::vector<HydroOutputNode*> nodes;

    // Read the remaining data lines
    while (std::getline(file, line)) {
	auto fields = parseCsvLine(line);
	
	if (latIdx < static_cast<int>(fields.size()) &&
	    lonIdx < static_cast<int>(fields.size())) {
	  nodes.push_back(new HydroOutputNode(std::stod(fields[latIdx]),
					      std::stod(fields[lonIdx])));
	}
    }

    file.close();

    return nodes;
}

// Helper: loadGeoTransform reads pixel-to-world transform
bool loadGeoTransform(TIFF* tiff, double gt[6]) {
    // gt convention (GDAL-style):
    // gt[0] = top-left x
    // gt[1] = w-e pixel resolution
    // gt[2] = row rotation (typically 0)
    // gt[3] = top-left y
    // gt[4] = column rotation (typically 0)
    // gt[5] = n-s pixel resolution (typically negative)

    double *tiePoints = nullptr;
    double *pixelScale = nullptr;
    int countTiePoints = 0, countPixelScale = 0;

    if (TIFFGetField(tiff, TIFFTAG_GEOTIEPOINTS, &countTiePoints, &tiePoints) &&
        TIFFGetField(tiff, TIFFTAG_GEOPIXELSCALE, &countPixelScale, &pixelScale) &&
        countTiePoints >= 6 && countPixelScale >= 2) {

        // Assume first tie point is upper-left corner or some reference point
        double i = tiePoints[0];
        double j = tiePoints[1];
        double x = tiePoints[3];
        double y = tiePoints[4];

        double scaleX = pixelScale[0];
        double scaleY = pixelScale[1];

        // Simple north-up assumption: no rotation
        gt[1] = scaleX;
        gt[2] = 0.0;
        gt[4] = 0.0;
        gt[5] = -fabs(scaleY); // y decreases as row increases

        // Compute top-left corner georeferenced coords (for (0,0)):
        // x_geo = x + (0 - i)*scaleX
        // y_geo = y + (0 - j)*scaleY
        gt[0] = x - i * scaleX;
        gt[3] = y - j * scaleY;

        return true;
    }

    return false;
}

struct YearMonth {
  int year;
  int month;
};

bool isLeapYear(int year) {
  return (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
}

unsigned daysInMonth(int year, int month) {
  static const unsigned days[] =
    {31,28,31,30,31,30,31,31,30,31,30,31};

  return (month == 2 && isLeapYear(year)) ? 29 : days[month - 1];
}

void incrementMonth(YearMonth& ym) {
  ++ym.month;
  if (ym.month == 13) {
    ym.month = 1;
    ++ym.year;
  }
}

std::filesystem::path hydroOutputPath(
    const std::filesystem::path& directory,
    int year, int month) {

  std::ostringstream name;
  name << "hydronet_" << year << "_"
       << std::setw(2) << std::setfill('0') << month
       << ".nc4";

  return directory / name.str();
}

bool completedHydroOutputMonth(
    const std::filesystem::path& directory,
    int year, int month) {

  std::filesystem::path path = hydroOutputPath(directory, year, month);

  if (!std::filesystem::exists(path))
    return false;

  try {
    netCDF::NcFile file(path.string(), netCDF::NcFile::read);

    netCDF::NcVarAtt completeAtt = file.getAtt("hydronet_complete");
    if (completeAtt.isNull())
      return false;

    int complete = 0;
    completeAtt.getValues(&complete);

    netCDF::NcVar river = file.getVar("river_m3_day");
    netCDF::NcVar storage = file.getVar("stored_water_m3");

    if (river.isNull() || storage.isNull())
      return false;

    std::vector<netCDF::NcDim> dims = river.getDims();

    return complete == 1 &&
      dims.size() == 3 &&
      dims[0].getSize() == daysInMonth(year, month);

  } catch (const netCDF::exceptions::NcException&) {
    return false;
  }
}

YearMonth firstIncompleteMonth(
    const std::filesystem::path& directory,
    YearMonth start,
    YearMonth finalMonth) {

  YearMonth current = start;

  while (current.year < finalMonth.year ||
         (current.year == finalMonth.year &&
          current.month <= finalMonth.month)) {

    if (!completedHydroOutputMonth(
          directory, current.year, current.month)) {
      return current;
    }

    incrementMonth(current);
  }

  // Everything is already complete.
  return current;
}

unsigned daysBetweenMonths(YearMonth start, YearMonth end) {
  unsigned total = 0;

  while (start.year != end.year || start.month != end.month) {
    total += daysInMonth(start.year, start.month);
    incrementMonth(start);
  }

  return total;
}

int main(int argc, const char* argv[])
{
  MPI_Init(NULL,NULL); {
    TIFF* tiff = TIFFOpen((datadir / "composite.tif").c_str(), "r");
    if (!tiff) return 1;

    double gt[6];
    if (!loadGeoTransform(tiff, gt)) {
        std::cerr << "No usable geotransform in GeoTIFF" << std::endl;
        TIFFClose(tiff);
        return -1;
    }

    uint32_t width, height;
    TIFFGetField(tiff, TIFFTAG_IMAGEWIDTH, &width);
    TIFFGetField(tiff, TIFFTAG_IMAGELENGTH, &height);

    auto geo_x = [&](int col, int row) {
        return gt[0] + col * gt[1] + row * gt[2];
    };
    auto geo_y = [&](int col, int row) {
        return gt[3] + col * gt[4] + row * gt[5];
    };

    double x0 = geo_x(0, 0);
    double y0 = geo_y(0, 0);
    double x1 = geo_x(width, 0);
    double y1 = geo_y(0, height);

    double lon_min = std::min(x0, x1);
    double lon_max = std::max(x0, x1);
    double lat_max = std::max(y0, y1);
    double lat_min = std::min(y0, y1);

    double dlon = gt[1];
    double dlat = gt[5]; // usually negative if origin is top-left

    cout << lon_min << " : " << dlon << " : " << lon_max << ", " << lat_min << " : " << dlat << " : " << lat_max << endl;

    // What is the range that fully includes the fine resolution?
    DividedRange latitudes = DividedRange::withEnds(lat_min, lat_max, .1, Inds::lat);
    DividedRange longitudes = DividedRange(lon_min, lon_max, .1, Inds::lon);

    GeographicMap<double>* mask_lsm = NetCDFGeographicMap::loadNetCDF((datadir / "era5_lsm.nc").c_str(), "lsm", true);
    GeographicMap<bool>& mask_fine = *mask_lsm >= 0.5;
    
    GeographicMap<float>& slope = *MatrixGeographicMap<float>::loadTIFF(DividedRange(lat_min, lat_max, -dlat, Inds::lat),
									DividedRange(lon_min, lon_max, dlon, Inds::lon),
									(datadir / "compositeslp.tif").c_str());
    slope /= 1e5; // don't produce transient!
    GeographicMap<double>* slope_fine = new GeographicMap<double>(slope);

    DInfinityMap* direction_fine = new DInfinityMap(*MatrixGeographicMap<float>::loadTIFF(DividedRange(lat_min, lat_max, -dlat, Inds::lat),
											  DividedRange(lon_min, lon_max, dlon, Inds::lon),
											  (datadir / "compositeang.tif").c_str()));
    HydroNet net(*mask_lsm);

    // Construct bounding box to process: as many ERA5 cells as we can get without going to the edge.
    double proc_lon_min = max(lon_min + 0.1, lon_min + 0.1 / 2);
    double proc_lon_max = min(lon_max - 0.1, lon_max - 0.1 / 2);
    double proc_lat_max = min(lat_max - 0.1, lat_max - 0.1 / 2);
    double proc_lat_min = max(lat_min + 0.1, lat_min + 0.1 / 2);
    cout << proc_lon_min << " : " << proc_lon_max << ", " << proc_lat_min << " : " << proc_lat_max << endl;
    
    // std::vector<HydroOutputNode*> outputNodes = loadKnownOutputNodes((datadir / "streamflows/grdd-meta.csv").c_str());
    std::vector<HydroOutputNode*> outputNodes;

    if (regenerate) {
      net.generate(*direction_fine, mask_fine, *slope_fine, 10000.0, outputNodes);

      std::ofstream binaryFile((datadir / "network.dat").c_str(), std::ios::binary);
      PointerTracker tracker;
      net.streamInsert(binaryFile, tracker);
      binaryFile.close();
    } else {
      PointerReference reference;
      std::ifstream binaryFile((datadir / "network.dat").c_str(), std::ios::binary);
      DebugIStream debugIn(binaryFile);
      try {
	net.streamExtract(debugIn, reference);
	binaryFile.close();
      } catch (const std::exception& e) {
	cerr << "Caught an exception: " << e.what() << endl;
	cout << "Last tokens:" << endl << debugIn.getLastTokens() << endl;
	exit(-1);
      }

      // ConstantForcing forcing;
      
      // NetCDFHydroForcing forcing((datadir / "global_monthly_flow_1950.nc4").c_str(),
      // 				 "rainfall_flow", "tempmelt_flow", net);

      YearMonth originalStart{originalFirstYear, originalFirstMonth};
      YearMonth finalDate{finalYear, finalMonth};

      YearMonth outputStart = originalStart;

      if (skipExistingOutput) {
	outputStart = firstIncompleteMonth(outputDirectory, originalStart, finalDate);
      }

      // Do nothing if all requested output already exists.
      if (outputStart.year > finalYear ||
	  (outputStart.year == finalYear &&
	   outputStart.month > finalMonth)) {
	std::cerr << "All requested Hydronet output already exists.\n";
	MPI_Finalize();
	return 0;
      }

      // Always start warm-up at January of the preceding year.
      YearMonth forcingStart{
	outputStart.year - 1,
	1
      };

      // Do not start before the simulation's available forcing period.
      if (forcingStart.year < originalFirstYear) {
	forcingStart = originalStart;
      }
      
      // Write every month from January of outputStart.year forward.
      // This intentionally replaces any pre-existing partial months in that year.
      outputStart.month = 1;

      // Skip all days between forcingStart and that January.
      unsigned warmupDays = daysBetweenMonths(forcingStart, outputStart);

      std::cerr << "Warm-up: "
		<< forcingStart.year << "-"
		<< std::setw(2) << std::setfill('0') << forcingStart.month
		<< " through "
		<< outputStart.year - 1 << "-12"
		<< "; replacing/writing output from "
		<< outputStart.year << "-01.\n";

      MonthlyTemperatureHydroForcing forcing("/project/cil/gcp/climate/ERA5-LAND-GLOBAL/raw/daily/global/tp_total",
					     "/project/cil/gcp/climate/ERA5-LAND-GLOBAL/raw/daily/global/tmin",
					     "/project/cil/gcp/climate/ERA5-LAND-GLOBAL/raw/daily/global/tmax",
					     "era5land_global_tp_total",
					     "era5land_global_tmin",
					     "era5land_global_tmax",
					     "tp_total",
					     "tmin",
					     "tmax",
					     forcingStart.year, forcingStart.month,
					     finalYear, finalMonth, net);

      MonthlyHydroNetCDFOutput output(net,
				      (datadir / "era5_lsm.nc").c_str(),
				      outputDirectory.string(),
				      outputStart.year, outputStart.month);

      SkipDaysHydroOutput output(realOutput, warmupDays);

      HydroRunner runner(net, forcing, forcing.days(), 4);
      runner.run(output);

      // writeRiverRunoffNetCDF(1, (datadir / "era5_lsm.nc").c_str(), "lsm",
      // 			     "/project/cil/gcp/climate/ERA5-LAND-GLOBAL/processed/daily/river_flow.nc4",
      // 			     result);

      // writeRiverRunoffNetCDF((datadir / "global_monthly_flow_1950.nc4").c_str(),
      // 			     "rainfall_flow",
      // 			     (datadir / "river_flow.nc4").c_str(),
      // 			     result);

    }

    delete mask_lsm;
    
  } MPI_Finalize();
}
