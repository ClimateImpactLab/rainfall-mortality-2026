# ============================================================================
# checks/01_agreement_windows.R
#
# Do ERA5-Land and CHIRPS record the same heavy rainfall events, but on slightly
# different days?
#
# Of ERA5-Land's 100+ mm days, CHIRPS records almost none on the same day or a
# day either side. Either the 2 products record different events, or CHIRPS puts
# the rainfall on the wrong day: it starts from 5-day totals (pentads) and
# spreads them over the days, so its daily timing is weak by construction.
#
# For each of ERA5-Land's 100+, 200+ and 300+ mm days in an admin unit, is it
# also that heavy in CHIRPS:
#  1. within 1 day
#  2. within 2 days
#  3. over the same pentad, whatever day CHIRPS puts it on
# If agreement jumps with the wider windows, the gap is timing.
#
# Options (--task, one country per run): see "Options and paths" below.
#
# Output: output/data/extreme_precip/global-annual/checks/agreement/, one csv
# per country with ERA5-Land's heavy days and CHIRPS's matches by rule
#
# Run from global_annual: sbatch --array=1-20 checks/run_checks.sbatch agreement
# ============================================================================


# -----------------------------
# Packages
# -----------------------------

library(dplyr)
library(readr)
library(data.table)

# -----------------------------
# Options and paths
# -----------------------------

# Panel build files: climate_maps and chirps_maps, each country's folder of
# daily files in each product
build_dir <- "../../../1_data/panel_build"
source(file.path(build_dir, "paths.R"))
source(file.path(build_dir, "climate_inputs.R"))

# results_dir, read after the panel build files since both define het_dir
source("paths.R")

# --task = a number: the country, in the order of the countries with both
# products in the panel build's lists
args <- commandArgs(trailingOnly = TRUE)
task <- as.integer(sub("--task=", "", args[grepl("^--task=", args)]))
codes <- intersect(climate_maps$country, chirps_maps$country)
stopifnot(length(task) == 1, task >= 1, task <= length(codes))
code <- codes[task]
message("country ", code)

# Where the counts are saved, one csv per country
out_dir <- file.path(results_dir, "checks", "agreement")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ----------------------------------
# Daily rainfall, both products
# ----------------------------------

# One product's daily population-weighted rainfall for one year, in mm
read_day <- function(maps, y) {
  path <- list.files(file.path(maps$climate_folder[maps$country == code], "daily"), pattern = paste0("_daily_", y, "\\.csv$"),
                     full.names = TRUE)
  if (length(path) != 1) stop(code, ": no daily file for ", y, call. = FALSE)
  fread(path, select = c("date", "region_id", "prcp_pop_p1"), colClasses = list(character = "region_id"))
}

# ---------------------------------------------------
# Matches under each rule, one year at a time
# ---------------------------------------------------

# Counts for one year: ERA5-Land's heavy days, and how many CHIRPS matches under each rule,
# at 100, 200 and 300 mm

year_counts <- function(y) {
  
  # Both products on the same admin unit-days, in date order
  d <- merge(read_day(climate_maps, y)[, .(date, region_id, e = prcp_pop_p1)],
             read_day(chirps_maps, y)[, .(date, region_id, c = prcp_pop_p1)], by = c("region_id", "date"))
  d[, date := as.Date(date)]
  setorder(d, region_id, date)

  # CHIRPS's biggest day within 1 day and within 2 days of each date
  d[, c_1 := pmax(c, shift(c, 1), shift(c, -1), na.rm = TRUE), by = region_id]
  d[, c_2 := pmax(c_1, shift(c, 2), shift(c, -2), na.rm = TRUE), by = region_id]

  # CHIRPS's total over the calendar pentad of each date, for ex May 6-10
  d[, pentad := paste(format(date, "%m"), pmin(6L, (as.integer(format(date, "%d")) - 1L) %/% 5L + 1L))]
  d[, c_pentad := sum(c), by = .(region_id, pentad)]

  # ERA5-Land's days above each amount, and how many CHIRPS matches
  rbindlist(lapply(c(100, 200, 300), function(x) d[!is.na(e) & e >= x, .(
    threshold = x, era5_days = .N,
    within_1_day = sum(c_1 >= x, na.rm = TRUE),
    within_2_days = sum(c_2 >= x, na.rm = TRUE),
    same_pentad = sum(c_pentad >= x, na.rm = TRUE))]))
}

# All years 1981-2025 added up, then saved
counts <- rbindlist(lapply(1981:2025, year_counts))[, lapply(.SD, sum), by = threshold]
counts[, country := code]
out_file <- file.path(out_dir, paste0("agreement_", code, ".csv"))
fwrite(counts, out_file)
message("wrote ", out_file)
print(counts)
