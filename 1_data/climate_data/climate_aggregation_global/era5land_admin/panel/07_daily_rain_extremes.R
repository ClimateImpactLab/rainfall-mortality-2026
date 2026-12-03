#!/usr/bin/env Rscript
# ==============================================================================
# 07_daily_rain_extremes.R
#
# Annual counts of locally extreme rain days, from the daily admin ERA5-Land
# files (prcp_pop_p1 = population-weighted mean daily rain of the admin unit,
# from 02_aggregate_prcp_temp.py). Admin-level daily means only; no grid cells.
#
# Measures, per climate admin region and calendar year (1950-2025):
#   A  days_gt_p{95,99,999}[_f10,_f20]
#        days with rain above the region's own 95th / 99th / 99.9th percentile
#        of daily rain (all days, 1981-2010); _f10 / _f20: the day must also be
#        above 10 / 20 mm (so dry places don't count drizzle)
#   B  days_gt_rl{2,5,10}
#        days above the region's 1-in-2 / 5 / 10-year daily rain: empirical
#        quantiles 0.5 / 0.8 / 0.9 of its 1981-2010 annual maxima
#   Check: prcp_total_mm (sum of daily rain; equals the panel's prcp_poly_1)
# Counts are NA in years with a missing day (as the annual climate files).
#
# Two modes:
#   --country=<code>  one climate folder (a row of shapefiles_current.csv),
#                     written to the by-country scratch folder
#   --combine         stack the countries, add the panel admin_code (old-panel
#                     countries: ERA5-Land crosswalk; new countries:
#                     country_files.csv, as panel_build/climate_inputs.R), check
#                     prcp_total_mm against the precip regression panel, and
#                     write the final files
#
# Inputs:  ERA5-LAND-GLOBAL/<country>[/current_boundaries]/daily/*_daily_<year>.csv
# Outputs: ERA5-LAND-GLOBAL/combined/daily_rain_extremes/
#            era5land_daily_rain_extremes_annual.csv      region x year
#            era5land_daily_rain_extremes_thresholds.csv  region (thresholds)
#            era5land_daily_rain_extremes_coverage.csv    country x year
#          by-country files: /scratch/midway3/$USER/vulnerability_index/daily_extremes/by_country/
#
# Run (repo root): sbatch 1_data/climate_data/climate_aggregation_global/era5land_admin/jobs/panel/10_daily_rain_extremes_by_country.sbatch
#                  then 11_combine_daily_rain_extremes.sbatch
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
setDTthreads(1)

# ------------------
# Paths and choices
# ------------------

REPO <- getwd()
ADMIN_DIR <- file.path(REPO, "1_data/climate_data/climate_aggregation_global/era5land_admin")
CLIMATE_ROOT <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL"
OUT_DIR <- file.path(CLIMATE_ROOT, "combined", "daily_rain_extremes")
BY_COUNTRY <- file.path("/scratch/midway3", Sys.getenv("USER"), "vulnerability_index/daily_extremes/by_country")
PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/precip_het_panel.rds")

BASE_YEARS <- 1981:2010
PCTS <- c(p95 = 0.95, p99 = 0.99, p999 = 0.999)
FLOORS <- c(0, 10, 20)                       # mm; 0 = no floor
RETURN <- c(rl2 = 0.5, rl5 = 0.8, rl10 = 0.9) # quantiles of annual maxima

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name) sub(paste0("^--", name, "="), "", grep(paste0("^--", name, "="), args, value = TRUE))

maps <- fread(file.path(ADMIN_DIR, "shapefiles_current.csv"))[country != "RWA"]

# ------------------
# One country
# ------------------

build_country <- function(code) {
  folder <- maps[country == code, climate_folder]
  stopifnot(length(folder) == 1)
  files <- sort(list.files(file.path(folder, "daily"), "_daily_[0-9]{4}\\.csv$", full.names = TRUE))
  years <- as.integer(sub(".*_([0-9]{4})\\.csv$", "\\1", files))
  message(code, ": ", length(files), " daily files, ", min(years), "-", max(years))

  # Read: three columns per file; region_id as a factor per file to keep memory low
  t0 <- Sys.time()
  d <- rbindlist(lapply(files, \(f) {
    x <- fread(f, select = c("date", "region_id", "prcp_pop_p1"), colClasses = list(character = "region_id"))
    x[, `:=`(region_id = factor(region_id), year = as.integer(substr(date, 1, 4)))][, date := NULL]
  }))
  setnames(d, "prcp_pop_p1", "p")
  message(code, ": read ", nrow(d), " admin-days, ", nlevels(d$region_id), " regions in ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

  # Days observed per region-year; only complete years enter the base, and counts in
  # incomplete years are set to NA below
  leap <- \(y) y %% 4 == 0 & (y %% 100 != 0 | y %% 400 == 0)
  ndays <- d[, .(days_observed = sum(!is.na(p)), prcp_total_mm = sum(p)), by = .(region_id, year)]
  ndays[, complete := days_observed == fifelse(leap(year), 366L, 365L)]

  # Thresholds from the base period: percentiles of all days, quantiles of annual maxima
  base <- d[year %in% BASE_YEARS][ndays[complete == TRUE], on = .(region_id, year), nomatch = NULL]
  thr <- base[, c(list(base_days = .N, base_years = uniqueN(year)),
                  setNames(as.list(quantile(p, PCTS, names = FALSE)), paste0(names(PCTS), "_mm"))),
              by = region_id]
  amax <- base[, .(m = max(p)), by = .(region_id, year)]
  rl <- amax[, setNames(as.list(quantile(m, RETURN, names = FALSE)), paste0(names(RETURN), "_mm")), by = region_id]
  thr <- merge(thr, rl, by = "region_id")
  rm(base, amax)

  # Annual counts: thresholds looked up by the region's factor code (no copy of the daily data)
  # (regions with no complete base year, e.g. no ERA5-Land cells, get NA thresholds and counts)
  TH <- as.matrix(thr[match(levels(d$region_id), as.character(region_id)),
                      c(paste0(names(PCTS), "_mm"), paste0(names(RETURN), "_mm")), with = FALSE])
  # One count per (threshold, floor): name -> c(threshold column, floor in mm)
  cuts <- list()
  for (k in names(PCTS)) for (fl in FLOORS) {
    cuts[[paste0("days_gt_", k, if (fl > 0) paste0("_f", fl) else "")]] <- list(paste0(k, "_mm"), fl)
  }
  for (k in names(RETURN)) cuts[[paste0("days_gt_", k)]] <- list(paste0(k, "_mm"), 0)
  ann <- d[, {
    th <- TH[as.integer(.BY$region_id), ]
    lapply(cuts, \(cc) sum(p > max(th[[cc[[1]]]], cc[[2]])))
  }, by = .(region_id, year)]
  rm(d)

  # All region-years, with NA counts where a year is incomplete
  ann <- merge(ndays[, .(region_id, year, days_observed, prcp_total_mm = fifelse(complete, prcp_total_mm, NA_real_))],
               ann, by = c("region_id", "year"), all.x = TRUE)
  ann[, climate_country := code]
  thr[, climate_country := code]
  cov <- ndays[, .(regions = uniqueN(region_id), complete_regions = sum(complete)), by = year][, climate_country := code]

  dir.create(BY_COUNTRY, recursive = TRUE, showWarnings = FALSE)
  fwrite(ann, file.path(BY_COUNTRY, paste0(code, "_annual.csv")))
  fwrite(thr, file.path(BY_COUNTRY, paste0(code, "_thresholds.csv")))
  fwrite(cov, file.path(BY_COUNTRY, paste0(code, "_coverage.csv")))
  message(code, ": done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; ",
          "median thresholds (mm): p99 ", round(median(thr$p99_mm), 1), ", p99.9 ", round(median(thr$p999_mm), 1),
          ", 1-in-10 ", round(median(thr$rl10_mm), 1))
}

# ------------------
# Combine and check
# ------------------

combine <- function() {
  rd <- \(what) rbindlist(lapply(maps$country, \(k) fread(file.path(BY_COUNTRY, paste0(k, "_", what, ".csv")),
                                                          colClasses = list(character = "region_id"))), use.names = TRUE)
  ann <- rd("annual"); thr <- rd("thresholds"); cov <- rd("coverage")

  # Panel admin_code, as panel_build/climate_inputs.R (panel_climate_ids)
  cf <- fread(file.path(REPO, "1_data/panel_build/country_files.csv"), colClasses = "character")[iso != "RWA"]
  cw <- fread(file.path(CLIMATE_ROOT, "combined/era5land_to_global_panel_crosswalk.csv"), colClasses = "character")
  cw <- unique(cw[match_status == "matched" & !panel_iso %in% c(cf$iso, "RWA"),
                  .(climate_country, region_id,
                    admin_code = paste(panel_iso, paste(fcoalesce(panel_adm1_id, ""), fcoalesce(panel_adm2_id, ""), sep = "_"), sep = "_"))])
  new <- unique(thr[climate_country %in% cf$climate_country, .(climate_country, region_id)])
  new <- merge(new, cf[, .(climate_country, iso)], by = "climate_country")
  new[, admin_code := paste(iso, substring(region_id, nchar(climate_country) + 2L), sep = "_")][, iso := NULL]
  key <- rbind(cw, new)
  stopifnot(!anyDuplicated(key[, .(climate_country, region_id)]))
  ann <- merge(ann, key, by = c("climate_country", "region_id"), all.x = TRUE)
  thr <- merge(thr, key, by = c("climate_country", "region_id"), all.x = TRUE)
  setcolorder(ann, c("climate_country", "region_id", "admin_code", "year"))
  setcolorder(thr, c("climate_country", "region_id", "admin_code"))

  # Check against the precip regression panel: the annual total must equal prcp_poly_1
  pan <- unique(as.data.table(readRDS(PANEL_FILE))[, .(admin_code, year, prcp_poly_1)])
  chk <- ann[!is.na(admin_code), .(prcp_total_mm = mean(prcp_total_mm)), by = .(admin_code, year)]
  chk <- merge(pan, chk, by = c("admin_code", "year"), all.x = TRUE)
  chk[, iso := sub("_.*", "", admin_code)]
  rep <- chk[, .(unit_years = .N, matched = sum(!is.na(prcp_total_mm)),
                 max_abs_diff = max(abs(prcp_total_mm - prcp_poly_1), na.rm = TRUE)), by = iso]
  print(rep[order(-max_abs_diff)], nrows = 100)
  message("panel unit-years matched: ", sum(rep$matched), " of ", sum(rep$unit_years),
          "; largest |total - prcp_poly_1|: ", signif(max(rep$max_abs_diff), 3), " mm")

  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  fwrite(ann, file.path(OUT_DIR, "era5land_daily_rain_extremes_annual.csv"))
  fwrite(thr, file.path(OUT_DIR, "era5land_daily_rain_extremes_thresholds.csv"))
  fwrite(cov, file.path(OUT_DIR, "era5land_daily_rain_extremes_coverage.csv"))
  fwrite(rep, file.path(BY_COUNTRY, "check_vs_panel.csv"))
  message("wrote ", OUT_DIR)
}

if (any(args == "--list")) {
  cat(maps$country, sep = "\n")
} else if (any(args == "--combine")) {
  combine()
} else {
  code <- arg("country")
  if (!length(code)) code <- maps$country[as.integer(arg("task")) + 1]
  build_country(code)
}
