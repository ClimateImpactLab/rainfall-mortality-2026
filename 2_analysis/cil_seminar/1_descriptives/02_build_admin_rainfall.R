# ============================================================================
# 02_build_admin_rainfall.R
#
# How much it rains across the sample, ERA5-Land vs CHIRPS, on the same admin
# units and the same years.
#
# Per admin unit, from daily rainfall (population-weighted, as in the panel):
#  - total: mean over the years of the year's total (mm)
#  - wettest: mean over the years of the year's wettest day (mm)
#  - days_50, days_100, days_200: mean number of days a year with 50, 100,
#    200+ mm
# Years: 1981-2010, the same baseline as baseline rainfall and SPI in the
# panel (CHIRPS starts in 1981).
# Admin units: those with values in both products in every year, so the two
# distributions compare like with like.
# CHIRPS only covers 50S-50N, so units partly outside (for ex much of
# northern Europe, Alaska) and Canada are left out of both.
#
# One country per run, run_02_build_admin_rainfall.sbatch runs them all.
# Output: output/data/descriptives/precip/, used by
# 03_plot_precip_descriptives.R:
#  - the averages per admin unit, one file per country
#  - each year's total and wettest day per admin unit, one file per country
#
# Run from this folder, for one country:
#   Rscript 02_build_admin_rainfall.R PHL
# ============================================================================


# --------------
# Packages
# --------------

library(data.table)


# -----------------------
# Paths and years
# -----------------------

# Daily climate files per country, and where the per-unit rainfall files go
CLIMATE <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data"
DATA_OUT <- "../../../output/data/descriptives/precip"

# 30-year baseline, as for baseline rainfall and SPI
YEARS <- 1981:2010

# Heavy-day thresholds (mm in a day)
HEAVY <- c(50, 100, 200)


# -----------------------------
# Rainfall per admin unit
# -----------------------------

# Daily folder of a product for a country
daily_dir <- function(product, iso) {
  root <- file.path(CLIMATE, if (product == "era5") "ERA5-LAND-GLOBAL" else "CHIRPS", iso)
  cur <- file.path(root, "current_boundaries", "daily")
  if (dir.exists(cur)) cur else file.path(root, "daily")
}

# Per unit: mean annual total, mean wettest day, mean heavy days a year, and the number of years with values
# A year's total needs at least 300 days
unit_rainfall <- function(product, iso) {
  yearly <- rbindlist(lapply(YEARS, function(y) {
    f <- list.files(daily_dir(product, iso), pattern = sprintf("_daily_%d\\.csv$", y), full.names = TRUE)
    if (length(f) == 0) return(NULL)
    # One row per admin unit and day, population-weighted rainfall
    d <- fread(f[1], select = c("region_id", "prcp_pop_p1"))
    # The year's total, wettest day and number of heavy days per admin unit
    # Units outside CHIRPS have no values, so no wettest day
    d[, .(total = if (sum(!is.na(prcp_pop_p1)) >= 300) sum(prcp_pop_p1, na.rm = TRUE) else NA_real_,
          wettest = if (all(is.na(prcp_pop_p1))) NA_real_ else max(prcp_pop_p1, na.rm = TRUE),
          days_50 = sum(prcp_pop_p1 >= 50, na.rm = TRUE),
          days_100 = sum(prcp_pop_p1 >= 100, na.rm = TRUE),
          days_200 = sum(prcp_pop_p1 >= 200, na.rm = TRUE), year = y), by = region_id]
  }))
  # Keep complete years, then average them per admin unit
  yearly <- yearly[!is.na(total) & !is.na(wettest)]
  out <- yearly[, .(total = mean(total), wettest = mean(wettest), years = uniqueN(year),
                    days_50 = mean(days_50), days_100 = mean(days_100), days_200 = mean(days_200)), by = region_id]
  # era5_ or chirps_ in front of each variable, so the two products can sit side by side
  setnames(out, setdiff(names(out), "region_id"), paste0(product, "_", setdiff(names(out), "region_id")))
  # The yearly values too, for the figures that pool all admin unit-years
  yearly <- yearly[, .(region_id, year, total, wettest)]
  setnames(yearly, c("total", "wettest"), paste0(product, "_", c("total", "wettest")))
  attr(out, "yearly") <- yearly
  out
}


# ----------------------------------
# Both products for one country
# ----------------------------------

# Both products for one country, on the units with values in both every year
run_country <- function(iso) {
  e <- unit_rainfall("era5", iso)
  c <- unit_rainfall("chirps", iso)
  m <- merge(e, c, by = "region_id")[era5_years == length(YEARS) & chirps_years == length(YEARS)]
  m[, country := iso]
  setcolorder(m, c("region_id", "country"))
  dir.create(DATA_OUT, recursive = TRUE, showWarnings = FALSE)
  fwrite(m, file.path(DATA_OUT, sprintf("precip_unit_average_%s.csv", iso)))
  # Each year's total and wettest day, both products, on the same admin units
  y <- merge(attr(e, "yearly"), attr(c, "yearly"), by = c("region_id", "year"))[region_id %in% m$region_id]
  y[, country := iso]
  fwrite(y, file.path(DATA_OUT, sprintf("precip_unit_year_%s.csv", iso)))
  message(sprintf("%s: %d ERA5-Land units, %d CHIRPS units, %d in both for all %d years",
                  iso, nrow(e), nrow(c), nrow(m), length(YEARS)))
}

# The country comes from the job array, for ex PHL
run_country(commandArgs(trailingOnly = TRUE)[1])


