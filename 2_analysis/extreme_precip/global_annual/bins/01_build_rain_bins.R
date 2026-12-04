# ============================================================================
# bins/01_build_rain_bins.R
#
# Days per year in bins of daily precip, per admin unit-year and product
# (ERA5-Land and CHIRPS), used by the bin regs (02) instead of the cubic:
#  - absolute bins: 0-20 mm (reference), 20-30, 30-40, 40-50, 50-70, 70-100,
#    100-150, 150-200 and 200+ mm
#  - relative days: at or above 50%, 100% and 150% of the place's average
#    yearly max daily precip, in the product's own data
#  - how many unit-days fall in each bin, to see which can be estimated
#
# Daily precip is population-weighted. ERA5-Land 1950-2025, CHIRPS 1981-2025.
#
# Options (--task, --combine): see "Options" below.
#
# Output: one file per country in rain_bins/, the counts in tables/, and all
# countries together in rain_bins_by_unit_year.csv (het_panel_dir)
#
# Run from the global_annual folder:
#   sbatch --array=1-20 bins/run_rain_bins.sbatch
#   Rscript bins/01_build_rain_bins.R --combine=yes   (on a compute node)
# ============================================================================

# ---------------
# Packages
# ---------------

library(dplyr)
library(data.table)

# ---------------
# Options
# ---------------

# Options:
#  - task: which country to build (one per Slurm task, numbered from 1)
#  - combine=yes: stack all countries and match them to the panel's admin
#    units, once every task is done
args <- commandArgs(trailingOnly = TRUE)


# ------------------
# Bins and years
# ------------------

# Bin edges in mm: a day falls in [lower, upper)
BIN_EDGES <- c(0, 20, 30, 40, 50, 70, 100, 150, 200, Inf)
BIN_NAMES <- c("bin_000_020", "bin_020_030", "bin_030_040", "bin_040_050",
               "bin_050_070", "bin_070_100", "bin_100_150", "bin_150_200", "bin_200_up")

# Plus 150+ (150-200 and 200+ together), used by the bins by tercile, where 150+ mm days are too few to split
BIN_ALL <- c(BIN_NAMES, "bin_150_up")

# Relative thresholds, as a share of the average yearly max daily precip
# Counts are cumulative (days at or above), 02 makes them exclusive bands
REL_SHARES <- c(rel_050 = 0.5, rel_100 = 1.0, rel_150 = 1.5)

# Years of each product, and the years of the average yearly max daily precip
YEARS <- list(era5land = 1950:2025, chirps = 1981:2025)
NORMAL_YEARS <- 1981:2010

# From the panel build: each country's folder of daily files in each product,
# and the match from climate regions to admin units (panel_climate_ids)
helpers <- function() {
  build_dir <- "../../../1_data/panel_build"
  source(file.path(build_dir, "paths.R"), local = TRUE)
  source(file.path(build_dir, "climate_inputs.R"), local = TRUE)
  environment()
}

# ---------------
# One country
# ---------------

# Day counts per climate region-year for one country, both products
build_country <- function(h, task) {
  # rain_bins_dir, where each country's counts go
  source("paths.R", local = TRUE)

  # The task-th country with both products
  codes <- intersect(h$climate_maps$country, h$chirps_maps$country)
  code <- codes[task]
  message("country ", code)
  out_dir <- rain_bins_dir
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # One product's daily precip for one year (NULL if the file is missing)
  read_day <- function(maps, y) {
    path <- list.files(file.path(maps$climate_folder[maps$country == code], "daily"),
                       pattern = paste0("_daily_", y, "\\.csv$"), full.names = TRUE)
    if (length(path) != 1) return(NULL)
    fread(path, select = c("region_id", "prcp_pop_p1"), colClasses = list(character = "region_id"))
  }

  # Day counts of one product, every year
  one_product <- function(product) {
    maps <- if (product == "era5land") h$climate_maps else h$chirps_maps

    # Average yearly max daily precip: mean over 1981-2010 of each region's
    # yearly max daily precip, in this product's own data
    maxima <- rbindlist(lapply(NORMAL_YEARS, function(y) {
      d <- read_day(maps, y)
      if (is.null(d)) return(NULL)
      d[, .(max_mm = max(prcp_pop_p1)), by = region_id][, year := y]
    }))
    normal <- maxima[, .(typical_max = mean(max_mm)), by = region_id]

    # Each year: days per bin, and days at or above each share of the
    # average yearly max daily precip
    rbindlist(lapply(YEARS[[product]], function(y) {
      d <- read_day(maps, y)
      if (is.null(d)) return(NULL)
      d <- merge(d, normal, by = "region_id", all.x = TRUE)
      d[, bin := cut(prcp_pop_p1, BIN_EDGES, labels = BIN_NAMES, right = FALSE)]
      bins <- dcast(d[!is.na(bin), .N, by = .(region_id, bin)], region_id ~ bin, value.var = "N", fill = 0, drop = FALSE)
      rel <- d[, c(lapply(REL_SHARES, function(s) sum(prcp_pop_p1 >= s * typical_max)),
                   list(typical_max = typical_max[1], n_days = .N, any_missing = anyNA(prcp_pop_p1))), by = region_id]
      merge(bins, rel, by = "region_id")[, `:=`(year = y, product = product)]
    }), fill = TRUE)
  }

  # Both products, one file per country
  out <- rbind(one_product("era5land"), one_product("chirps"), fill = TRUE)

  # 150+ mm days, and a region-year with a missing day gets no counts (as
  # the heavy-day counts)
  out[, bin_150_up := bin_150_200 + bin_200_up]
  cols <- c(BIN_ALL, names(REL_SHARES))
  out[any_missing == TRUE, (cols) := NA]
  out[, any_missing := NULL]
  out[, climate_country := code]
  fwrite(out, file.path(out_dir, paste0("bins_", code, ".csv")))
  message("wrote ", nrow(out), " region-years for ", code)
}


# -----------------
# All countries
# -----------------

# All countries matched to the panel's admin units, and the unit-days per  bin and tercile
combine <- function(h) {
  # Options, panel, groups and regression functions shared by this folder
  source("reg_functions.R")
  cols <- c(BIN_ALL, names(REL_SHARES), "typical_max", "n_days")

  # Region-years matched to admin units, product by product. An admin unit
  # made of several climate regions gets their average, as in the panel build
  yearly <- rbindlist(lapply(list.files(rain_bins_dir, pattern = "^bins_.*\\.csv$", full.names = TRUE),
                             fread, colClasses = list(character = "region_id")), fill = TRUE)
  units <- bind_rows(lapply(c("era5land", "chirps"), function(p)
    h$panel_climate_ids(as_tibble(yearly[product == p]), cols) %>% mutate(product = p))) %>%
    mutate(admin_code = paste(iso, admin_id, sep = "_"), year = as.integer(year))
  out_file <- file.path(het_panel_dir, "rain_bins_by_unit_year.csv")
  fwrite(units, out_file)
  message("wrote ", out_file, ": ", nrow(units), " admin unit-years x product")

  # Terciles of the average yearly max daily precip, from ERA5-Land, cut across
  # countries over the full panel's admin units, the same for every version
  panel <- load_panel()
  terciles <- bin_groups(panel, "wettest_day_mm") %>% rename(tercile = group)

  # Admin unit-years of each version: ERA5-Land on the full panel, and the
  # CHIRPS sample (CHIRPS precip at t and t+1) for ERA5-Land and CHIRPS
  full <- distinct(panel, admin_code, year) %>% mutate(year = as.integer(year))
  chirps_sample <- panel %>% filter(!is.na(prcp_poly_1_CHIRPS), !is.na(prcp_poly_1_CHIRPS_lead1)) %>%
    distinct(admin_code, year) %>% mutate(year = as.integer(year))
  versions <- list(era5land = list("era5land", full), era5land_chirpsample = list("era5land", chirps_sample),
                   chirps = list("chirps", chirps_sample))

  # Unit-days per bin x tercile, and the relative days, in each version,
  # to see which bins have enough days to estimate
  counts <- bind_rows(lapply(names(versions), function(v) {
    units %>%
      filter(product == versions[[v]][[1]]) %>%
      inner_join(versions[[v]][[2]], by = c("admin_code", "year")) %>%
      inner_join(terciles, by = "admin_code") %>%
      group_by(tercile) %>%
      summarize(across(all_of(c(BIN_ALL, names(REL_SHARES))), ~ sum(.x, na.rm = TRUE)),
                admin_units = n_distinct(admin_code), unit_years = n(), .groups = "drop") %>%
      mutate(version = v, .before = 1)
  }))
  fwrite(counts, file.path(tables_dir, "rain_bins_counts.csv"))
  print(as.data.frame(counts), row.names = FALSE)
}


# ---------------
# Run
# ---------------

# One country with --task=k, all countries with --combine=yes
task <- sub("--task=", "", args[grepl("^--task=", args)])
if (length(task) == 1) build_country(helpers(), as.integer(task))
if (any(args == "--combine=yes")) combine(helpers())
