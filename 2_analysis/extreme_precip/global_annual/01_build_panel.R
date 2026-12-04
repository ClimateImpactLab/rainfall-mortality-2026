# ============================================================================
# 01_build_panel.R
#
# Global annual panel for the extreme precip heterogeneity regs, from the
# mortality panel built in 1_data/panel_build. Keeps only what the regs use,
# with short names, so the reg scripts only have to run regs. 3 parts:

#  1. how used each admin unit is to heavy precip days: the mean annual max
#     day, 1981-2010, from daily ERA5-Land
#  2. heavy days in ERA5-Land and CHIRPS per admin unit and year, 1981-2025
#  3. the het panel: the mortality panel with parts 1 and 2, precip at t-2 and
#     t+2 to t+4, urban share (fixed and yearly), income (fixed, other
#     periods' averages, yearly and 5-year rolling), the other het vars
#     (terrain, built environment, travel time to care), and the ADM1 used in
#     the ADM1 x year x age FE
#
# Parts 1 and 2 read every daily file (hours), so they only run when their file
# is missing or when asked. Part 2 runs one country per Slurm task.
#
# Options (--wettest_day, --daily, --daily_country): see "Options" below.
# Reads the mortality panel and the daily precip files, writes the reg-ready
# panel (paths in paths.R).
#
# Run from this folder, through run_build.sbatch:
#   sbatch --array=1-20 --mem=8G run_build.sbatch
#   sbatch --dependency=afterok:<job id above> run_build.sbatch --daily=yes
# ============================================================================

# -----------------------
# Packages and paths
# -----------------------

library(dplyr)
library(readr)

# panel_file (from 1_data/panel_build), het_panel_dir, het_panel_file,
# kummu_year_income_file
source("paths.R")

# Where parts 1 and 2 save their admin unit values
wettest_day_file <- file.path(het_panel_dir, "wettest_day_1981_2010.csv")
daily_file <- file.path(het_panel_dir, "daily_measures_1981_2025.csv")


# ---------------
# Options
# ---------------

# Each option is passed as --name=value by the sbatch
# Run in R, nothing is passed, so parts 1 and 2 only run if their file is
# missing
args <- commandArgs(trailingOnly = TRUE)

# The options:
#  - wettest_day = yes
#      rebuilds part 1 even if its file is there
#  - daily = yes
#      puts the countries of part 2 together again, even if its file is there
#  - daily_country = k
#      part 2 for the k-th country only (one Slurm task), then stops
rebuild_wettest_day <- "--wettest_day=yes" %in% args
rebuild_daily <- "--daily=yes" %in% args
daily_task <- sub("--daily_country=", "", args[grepl("^--daily_country=", args)])


# ---------------------------------------------
# Part 1: average yearly max daily precip
# ---------------------------------------------

# Adaptation: where heavy days are common, drains, roofs and habits are built
# for them, so the same 100 mm day should do less harm.
# Per admin unit, from population-weighted daily precip, 1981-2010:
#  - wettest_day_mm: the average yearly max daily precip (mean of the 30
#    yearly maxima), the main one
#  - days_over_50mm: days per year over 50 mm, as a check
#  - annual_mm: mean yearly total

build_wettest_day <- function() {
  
  # ---------------
  # Paths
  # ---------------

  # Panel build helpers: climate_maps (each country's climate folder), 
  # panel_climate_ids() (climate region -> panel admin unit), so the admin units match the panel
  build_dir <- "../../../1_data/panel_build"
  source(file.path(build_dir, "paths.R"), local = TRUE)
  source(file.path(build_dir, "climate_inputs.R"), local = TRUE)

  years <- 1981:2010

  # -------------------------------------
  # Yearly max, heavy days and total
  # -------------------------------------

  # One country: for each climate region and year, the wettest day, the days
  # over 50 mm and the yearly total (pop-weighted daily precip, prcp_pop_p1)
  country_years <- function(code) {
    folder <- file.path(climate_maps$climate_folder[climate_maps$country == code], "daily")
    bind_rows(lapply(years, function(y) {
      path <- list.files(folder, pattern = paste0("_daily_", y, "\\.csv$"), full.names = TRUE)
      if (length(path) != 1) stop(code, ": no daily file for ", y, call. = FALSE)
      data.table::fread(path, select = c("region_id", "prcp_pop_p1"), colClasses = list(character = "region_id")) %>%
        as_tibble() %>%
        group_by(region_id) %>%
        summarize(max_mm = max(prcp_pop_p1), days50 = sum(prcp_pop_p1 > 50), total_mm = sum(prcp_pop_p1),
                  .groups = "drop") %>%
        mutate(year = y)
    })) %>%
      mutate(climate_country = code)
  }

  # Every country with ERA5-Land daily files
  yearly <- bind_rows(lapply(climate_maps$country, function(code) {
    message("Reading: ", code)
    country_years(code)
  }))


  # ---------------------------
  # Average over 1981-2010
  # ---------------------------

  # Climate regions matched to the panel's admin units.
  # one panel unit has 2 climate regions (the old Aleutian Islands area in  Alaska,
  # split in 2 in the climate polygons): its value is the mean of the 2
  wettest_day <- yearly %>%
    panel_climate_ids(c("max_mm", "days50", "total_mm")) %>%
    group_by(iso, admin_id) %>%
    summarize(n_years = sum(is.finite(max_mm)),
              wettest_day_mm = mean(max_mm, na.rm = TRUE),
              days_over_50mm = mean(days50, na.rm = TRUE),
              annual_mm = mean(total_mm, na.rm = TRUE),
              .groups = "drop")

  write_csv(wettest_day, wettest_day_file, na = "")
  message("wrote: ", wettest_day_file, " (", nrow(wettest_day), " admin units, ", sum(is.na(wettest_day$wettest_day_mm)), " missing)")
  print(summary(select(wettest_day, wettest_day_mm, days_over_50mm, annual_mm)))
}

# Only when its file is missing or with --wettest_day=yes.
# The panel build's paths.R can reuse names like panel_file, so this folder's paths are read again after it
if (rebuild_wettest_day || !file.exists(wettest_day_file)) {
  build_wettest_day()
  source("paths.R")
}


# ========================================
# Part 2: heavy days in both products
# ========================================

# Per admin unit and year, 1981-2025 (CHIRPS starts in 1981):
#  - days with 100+, 200+ and 300+ mm of pop-weighted precip in each product
#  - date agreement: of ERA5-Land's 100+ (200+, 300+) mm days, how many are
#    also that heavy in CHIRPS on the same day or a day either side

# Panel build helpers: 
# climate_maps and chirps_maps (each country's folder for each product)
# panel_climate_ids() (climate region -> admin unit)
daily_helpers <- function() {
  build_dir <- "../../../1_data/panel_build"
  source(file.path(build_dir, "paths.R"), local = TRUE)
  source(file.path(build_dir, "climate_inputs.R"), local = TRUE)
  environment()
}

# One country: both products' daily precip 1981-2025,and per climate region and year the counts and the date agreement
# Written to daily_by_country/daily_<country>.csv, so countries can run in parallel (--daily_country=k, one Slurm task each)

build_daily_country <- function(h, code) {
  
  # One year of one product's daily file
  read_day <- function(maps, y) {
    path <- list.files(file.path(maps$climate_folder[maps$country == code], "daily"),
                       pattern = paste0("_daily_", y, "\\.csv$"),
                       full.names = TRUE)
    if (length(path) != 1) stop(code, ": no daily file for ", y, call. = FALSE)
    data.table::fread(path, select = c("date", "region_id", "prcp_pop_p1"),
                      colClasses = list(character = "region_id"))
  }
  
  # Both products on the same region-days (e = ERA5-Land, c = CHIRPS)
  country_year <- function(y) {
    d <- merge(read_day(h$climate_maps, y)[, .(date, region_id, e = prcp_pop_p1)],
               read_day(h$chirps_maps, y)[, .(date, region_id, c = prcp_pop_p1)], by = c("region_id", "date"))
    data.table::setorder(d, region_id, date)
    
    # CHIRPS's biggest day among the day before, the day itself and the day after
    d[, c3 := pmax(c, data.table::shift(c, 1), data.table::shift(c, -1), na.rm = TRUE), by = region_id]
    
    d[, .(era5_days100 = sum(e >= 100), era5_days200 = sum(e >= 200), era5_days300 = sum(e >= 300),
          chirps_days100 = sum(c >= 100), chirps_days200 = sum(c >= 200), chirps_days300 = sum(c >= 300),
          agree_days100 = sum(e >= 100 & c3 >= 100), agree_days200 = sum(e >= 200 & c3 >= 200),
          agree_days300 = sum(e >= 300 & c3 >= 300),
          n_days = .N), by = region_id][, `:=`(year = y, climate_country = code)]
  }
  message("Reading: ", code)
  out <- data.table::rbindlist(lapply(1981:2025, country_year))
  dir.create(daily_country_dir, showWarnings = FALSE)
  data.table::fwrite(out, file.path(daily_country_dir, paste0("daily_", code, ".csv")))
}

# stacks the countries' files and matches them to the panel's admin units.
# a country whose file is missing for some reason (its Slurm task failed or 
# wasn't run) is built here first
build_daily_measures <- function(h) {
  codes <- intersect(h$climate_maps$country, h$chirps_maps$country)
  for (code in codes) if (!file.exists(file.path(daily_country_dir, paste0("daily_", code, ".csv")))) build_daily_country(h, code)
  yearly <- dplyr::bind_rows(lapply(codes, function(code)
    data.table::fread(file.path(daily_country_dir, paste0("daily_", code, ".csv")), colClasses = list(character = "region_id"))))
  measures <- setdiff(names(yearly), c("region_id", "year", "climate_country"))
  daily <- h$panel_climate_ids(yearly, measures)
  write_csv(daily, daily_file, na = "")
  message("wrote: ", daily_file, " (", nrow(daily), " admin unit-years)")
}

# Where each country's file is saved
daily_country_dir <- file.path(het_panel_dir, "daily_by_country")

# One country only (a Slurm task), then stop
if (length(daily_task) == 1) 
  {
  h <- daily_helpers()
  codes <- intersect(h$climate_maps$country, h$chirps_maps$country)
  build_daily_country(h, codes[as.integer(daily_task)])
  quit(save = "no")
}

# All countries together (after the country tasks, or all here if missing)
if (rebuild_daily || !file.exists(daily_file)) {
  build_daily_measures(daily_helpers())
  source("paths.R")
}


# ==========================
# Part 3: the het panel
# ==========================

# ---------------------
# Europe and Japan
# ---------------------

# European countries, one "EU" group in the descriptives by country
eu_isos <- c("AUT", "BEL", "BGR", "CHE", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "GBR",
             "GRC", "HRV", "HUN", "IRL", "ISL", "ITA", "LIE", "LTU", "LUX", "LVA", "MKD", "MLT",
             "MNE", "NLD", "NOR", "POL", "PRT", "ROU", "SVK", "SVN", "SWE", "TUR")

# Japan's 7 regions and their prefectures.
# Hokkaido is one prefecture, so it goes with Tohoku (alone it would be one admin unit again)
jpn_regions <- list(
  hokkaido_tohoku = c("hokkaido", "aomori", "iwate", "miyagi", "akita", "yamagata", "fukushima"),
  kanto = c("ibaraki", "tochigi", "gunma", "saitama", "chiba", "tokyo", "kanagawa"),
  chubu = c("niigata", "toyama", "ishikawa", "fukui", "yamanashi", "nagano", "gifu", "shizuoka", "aichi"),
  kinki = c("mie", "shiga", "kyoto", "osaka", "hyogo", "nara", "wakayama"),
  chugoku = c("tottori", "shimane", "okayama", "hiroshima", "yamaguchi"),
  shikoku = c("tokushima", "kagawa", "ehime", "kochi"),
  kyushu_okinawa = c("fukuoka", "saga", "nagasaki", "kumamoto", "oita", "miyazaki", "kagoshima", "okinawa")
)

# Prefecture -> region, for ex "chiba" -> "kanto"
jpn_lookup <- setNames(rep(names(jpn_regions), lengths(jpn_regions)), unlist(jpn_regions))


# -------------------
# Read the panel
# -------------------

# By age group only (0-4, 5-64, 65+):
# all-ages rows (India) and places with no pop are left out
panel <- readRDS(panel_file) %>%
  as_tibble() %>%
  filter(agegroup != 0, population > 0) %>%
  # The HAND, impervious, landslide and travel time columns come as text in
  # the main panel's .rds, so they are made numbers here
  mutate(across(any_of(c("hand_pop_lt_5m", "hand_pop_lt_10m", "hand_pop_lt_20m", "impervious_pct",
                         "impervious_coverage", "landslide_pop_high", "tt_motor_min", "tt_walk_min")),
                as.numeric))


# ----------------
# Urban share
# ----------------

# Urban, city and town shares come from GHSL every 5 years. Each admin unit
# gets one fixed value, from the GHSL year closest to 2000 (2000 itself in
# practice), the same year for all 3 shares, used for every panel year
# The urban share of each panel year's nearest GHSL year (1975 before 1975) is
# kept as urban_share_year, for --urban=varying
panel <- rename(panel, urban_share_year = urban_share)
urban <- panel %>%
  rename(urban_share = urban_share_year) %>%
  filter(!is.na(urban_share)) %>%
  distinct(iso, admin_id, year_5s, urban_share, city_share, town_share) %>%
  arrange(abs(year_5s - 2000), year_5s) %>%
  distinct(iso, admin_id, .keep_all = TRUE) %>%
  select(iso, admin_id, urban_share, city_share, town_share)

panel <- panel %>%
  select(-city_share, -town_share) %>%
  left_join(urban, by = c("iso", "admin_id"))


# -------------------------
# Income by year
# -------------------------

# Income (Kummu log GDP per capita, constant 2021 PPP) for --income=yearly and
# --income=rolling, the other versions are the panel's averages over fixed years.
#  - log_gdppc_year: the unit's income that year (kummu_loggdppc in the panel,
#    the same values as the Kummu file). Years before 1990 use the 1990 income
#  - log_gdppc_roll5: the average of the 5 years before each year (fewer when
#    the window starts before 1990, the Kummu file starts in 1990). Years up
#    to 1990 use the 1990 income
kummu <- read_csv(kummu_year_income_file, show_col_types = FALSE,
                  col_select = c(iso, admin_id, year, kummu_log_gdppc_ppp_filled),
                  col_types = cols(iso = "c", admin_id = "c", year = "i", kummu_log_gdppc_ppp_filled = "d"))
kummu_1990 <- kummu %>% filter(year == 1990) %>% select(iso, admin_id, income_1990 = kummu_log_gdppc_ppp_filled)

income_years <- panel %>%
  distinct(iso, admin_id, year, kummu_loggdppc) %>%
  left_join(kummu_1990, by = c("iso", "admin_id"))
roll5 <- income_years %>%
  distinct(iso, admin_id, year) %>%
  inner_join(kummu, by = c("iso", "admin_id"), suffix = c("", "_kummu"), relationship = "many-to-many") %>%
  filter(year_kummu >= year - 5, year_kummu <= year - 1) %>%
  group_by(iso, admin_id, year) %>%
  summarise(roll5 = mean(kummu_log_gdppc_ppp_filled, na.rm = TRUE), .groups = "drop")
income_years <- income_years %>%
  left_join(roll5, by = c("iso", "admin_id", "year")) %>%
  transmute(iso, admin_id, year,
            log_gdppc_year = if_else(year < 1990, income_1990, kummu_loggdppc),
            log_gdppc_roll5 = if_else(is.na(roll5) & year <= 1990, income_1990, roll5))
stopifnot(!anyDuplicated(income_years[c("iso", "admin_id", "year")]))
panel <- left_join(panel, income_years, by = c("iso", "admin_id", "year"))


# -------------------------
# Rarity of heavy days
# -------------------------

# One row per admin unit, from part 1
wettest_day <- readr::read_csv(wettest_day_file, show_col_types = FALSE,
                          col_types = readr::cols(iso = "c", admin_id = "c")) %>%
  select(iso, admin_id, wettest_day_mm, days_over_50mm)
stopifnot(!anyDuplicated(wettest_day[c("iso", "admin_id")]))
panel <- left_join(panel, wettest_day, by = c("iso", "admin_id"))

# Heavy days in both products, and date agreement, by admin unit and year, from part 2
daily <- read_csv(daily_file, show_col_types = FALSE, col_types = cols(iso = "c", admin_id = "c")) %>% select(-n_days)
stopifnot(!anyDuplicated(daily[c("iso", "admin_id", "year")]))
panel <- left_join(panel, daily, by = c("iso", "admin_id", "year"))


# --------------------------------------------
# Precip at t-2 and t+2 to t+4
# --------------------------------------------

# The precip cubic of the full climate series (ERA5-Land 1950-2025, CHIRPS
# 1981-2025), joined by the actual year like t-1 and t+1 in the panel build, so
# an admin unit's first and last panel years keep them where the climate exists
# Named like the panel's own: prcp_poly_2_ERA5LAND_lag2, prcp_poly_2_CHIRPS_lead3
annual <- read_csv(annual_climate_file, show_col_types = FALSE,
                   col_select = c(iso, admin_id, year, paste0("prcp_poly_", 1:3, "_ERA5LAND")),
                   col_types = cols(.default = col_double(), iso = col_character(), admin_id = col_character())) %>%
  left_join(read_csv(annual_chirps_file, show_col_types = FALSE,
                     col_select = c(iso, admin_id, year, paste0("prcp_poly_", 1:3, "_CHIRPS")),
                     col_types = cols(.default = col_double(), iso = col_character(), admin_id = col_character())),
            by = c("iso", "admin_id", "year"))
stopifnot(!anyDuplicated(annual[c("iso", "admin_id", "year")]))

# Years each period is shifted by: t-2 takes the series of year - 2 (so its
# row is joined to year + 2), t+k takes year + k (joined to year - k)
shifts <- c(lag2 = 2L, lead2 = -2L, lead3 = -3L, lead4 = -4L)
for (period in names(shifts)) {
  shifted <- annual %>%
    mutate(year = year + shifts[[period]]) %>%
    rename_with(~ paste0(.x, "_", period), starts_with("prcp_poly_"))
  panel <- left_join(panel, shifted, by = c("iso", "admin_id", "year"))
}


# --------------------------------
# IDs and fixed effect groups
# --------------------------------

panel <- panel %>%
  mutate(
    agegroup = factor(agegroup),
    year = as.integer(year),
    admin_code = paste(iso, admin_id, sep = "_"),
    adm1_code = paste(iso, adm1_id, sep = "_"),
    country_group = if_else(iso %in% eu_isos, "EU", iso)
  )

# Japan's region of each prefecture (names without accents or spaces)
panel <- panel %>%
  mutate(jpn_region = jpn_lookup[gsub("[^a-z]", "", tolower(iconv(adm1_name, to = "ASCII//TRANSLIT")))])

# A prefecture name that doesn't match would get no region
stopifnot(!anyNA(panel$jpn_region[panel$iso == "JPN"]))

# ADM1 for the FE, 2 special cases:
#  1. ADM1 with one admin unit: ADM1 x year x age would have nothing to
#     compare within, so it uses the country instead (for ex Cyprus, Luxembourg)
#  2. Japan: data only at ADM1 (prefectures), so every ADM1 has one admin
#     unit. Japan uses its 7 standard regions instead, so prefectures are
#     compared within region-year
panel <- panel %>%
  group_by(adm1_code) %>%
  mutate(units_in_adm1 = n_distinct(admin_code)) %>%
  ungroup() %>%
  mutate(fe_adm1 = case_when(
    iso == "JPN" ~ paste0("JPN_", jpn_region),
    units_in_adm1 > 1 ~ adm1_code,
    TRUE ~ iso
  ))


# -------------------------
# Short names and save
# -------------------------

# Shorter var names, for ex tavg_poly_1_ERA5LAND -> tavg_1,

panel <- panel %>%
  rename(tavg_1 = tavg_poly_1_ERA5LAND,
         tavg_2 = tavg_poly_2_ERA5LAND,
         log_gdppc = kummu_loggdppc_avg_2000_2010,
         log_gdppc_1990_2024 = kummu_loggdppc_avg_1990_2024,
         log_gdppc_1990_1999 = kummu_loggdppc_avg_1990_1999,
         log_gdppc_2000_2009 = kummu_loggdppc_avg_2000_2009,
         log_gdppc_2010_2024 = kummu_loggdppc_avg_2010_2024,
         pop_density = ghsl2010_pop_pop_density,
         windmax = windmax_pop_annual,
         winddays = winddays_17p5_pop_annual) %>%
  rename_with(~ sub("_ERA5LAND", "", .x), starts_with("prcp_poly_"))


# What the regs use, kept as they come in the panel:
#  - precip: the daily cubic summed over the year, at t, t-1 and t+1 (the
#    placebo), plus t-2 and t+2 to t+4. t-1 catches deaths from late-year
#    heavy precip that fall in the next calendar year
#  - wind: yearly max wind and days over 17.5 m/s, so windstorms and cyclones
#    aren't counted as precip
#  - income: Kummu GDP per capita (log), 2000-2010 average, plus the 1990-2024,
#    1990-1999, 2000-2009 and 2010-2024 averages, each year's own and the
#    5-year average before each year
#  - density: population-weighted (GHSL 2010)
#  - building cover (GHSL 2000), share of people below 5, 10 and 20 m, and
#    annual rainfall (1981-2010)
# ERA5-Land as prcp_poly_k, CHIRPS as prcp_poly_k_CHIRPS


panel <- panel %>%
  select(
    iso, admin_id, admin_code, adm1_code, fe_adm1,
    country_group, year, agegroup, deaths, population,
    tavg_1, tavg_2, matches("^prcp_poly_[1-3](_lag[12]|_lead[1-4])?$"),
    matches("^prcp_poly_[1-3]_CHIRPS(_lag[12]|_lead[1-4])?$"), windmax, winddays,
    log_gdppc, log_gdppc_1990_2024, log_gdppc_1990_1999, log_gdppc_2000_2009, log_gdppc_2010_2024,
    log_gdppc_year, log_gdppc_roll5, urban_share, urban_share_year, city_share, town_share, built_share_pop, built_share_area,
    pop_density, landscan_pop_density = landscan2011_pop_pop_density,
    starts_with("share_pop_elev_lt_"), baseline_prcp_mm, baseline_prcp_cv,
    wettest_day_mm, days_over_50mm, hand_pop_lt_5m, hand_pop_lt_10m, hand_pop_lt_20m,
    impervious_pct, impervious_coverage, landslide_pop_high, tt_motor_min, tt_walk_min,
    any_of(c("era5_days100", "era5_days200", "era5_days300", "chirps_days100", "chirps_days200", 
             "chirps_days300", "agree_days100", "agree_days200", "agree_days300"))
  )

saveRDS(panel, het_panel_file)
message("wrote: ", het_panel_file, " (", nrow(panel), " rows, ", n_distinct(panel$admin_code), " admin units)")
