# ============================================================================
# 04_drought_split_regs.R
#
# Does drought raise deaths more in months that are normally hot, or in the
# crop season? Same reg as 02 (on the panel from 01), but the year's drought
# term is split by how hot each dry month normally is, or by its crop share
#
# A month's normal temp = the average temp of that calendar month in the place,
# in C, over the 30 years before (for ex July in Phoenix)
#
# By temp, there are four ways to split the drought term (--spec):
#  - linear: one drought effect at the average normal temp, plus its change per
#    1 C hotter normal
#  - season: within each place, its 3 coldest, 6 middle and 3 hottest months
#    each year, so hot is relative to the place
#  - abs (absolute, the main version): across all places, hot = a normal temp
#    in the top quarter of all admin unit-months, cold = the bottom quarter,
#    so hot is in C, whatever the place
#  - bins: same as abs with 10 groups of equal size
#
# By crops (--spec=crop), each month's drought is split by the crop calendar
# c_m, the share of the unit's rainfed crop area growing that month, relative
# to the peak month (heterogeneity_data/06_crop_calendar). dry_crop = sum of
# c_m x d is crop-season drought, dry_offseason = sum of (1 - c_m) x d is
# off-season drought, and the two add up to dry_sum. The split is built here
# when the reg runs, from the calendar files of 06_crop_calendar
#
# Options: see the Options section below
#
# Output: output/data/drought/global-annual/het/drought_split/, one file per
# run with the drought coefs and their vcov (tables and figures in 05)
# ============================================================================


# --------------
# Packages
# --------------

library(dplyr)
library(data.table)
library(fixest)


# --------------
# Options
# --------------

# Each option is passed as --name=value by the sbatch, for ex --spec=abs
# Run in R, nothing is passed, so you get the defaults
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) {
  value <- sub(".*=", "", grep(paste0("^--", name, "="), args, value = TRUE))
  if (length(value) == 0) default else value
}

# The options, default first:
#  - spec = linear | season | abs | bins | crop
#      how the drought term is split (see header)
#      linear: dry_sum (monthly SPI dry side summed over the year) and dxt (the
#      same with each month x its normal minus T*, the sample's average normal),
#      so the dry_sum coef is the effect at T* and the dxt coef the change per 1 C
#  - season_n = 3 | 1
#      with spec season, the number of months in the cold and hot groups: 3 gives
#      3 cold, 6 mid and 3 hot months, 1 gives 1 cold, 10 mid and 1 hot
#  - normal = rolling | fixed
#      normal temp over the 30 years before, or over 1981-2010
#  - precip = yes | no
#      with or without the precip poly
#  - check = none | place | income | place_income
#      extra drought terms: dry_sum x the place's average temp (so the linear
#      slope only comes from seasons within a place), dry_sum x income (so hot
#      isn't just poor), or both
#  - trend = no | unit
#      unit adds a linear trend for each admin unit x age (for the results whose
#      placebo is significant)
#  - placebo = yes | no
#      no: drought and precip at t+1 left out of the reg, on the same rows
#  - fe = saturated | main
#      main drops ADM1 x year x age
#  - het = none | rainfed
#      with spec crop, rainfed splits each drought term by tercile of
#      rainfed cropland share of land (rainfed_share_land, cuts over the admin
#      units). Units without it are dropped
#  - se = adm1 | twoway
#      standard errors clustered by ADM1, or two ways by ADM1 and country x
#      year, so the errors of all units of a country can also move together in
#      a year
#  - calendar = all | annual | staples6
#      with spec crop, which crop calendar: all rainfed crops, annual crops
#      only, or the 6 staples of the ag paper. Annual drops perennials like
#      coffee and sugarcane, which are in the ground all year and flatten the
#      season

SPEC <- get_arg("spec", "linear")
SEASON_N <- as.integer(get_arg("season_n", "3"))
NORMAL <- get_arg("normal", "rolling")
PRECIP <- get_arg("precip", "yes") == "yes"
CHECK <- get_arg("check", "none")
TREND <- get_arg("trend", "no")
PLACEBO <- get_arg("placebo", "yes")
FE_SET <- get_arg("fe", "saturated")
HET <- get_arg("het", "none")
CALENDAR <- get_arg("calendar", "all")
SE <- get_arg("se", "adm1")
# The rainfed terciles split the crop terms only
stopifnot(HET == "none" || SPEC == "crop")
stopifnot(PLACEBO %in% c("yes", "no"), FE_SET %in% c("saturated", "main"), HET %in% c("none", "rainfed"),
          CALENDAR %in% c("all", "annual", "staples6"), SE %in% c("adm1", "twoway"))

# Run name, for the output file, for ex abs_rolling or linear_rolling_income
RUN <- paste0(SPEC, if (SPEC == "season" && SEASON_N != 3) paste0("_n", SEASON_N), "_", NORMAL,
              if (!PRECIP) "_noprecip", if (CHECK != "none") paste0("_", CHECK),
              if (TREND == "unit") "_unittrend", if (FE_SET == "main") "_mainfe", if (PLACEBO == "no") "_noplacebo",
              if (HET != "none") paste0("_het", HET),
              if (SPEC == "crop" && CALENDAR != "all") paste0("_crop", CALENDAR),
              if (SE == "twoway") "_se2way")

# fixest on 1 thread, jobs on more threads got stuck on Midway
setFixest_nthreads(1)


# ------------
# Paths
# ------------

# het_panel_file (from 01) and results_dir
source("paths.R")
OUTPUT_DIR <- file.path(results_dir, "drought_split")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# The groups of months need each month's drought and normal temp, which the panel
# doesn't keep, so they're rebuilt from the monthly climate files
# Same matching to the panel's admin units (climate_inputs.R) and same functions used
# (from 06_admin_drought_terms.R) as the 2_panel_build scripts

repo_dir <- normalizePath("../../..")
build_dir <- file.path(repo_dir, "1_data/panel_build")
if (SPEC != "linear") {
  source(file.path(build_dir, "paths.R"))
  source(file.path(build_dir, "climate_inputs.R"))
  source(file.path(repo_dir, "1_data/climate_data/climate_aggregation_global/era5land_admin/panel/06_admin_drought_terms.R"))
}


# --------------------
# Regression terms
# --------------------

# Periods: this year (t), last year (t-1) and next year (t+1, placebo)
WHEN <- c(t = "", `t-1` = "_lag1", `t+1` = "_lead1")
POLY <- paste0(rep(paste0("prcp_poly_", 1:3), each = 3), WHEN)

# FE: admin unit x age, country x year x age, ADM1 x year x age (--fe=main:
# without ADM1 x year x age)
# With --trend=unit each admin unit x age also gets its own linear trend, so a
# place whose death rate drifts at its own pace doesn't look like a drought effect
FE <- paste("admin_code^agegroup + iso^year^agegroup", if (FE_SET == "saturated") "+ fe_adm1^year^agegroup",
            if (TREND == "unit") "+ admin_code^agegroup[year]")

# Groups of months, cold to hot (none for linear)
GROUPS <- switch(SPEC, linear = NULL, bins = paste0("b", 1:10), crop = c("crop", "offseason"),
                 c("cold", "mid", "hot"))

# Groups counted in the climate control (see Regression): all but mid for abs, all but bin 5 for bins, none for season
CONTROL_GROUPS <- switch(SPEC, abs = c("cold", "hot"), bins = paste0("b", setdiff(1:10, 5)), NULL)


# --------------
# Read the panel
# --------------

# The panel from 01, with income as the 2000-2010 Kummu average
panel <- readRDS(het_panel_file) %>%
  mutate(log_gdppc = log_gdppc_2000_2010)

# Rows with every rainfall and temp term and the normals, the same rows for every spec
# (the rolling normal starts in 1965, so all mortality years have it)
panel <- filter(panel, if_all(all_of(c(paste0("dry_sum", WHEN), paste0("dry_x_normal_", NORMAL, WHEN), POLY,
                                       "tavg_1", "tavg_2", paste0("normal_", NORMAL), "normal_fixed")), ~ !is.na(.x)))
if (grepl("income", CHECK)) panel <- filter(panel, !is.na(log_gdppc))
if (HET == "rainfed") panel <- filter(panel, !is.na(rainfed_share_land))


# ----------------
# Groups of months
# ----------------

# Every month of a country's panel units, all years: its drought d 
# (the monthly SPI dry side, max(0, -SPI)) and its normal temp
country_months <- function(code) {
  m <- read_climate_source(code, "monthly", c("prcp_pop_p1", "tmean_pop_p1")) %>%
    panel_climate_ids(c("prcp_pop_p1", "tmean_pop_p1")) %>%
    mutate(region_id = paste(iso, admin_id, sep = ":"))
  monthly_drought(m)[, .(iso, admin_id, year, month, d = pmax(0, -spi01), normal = get(paste0("normal_", NORMAL)))]
}

# crop: each month's weight, between 0 and 1, from the crop calendar, one file
# per country (current boundaries), matched to the panel's admin units like the
# monthly climate. Units with no rainfed crop area have 0 in every month
read_calendar <- function() {
  column <- paste0("crop_season_weight_", CALENDAR)
  calendar <- rbindlist(lapply(climate_maps$country, function(code) {
    path <- file.path(het_dir, "06_crop_calendar", code, "current_boundaries", sprintf("crop_calendar_%s.csv", tolower(code)))
    fread(path, select = c("region_id", "month", column), colClasses = list(character = "region_id"))[, climate_country := code]
  }))
  as.data.table(panel_climate_ids(calendar, column, ignore_missing = TRUE))[, .(iso, admin_id, month, w = get(column))]
}
# Units with no rainfed crops are in the calendar with 0 in every month (all
# their drought is off-season). Units missing from the calendar keep NA, so
# their years drop from the crop split
add_weight <- function(months) {
  months <- merge(months, read_calendar(), by = c("iso", "admin_id", "month"), all.x = TRUE)
  message("admin units missing from the crop calendar, dropped: ", uniqueN(months[is.na(w), .(iso, admin_id)]))
  months
}

# For each admin unit x year: d summed over the months in each group (dry_<group>)
# and the number of months in each group (n_<group>), with t-1 and t+1
# A month with no normal gets no group, so its year gets NAs

group_terms <- function(months) {
  sample_years <- distinct(panel, iso, admin_id, year)
  # crop: each month's drought is split by its weight, no groups or cuts
  if (SPEC == "crop") {
    months <- add_weight(months)
    # Each month's drought goes w to crop season and 1 - w to off-season
    terms <- months[, setNames(list(sum(w * d), sum((1 - w) * d), .N), c(paste0("dry_", GROUPS), "n_months")),
                    by = .(iso, admin_id, year)][n_months == 12][, n_months := NULL]
    terms <- add_climate_years(as_tibble(terms), paste0("dry_", GROUPS))
    return(list(terms = semi_join(terms, sample_years, by = c("iso", "admin_id", "year")), cuts = NULL))
  }
  # Each month's group: season ranks the place's 12 months that year, abs and
  # bins compare its normal with cuts over all admin unit-months of the sample
  if (SPEC == "season") {
    months[, rank := frank(normal, ties.method = "first", na.last = "keep"), by = .(iso, admin_id, year)]
    months[, group := fifelse(rank <= SEASON_N, "cold", fifelse(rank > 12 - SEASON_N, "hot", "mid"))]
    cuts <- NULL
  } else {
    # Cuts over the months of the sample's admin unit-years
    in_sample <- merge(months, sample_years, by = c("iso", "admin_id", "year"))$normal
    cuts <- quantile(in_sample, if (SPEC == "abs") c(0.25, 0.75) else seq(0.1, 0.9, 0.1), na.rm = TRUE)
    months[, group := GROUPS[findInterval(normal, cuts) + 1L]]
  }
  # Sums over each admin unit's year, full years only, then last and next year
  terms <- months[, c(setNames(lapply(GROUPS, function(g) sum(d * (group == g))), paste0("dry_", GROUPS)),
                      setNames(lapply(GROUPS, function(g) sum(group == g)), paste0("n_", GROUPS)),
                      list(n_months = .N)), by = .(iso, admin_id, year)][n_months == 12][, n_months := NULL]
  terms <- add_climate_years(as_tibble(terms), paste0("dry_", GROUPS))
  list(terms = semi_join(terms, sample_years, by = c("iso", "admin_id", "year")), cuts = cuts)
}

# Every country's months, kept for the panel's admin units, summed by group and
# added to the panel (rows without a full year of groups dropped)
cuts <- NULL
if (SPEC != "linear") {
  months <- rbindlist(lapply(climate_maps$country, function(code) {
    message("monthly drought: ", code)
    country_months(code)
  }))
  months <- months[paste(iso, admin_id) %in% paste(panel$iso, panel$admin_id)]
  groups <- group_terms(months)
  cuts <- groups$cuts
  rm(months)
  panel <- inner_join(panel, groups$terms, by = c("iso", "admin_id", "year")) %>%
    filter(if_all(all_of(paste0("dry_", rep(GROUPS, each = 3), WHEN)), ~ !is.na(.x)))
}


# ---------------
# Drought terms
# ---------------

# Linear only: T* = the average normal temp over the sample's admin unit-years
# dxt = dry_x_normal - T* x dry_sum, so each month's drought x (normal - T*),summed over the year
T_STAR <- NA
if (SPEC == "linear") {
  T_STAR <- mean(distinct(panel, admin_code, year, normal = .data[[paste0("normal_", NORMAL)]])$normal)
  for (w in WHEN) panel[[paste0("dxt", w)]] <- panel[[paste0("dry_x_normal_", NORMAL, w)]] - T_STAR * panel[[paste0("dry_sum", w)]]
}

# The checks, any spec: dxp = dry_sum x the place's average temp, dxi = dry_sum x income, both centered on their average
centered <- function(v) panel[[v]] - mean(distinct(panel, admin_code, x = .data[[v]])$x)
for (w in WHEN) {
  if (grepl("place", CHECK)) panel[[paste0("dxp", w)]] <- panel[[paste0("dry_sum", w)]] * centered("normal_fixed")
  if (grepl("income", CHECK)) panel[[paste0("dxi", w)]] <- panel[[paste0("dry_sum", w)]] * centered("log_gdppc")
}
# het = rainfed: each drought term times a dummy for the unit's rainfed tercile,
# with the cuts over the admin units
TERCILES <- c("low", "mid", "high")
if (HET == "rainfed") {
  units <- distinct(panel, admin_code, rainfed_share_land)
  cuts <- quantile(units$rainfed_share_land, c(1/3, 2/3))
  panel$rf_tercile <- TERCILES[findInterval(panel$rainfed_share_land, cuts, rightmost.closed = TRUE) + 1L]
  for (g in GROUPS) for (w in WHEN) for (k in TERCILES)
    panel[[paste0("dry_", g, "_", k, w)]] <- panel[[paste0("dry_", g, w)]] * (panel$rf_tercile == k)
}

message(RUN, ": ", nrow(panel), " rows, ", n_distinct(panel$admin_code), " admin units",
        if (SPEC == "linear") paste0(", T* = ", round(T_STAR, 2), " C"))


# ----------------
# Regression
# ----------------

# --placebo=no: same rows, but drought and precip at t+1 leave the reg
if (PLACEBO == "no") {
  WHEN <- WHEN[c("t", "t-1")]
  POLY <- paste0(rep(paste0("prcp_poly_", 1:3), each = length(WHEN)), WHEN)
}

# Drought terms: dry_sum and dxt (linear), or D summed by group of months
drought <- if (SPEC == "linear") c(paste0("dry_sum", WHEN), paste0("dxt", WHEN)) else paste0("dry_", rep(GROUPS, each = length(WHEN)), WHEN)
if (HET == "rainfed") drought <- unlist(lapply(TERCILES, function(k) sub("^(dry_[a-z]+)", paste0("\\1_", k), drought)))

# Climate control: linear with the rolling normal also has the year's average normal, since it moves over time
# abs and bins have the number of the year's months in each group instead (mid or bin 5 left out)
# season has none since every year has 3, 6 and 3
control <- if (SPEC == "linear") { if (NORMAL == "rolling") "normal_rolling" } else if (length(CONTROL_GROUPS)) paste0("n_", CONTROL_GROUPS)

# Temp, precip poly (or not), the drought terms, the checks and the climate control, all by age group
terms <- c("tavg_1", "tavg_2", if (PRECIP) POLY, drought,
           if (grepl("place", CHECK)) paste0("dxp", WHEN), if (grepl("income", CHECK)) paste0("dxi", WHEN), control)
f <- as.formula(paste("deaths ~", paste0("i(agegroup, ", terms, ")", collapse = " + "), "|", FE))
CLUSTER <- if (SE == "twoway") ~adm1_code + iso^year else ~adm1_code
model <- fepois(f, data = panel, offset = ~log(population), cluster = CLUSTER)

# Drought coefs and their vcov, for 05
keep <- grep(":(dry_|dxt|dxp|dxi)", names(coef(model)), value = TRUE)
saveRDS(list(run = RUN, spec = SPEC, coef = coef(model)[keep], vcov = vcov(model)[keep, keep],
             nobs = nobs(model), t_star = T_STAR, cuts = cuts),
        file.path(OUTPUT_DIR, paste0(if (SPEC == "crop") "month_" else "temp_", RUN, ".rds")))
message("wrote: ", file.path(OUTPUT_DIR, paste0(if (SPEC == "crop") "month_" else "temp_", RUN, ".rds")))
