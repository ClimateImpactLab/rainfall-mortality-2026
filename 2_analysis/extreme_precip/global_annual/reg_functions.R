# ============================================================================
# reg_functions.R
#
# This script defines everything the regression, table and figure scripts of
# this folder need:
#  - the command-line options
#  - the het vars and the precip terms
#  - reading the panel (load_panel)
#  - the groups: pooled, terciles, rank, subsample and the product checks
#  - the regression, and reading the response off the precip cubic
# Scripts 02 to 04, bins/ and checks/ load it first.
#
# What goes into every regression in this folder:
#  - Poisson on annual deaths, log(population) offset, unweighted, SEs
#    clustered by ADM1
#  - the precip cubic (sum over the year's days of daily mm, mm^2, mm^3) at t,
#    and at t+1 as a placebo unless --leads=0, by age group x group
#  - temperature (sum of daily mean temperature and of its square) and wind
#    (yearly max wind, days above 17.5 m/s) by age group as controls
#  - FE: main = admin unit x age and country x year x age, saturated = main +
#    ADM1 x year x age
#
# The response: one day of x mm vs a 0 mm day, 100 x the change in log deaths
# (about the % change in annual deaths), at t (the effect) and t+1 (the
# placebo).
#
# Options (--groups, --product, --sample, --fe, --trends and the checks): see
# "Options" below.
# ============================================================================


# -----------------
# Packages & Paths
# -----------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(fixest)
})

# fixest on 1 thread: jobs on more threads got stuck on Midway
setFixest_nthreads(1)

# paths
source("paths.R")


# ---------------
# Options
# ---------------

# Each option is passed as --name=value by the sbatch, for ex --fe=main
# If you run directly in R, nothing is passed, so you get the default parameters 
args <- commandArgs(trailingOnly = TRUE)

# An option given twice (the sbatch's own, then one passed on) takes the last
get_arg <- function(name, default) {
  value <- sub(".*=", "", grep(paste0("^--", name, "="), args, value = TRUE))
  if (length(value) == 0) default else tail(value, 1)
}


# 1. What gets estimated
#-----------------------
#   - groups = pooled | terciles | rank | subsample
#       which places get their own response (see 03_regs.R):
#       pooled: all admin units together
#       terciles: one response per tercile of each het var
#       rank: the response changes smoothly with each admin unit's percentile
#         rank on a het var (0 = lowest, 1 = highest), to see whether vulnerability
#         rises or falls along it
#       subsample: a profile of admin units vs all the others
#   - check_splits = country | andes | ratio
#       the pooled response split for the product checks (with --groups=pooled):
#       each country with many heavy days, Colombia + Peru +Ecuador vs the rest,
#       or 5 groups of the admin unit's ERA5-Land /CHIRPS ratio
#       (under 0.5, 0.5-1.5, 1.5-2, over 2, no ratio when no CHIRPS data)
#   - vars = the het vars to run, comma separated (default all)
#   - bins = 3
#       number of groups per het var (3 = terciles, 5 = quintiles)
#   - cut_at = 2 groups split at a fixed value of the het var instead of
#       quantiles, for ex --cut_at=50 on urban share: mostly rural vs mostly
#       urban
#   - shape = linear | quadratic
#       how the response changes along the rank (--groups=rank): a straight
#       line, or one that can bend (for ex most vulnerable in the middle)
#   - version = own_income | adm1_income
#       the subsample income: the admin unit's own, or averaged over its ADM1
#       (--groups=subsample, see 02_select_subsample.R)
#   - profile = one subsample profile only, so each profile can be its own job
#   - urban = fixed | varying
#       fixed: each admin unit's urban share is its GHSL value closest to 2000
#       varying (--groups=terciles): each year takes the urban share of its
#       nearest GHSL year (every 5 years from 1975, 1975 before that) and the
#       terciles keep the cut points of the fixed shares, so a place that
#       urbanises moves up. The subsample profiles and the rank stay fixed
#   - income = 2000_2010 | 1990_2024 | 1990_1999 | 2000_2009 | 2010_2024 | yearly | rolling
#       which income the income terciles use (--groups=terciles, --vars=log_gdppc),
#       Kummu log GDP per capita in constant 2021 PPP dollars
#       2000_2010: each admin unit's average over 2000-2010
#       1990_2024, 1990_1999, 2000_2009, 2010_2024: its average over those years
#       yearly: each year takes the unit's income of that year (years before
#         1990 use 1990), with the cut points of the 2000-2010 averages, so a
#         place whose income grows moves up
#       rolling: each year takes the average income of the 5 years before it
#         (years up to 1990 use 1990), with the same cut points
#       The subsample profiles and the rank keep the 2000-2010 income

GROUPS <- get_arg("groups", "pooled")
CHECK_SPLITS <- get_arg("check_splits", "")
ONLY_VARS <- get_arg("vars", "")
BINS <- as.integer(get_arg("bins", "3"))
CUT_AT <- as.numeric(get_arg("cut_at", NA))
SHAPE <- get_arg("shape", "linear")
VERSION <- get_arg("version", "own_income")
PROFILE <- get_arg("profile", "")
URBAN <- get_arg("urban", "fixed")
INCOME <- get_arg("income", "2000_2010")

# 2. Data and specification
#  - product = era5land | chirps
#  - sample = all | chirps
#      chirps: only the admin unit-years CHIRPS covers, to run ERA5-Land on
#      the same rows
#  - fe = saturated | main
#      main drops ADM1 x year x age
#  - trends = no | yes | group
#      yes adds a linear trend per admin unit x age, group one per group x
#      country x age (tells a drift common to a group from one specific to
#      individual places)

PRODUCT <- get_arg("product", "era5land")
SAMPLE <- get_arg("sample", "all")
FE_SET <- get_arg("fe", "saturated")
TRENDS <- get_arg("trends", "no") == "yes"
GROUP_TRENDS <- get_arg("trends", "no") == "group"

# 3. Timing: the placebo and the lags (the pooled checks go to pooled/tests/)
#  - leads = 1 to 4, or 0
#      1: precip at t+1 as a placebo. 2 to 4 add t+2 to t+4. 0: no placebo,
#      precip at t only
#  - lags = 0 to 2
#      adds precip at t-1 and t-2 (1 or 2 lags)
#      The leads and lags are taken from the full climate series (made in 01),
#      so no admin unit loses its first or last years
#  - same_sample = no | yes
#      yes keeps only the rows that have every lead and lag, even when those
#      terms are left out, so a run with and without the placebo use the same
#      admin unit-years (the slides use --leads=0 --same_sample=yes)

LEADS <- as.integer(get_arg("leads", "1"))
LAGS <- as.integer(get_arg("lags", "0"))
SAME_SAMPLE <- get_arg("same_sample", "no") == "yes"

# Countries
#  - drop = one country left out (ISO code)
#  - keep = only these countries (ISO codes, comma separated
DROP <- get_arg("drop", "")
KEEP <- get_arg("keep", "")

# Stop if an option has an unknown value (for ex a typo)
stopifnot(GROUPS %in% c("pooled", "terciles", "rank", "subsample"), CHECK_SPLITS %in% c("", "country", "andes", "ratio"),
          CHECK_SPLITS == "" || GROUPS == "pooled",
          PRODUCT %in% c("era5land", "chirps"), SAMPLE %in% c("all", "chirps"), FE_SET %in% c("main", "saturated"),
          SHAPE %in% c("linear", "quadratic"), VERSION %in% c("own_income", "adm1_income"), LEADS %in% 0:4, LAGS %in% 0:2,
          URBAN %in% c("fixed", "varying"), URBAN == "fixed" || GROUPS == "terciles",
          INCOME %in% c("2000_2010", "1990_2024", "1990_1999", "2000_2009", "2010_2024", "yearly", "rolling"),
          INCOME == "2000_2010" || GROUPS == "terciles")

# The checks on the pooled response (more leads, lags, check splits, a
# country dropped or kept) go in pooled/tests/, apart from the main results
TEST_RUN <- LEADS > 1 || CHECK_SPLITS != "" || DROP != "" || KEEP != "" || LAGS > 0


# Name of one run's output files: what was run (for ex pooled_new, het_k3, etc),
# the FE, then a piece for each option that isn't the default
run_name <- function(part) {
  # What was run
  first <- switch(part,
                  pooled = "pooled_new",
                  het = if (!is.na(CUT_AT)) paste0("het_cut", CUT_AT) else paste0("het_k", BINS),
                  subsample = paste0("subsample_", VERSION, if (PROFILE != "") paste0("_p", PROFILE)),
                  gradient = paste0("gradient_", SHAPE))
  paste0(first, "_", FE_SET,
         # Trends and the rainfall data
         if (TRENDS) "_trends", if (GROUP_TRENDS) "_grouptrends",
         if (PRODUCT == "chirps") "_chirps" else if (SAMPLE == "chirps") "_chirpsample",
         # Checks and countries
         if (CHECK_SPLITS != "") paste0("_by", CHECK_SPLITS),
         if (DROP != "") paste0("_no", DROP),
         if (KEEP != "") paste0("_only", gsub(",", "", KEEP)),
         # Timing
         if (LEADS > 1) paste0("_leads", LEADS), if (LEADS == 0) "_noplacebo",
         if (LAGS > 0) paste0("_lags", LAGS), if (SAME_SAMPLE) "_samesample",
         # Urban share that changes by year
         if (URBAN == "varying") "_urbanvarying",
         # Income of another period, or by year
         if (INCOME != "2000_2010") paste0("_income", INCOME),
         # Runs on some het vars only get their own file, so they never
         # overwrite the run on all of them
         if (ONLY_VARS != "") paste0("_vars-", gsub(",", "-", ONLY_VARS)))
}


# ----------------------------
# Heterogeneity variables
# ----------------------------

# The het vars, each split into terciles, grouped by what they describe:
#  - climate, how much rainfall a place gets:
#      baseline_prcp_mm: annual rainfall, 1981-2010
#      wettest_day_mm: mean annual max day, 1981-2010
#  - terrain, where people live relative to rivers, low land and slopes:
#      share_pop_elev_lt_10m: share of people below 10 m elevation
#      hand_pop_lt_5m: share of people < 5 m above the nearest river (HAND)
#      landslide_pop_high: share of people in high landslide susceptibility
#  - built environment, how built-up and paved the ground is:
#      built_share_pop: building cover where people live
#      impervious_pct: share of impervious surface, roofs, roads and pavement
#        (GMIS 2010)
#  - socioeconomic, money, urbanisation and access to care:
#      log_gdppc: GDP per capita, Kummu 2000-2010 (log)
#      urban_share: share of people in urban areas
#      pop_density: population-weighted density (GHSL), and
#        landscan_pop_density, the same from LandScan
#      tt_motor_min: minutes by car to the nearest hospital or clinic

HET_VARS <- c("baseline_prcp_mm", "wettest_day_mm",
              "share_pop_elev_lt_10m", "hand_pop_lt_5m", "landslide_pop_high",
              "built_share_pop", "impervious_pct",
              "log_gdppc", "urban_share", "pop_density", "landscan_pop_density", "tt_motor_min")

# Vars where many admin units sit at 0 (79% have nobody below 10 m, 38% an
# urban share of 0, most have nobody in high landslide susceptibility) 
# Their first tercile takes all the 0s (see cut_k)
ZERO_MASS <- c("urban_share", "share_pop_elev_lt_10m", "landslide_pop_high")



# ---------------------
# Regression terms
# --------------------


# The years of precip in the reg and their column suffix (t-1 = "_lag1",  t+1 = "_lead1"):
# t, the t+1 placebo, plus any extra leads and lags
# With --leads=0 --same_sample=yes, t+1 is kept only to pick the same rows
# WINDOWS: the years the response is reported for
EXTRA_LEADS <- if (LEADS > 1) 2:LEADS else integer()
LAG_K <- if (LAGS > 0) LAGS:1 else integer()
WHEN <- c(if (LAGS > 0) setNames(paste0("_lag", LAG_K), paste0("t-", LAG_K)),
          t = "", if (LEADS >= 1 || SAME_SAMPLE) c(`t+1` = "_lead1"),
          if (LEADS > 1) setNames(paste0("_lead", EXTRA_LEADS), paste0("t+", EXTRA_LEADS)))
WINDOWS <- as.list(setNames(names(WHEN), names(WHEN)))

# The precip cubic's columns at each period, for ex prcp_poly_2_lead1
poly <- function(periods) as.vector(outer(paste0("prcp_poly_", 1:3), periods, paste0))
POLY <- poly(WHEN)

# Day sizes (mm) at which the cubic is read, up to 250 mm
# Days above that are too rare to estimate the response well
DAYS_MM <- c(50, 100, 150, 200, 250)

# Fixed effects. With --trends=yes the admin unit x age FE gets a linear year trend
FE <- paste0(if (TRENDS) "admin_code^agegroup[year]" else "admin_code^agegroup",
             " + iso^year^agegroup", if (FE_SET == "saturated") " + fe_adm1^year^agegroup")


# -------------------
# Read the panel
# -------------------

# Reads the panel: ids, deaths, population, temperature, wind, the precip cubic 
# at each year in the reg (in units of 100 mm) and the het vars
# Rows missing any term of the reg are dropped 
# Every period's precip (t-1, t-2, t+1 to t+4) comes from the full climate series (built in 01), so a place's first and last years keep it

load_panel <- function() {
  # Precip cubic of one product at t, t-1, t+1 and every period of the reg: ex prcp_poly_2_CHIRPS_lead1
  product_cols <- function(p) as.vector(outer(paste0("prcp_poly_", 1:3, "_", p), unique(c("", "_lag1", "_lead1", WHEN)), paste0))
  panel <- readRDS(het_panel_file)
  
  # The het panel keeps ERA5-Land as prcp_poly_k and CHIRPS as prcp_poly_k_CHIRPS
  stopifnot(all(POLY %in% names(panel)))
  if (PRODUCT == "chirps" || SAMPLE == "chirps") stopifnot(all(product_cols("CHIRPS") %in% names(panel)))
  
  # CHIRPS sample: CHIRPS precip at t and at every lead and lag
  if (SAMPLE == "chirps") {
    panel <- filter(panel, !is.na(prcp_poly_1_CHIRPS), !is.na(prcp_poly_1_CHIRPS_lead1))
    for (k in EXTRA_LEADS) panel <- filter(panel, !is.na(.data[[paste0("prcp_poly_1_CHIRPS_lead", k)]]))
    for (k in LAG_K) panel <- filter(panel, !is.na(.data[[paste0("prcp_poly_1_CHIRPS_lag", k)]]))
  }
  # CHIRPS precip: CHIRPS takes the prcp_poly_k names, so the rest of theode is the same for both products
  if (PRODUCT == "chirps") {
    cols <- product_cols("CHIRPS")
    panel[sub("_CHIRPS", "", cols)] <- panel[cols]
  }
  
  # --income=1990_2024 etc: the average over those years replaces the 2000-2010 income
  if (INCOME %in% c("1990_2024", "1990_1999", "2000_2009", "2010_2024")) {
    stopifnot(paste0("log_gdppc_", INCOME) %in% names(panel))
    panel$log_gdppc <- panel[[paste0("log_gdppc_", INCOME)]]
  }
  
  # Keep rows with every term of the reg
  panel <- filter(panel, if_all(all_of(c(POLY, "tavg_1", "tavg_2", "windmax", "winddays")), ~ !is.na(.x)))
  # --same_sample: from here on only t and t+1 enter the reg (only t with --leads=0)
  if (SAME_SAMPLE) {
    WHEN <<- WHEN[if (LEADS == 0) "t" else c("t", "t+1")]
    WINDOWS <<- as.list(setNames(names(WHEN), names(WHEN)))
    POLY <<- poly(WHEN)
  }
  # --drop and --keep: countries left out or kept
  if (DROP != "") panel <- filter(panel, iso != DROP)
  if (KEEP != "") panel <- filter(panel, iso %in% strsplit(KEEP, ",")[[1]])
  # Precip in units of 100 mm (each poly_k divided by 100^k): the raw mm^3 sums are so large the vcov comes out broken
  panel <- mutate(panel, across(all_of(POLY), ~ .x / 100^as.integer(substr(cur_column(), 11, 11))))
  message(PRODUCT, " rain, ", SAMPLE, " sample: ", nrow(panel), " rows, ",
          n_distinct(panel$admin_code), " admin units")
  panel
}


# ---------------
# Groups
# ---------------

# Splits a het var into k groups with about the same number of admin units,
# labelled "01" (lowest), "02", "03" and so on (2 digits so they sort in order).
# For vars with many 0s, the first group is every unit at or below the 33rd percentile 
# (all the 0s), and the rest is split into k - 1

# The cut points come from x. The groups are given to the values of new, which
# is x itself unless other values are put in x's groups (--urban=varying, --income=yearly)

cut_k <- function(x, k, zero_mass, new = x) {
  
  # Group of the values at, by the quantiles of v (values past v's range go in the first or last group)
  quantile_bins <- function(v, n, at) {
    breaks <- unique(quantile(v, 0:n / n, na.rm = TRUE))
    breaks[c(1, length(breaks))] <- c(-Inf, Inf)
    cut(at, breaks, include.lowest = TRUE, labels = FALSE)
  }
  
  if (n_distinct(x[!is.na(x)]) < k) return(rep(NA_character_, length(new)))
  bin <- rep(NA_integer_, length(new))
  
  if (zero_mass) {
    cutoff <- quantile(x, 1 / 3, na.rm = TRUE)
    low <- !is.na(new) & new <= cutoff
    rest <- !is.na(new) & !low
    bin[low] <- 1L
    bin[rest] <- 1L + quantile_bins(x[!is.na(x) & x > cutoff], k - 1, new[rest])
  } else {
    bin[!is.na(new)] <- quantile_bins(x[!is.na(x)], k, new[!is.na(new)])
  }
  ifelse(is.na(bin), NA_character_, sprintf("%02d", bin))
}

# Groups of one het var, cut over all admin units of the panel (across
# countries, never within: the groups compare places in different countries)

bin_groups <- function(panel, var) {
  # --urban=varying: urban share by admin unit and year, in the terciles (or
  # at the cutoff) of the fixed shares, so a group is per admin unit-year
  if (URBAN == "varying" && var == "urban_share") {
    stopifnot("urban_share_year" %in% names(panel))
    fixed <- distinct(panel, admin_code, urban_share)
    return(distinct(panel, admin_code, year, urban_share_year) %>%
             mutate(group = if (!is.na(CUT_AT)) ifelse(urban_share_year < CUT_AT, "01", "02")
                            else cut_k(fixed$urban_share, BINS, TRUE, new = urban_share_year)) %>%
             filter(!is.na(group)) %>%
             select(admin_code, year, group))
  }
  # --income=yearly, rolling: income by admin unit and year, in the terciles
  # of the 2000-2010 averages, so a group is per admin unit-year
  if (INCOME %in% c("yearly", "rolling") && var == "log_gdppc") {
    by_year <- if (INCOME == "yearly") "log_gdppc_year" else "log_gdppc_roll5"
    stopifnot(by_year %in% names(panel))
    fixed <- distinct(panel, admin_code, log_gdppc)
    return(distinct(panel, admin_code, year, across(all_of(by_year))) %>%
             mutate(group = if (!is.na(CUT_AT)) ifelse(.data[[by_year]] < CUT_AT, "01", "02")
                            else cut_k(fixed$log_gdppc, BINS, FALSE, new = .data[[by_year]])) %>%
             filter(!is.na(group)) %>%
             select(admin_code, year, group))
  }
  # Fixed cutoff: "01" below it, "02" at or above it
  if (!is.na(CUT_AT)) {
    return(distinct(panel, admin_code, across(all_of(var))) %>%
             filter(!is.na(.data[[var]])) %>%
             mutate(group = ifelse(.data[[var]] < CUT_AT, "01", "02")) %>%
             select(admin_code, group))
  }
  distinct(panel, admin_code, across(all_of(var))) %>%
    mutate(group = cut_k(.data[[var]], BINS, var %in% ZERO_MASS)) %>%
    filter(!is.na(group)) %>%
    select(admin_code, group)
}

# Pooled reg: every admin unit in one group, "all"
one_group <- function(panel) distinct(panel, admin_code) %>% mutate(group = "all")

# The countries with the most heavy precip days get their own response in
# the check by country, plus Peru for the Andes. The rest is "other"
BY_COUNTRIES <- c("PHL", "COL", "CRI", "BRA", "MEX", "CHN", "ECU", "USA", "KOR", "AUS", "CHL", "JPN", "PER")

# Pooled check by country (--check_splits=country)
country_groups <- function(panel) {
  distinct(panel, admin_code, iso) %>% 
    mutate(group = if_else(iso %in% BY_COUNTRIES, iso, "other")) %>% 
    select(admin_code, group)
}

# Groups of the pooled checks by kind of place (--check_splits=andes, ratio):
#  - andes: Colombia, Peru and Ecuador, where the products disagree most on
#    extreme precip, vs the rest
#  - ratio: the admin unit's ERA5-Land / CHIRPS ratio of 1981-2010 annual rainfall.
#           the number in front keeps the order in tables and figures
check_groups <- function(panel) {
  
  units <- distinct(panel, admin_code, iso)
  if (CHECK_SPLITS == "andes") return(mutate(units, group = if_else(iso %in% c("COL", "PER", "ECU"), "COL_PER_ECU", "rest")) %>% select(admin_code, group))
  
  ratio <- read_csv(era5_chirps_ratio_file, show_col_types = FALSE, col_types = cols(admin_id = col_character())) %>%
    transmute(admin_code = paste(iso, admin_id, sep = "_"), ratio)
  
  units %>% left_join(ratio, by = "admin_code") %>%
    mutate(group = case_when(is.na(ratio) ~ "5_no ratio", 
                             ratio < 0.5 ~ "1_under 0.5", ratio < 1.5 ~ "2_0.5-1.5",
                             ratio < 2 ~ "3_1.5-2", TRUE ~ "4_over 2")) %>%
    select(admin_code, group)
}


# ---------------
# Regression
# ---------------

# Tempe and wind, by age group in the reg
CONTROLS <- c("tavg_1", "tavg_2", "windmax", "winddays")

# One FE Poisson reg: temp and wind by age group, the precip cubic by cell
# (age group x het group, for ex "3_01" = 65+ in the lowest tercile)
fit <- function(df) {
  controls <- paste0("i(agegroup, ", CONTROLS, ")")
  rain <- paste0("i(cell, ", POLY, ")")
  fe <- if (GROUP_TRENDS) paste(FE, "+ iso^group^agegroup[year]") else FE
  f <- as.formula(paste("deaths ~", paste(c(controls, rain), collapse = " + "), "|", fe))
  fepois(f, data = df, offset = ~log(population), cluster = ~adm1_code)
}


# ---------------------------------------
# Reading the response off the cubic
# ---------------------------------------

# Each cell has 3 precip coefs per period (mm, mm^2, mm^3).
# One day of x mm vs a 0 mm day moves log deaths by b1 x + b2 x^2 + b3 x^3
# (x in 100 mm instead of mm, precip terms were rescaled earlier to keep the numbers manageables) 
# Its SE uses the vcov, since the 3 coefs are correlated

# The effect of a day of x mm from one cell's 3 coefs: x, x^2 and x^3 (x in
# 100 mm) as multipliers, for ex 2, 4, 8 for a 200 mm day (unit is still 100mm)
coef_weights <- function(cell, x, periods) {
  setNames(rep((x / 100)^(1:3), length(periods)),
           as.vector(outer(paste0("cell::", cell, ":prcp_poly_", 1:3), WHEN[periods], paste0)))
}

# Estimate (x 100, about %) and SE of a weighted sum of coefs, from a savedfit f (b and V, see run_groups). 
# NA if a coef was dropped
wsum <- function(f, w) {
  if (!all(names(w) %in% names(f$b))) return(c(est = NA, se = NA))
  a <- setNames(rep(0, length(f$b)), names(f$b))
  a[names(w)] <- w
  c(est = 100 * sum(a * f$b), se = 100 * sqrt(as.numeric(t(a) %*% f$V %*% a)))
}

# Joint test that one cell's whole placebo curve is 0: its 3 precip coefs at t+1 all 0 
# (Wald, chi2 with 3 df), from a saved fit f
placebo_joint_p <- function(f, cell) {
  nm <- paste0("cell::", cell, ":prcp_poly_", 1:3, "_lead1")
  if (!all(nm %in% names(f$b))) return(NA_real_)
  b <- f$b[nm]
  pchisq(as.numeric(t(b) %*% solve(f$V[nm, nm]) %*% b), df = 3, lower.tail = FALSE)
}


# ------------------------------------
# One reg by group, and saving it
# ------------------------------------

# one reg with the precip cubic x age x group
# returns the precip coefs and their vcov and each group's effect at every day size and period with its placebo joint test
run_groups <- function(panel, groups) {
  df <- panel %>%
    inner_join(groups, by = intersect(names(groups), c("admin_code", "year"))) %>%
    mutate(cell = paste(agegroup, group, sep = "_"))
  model <- fit(df)
  rain <- grepl("prcp_poly", names(coef(model)))
  f <- list(b = coef(model)[rain],
            V = vcov(model)[rain, rain],
            groups = sort(unique(groups$group)),
            n_obs = nobs(model))
  
  # Every age group x group x day size x period, read off the coefs
  effects <- expand.grid(agegroup = levels(df$agegroup),
                         group = f$groups, 
                         day_mm = DAYS_MM,
                         window = names(WINDOWS),
                         stringsAsFactors = FALSE)
  
  sums <- t(mapply(function(age, g, x, w) wsum(f, coef_weights(paste(age, g, sep = "_"), x, WINDOWS[[w]])),
                   effects$agegroup, effects$group, effects$day_mm, effects$window))
  
  effects <- as_tibble(effects) %>%
    mutate(est = sums[, "est"],
           se = sums[, "se"],
           p = 2 * pnorm(-abs(est / se)),
           n_obs = f$n_obs,
           placebo_joint_p = mapply(function(age, g) placebo_joint_p(f, paste(age, g, sep = "_")), agegroup, group))
  list(coefs = f, effects = effects)
}

# Writes the effects (<name>.csv) and the precip coefs and vcov
# (<name>_coefs.rds, one fit per het var, or "pooled")
write_results <- function(results, dir, name) {
  write_csv(bind_rows(lapply(results, `[[`, "effects"), .id = "model"), file.path(dir, paste0(name, ".csv")))
  saveRDS(lapply(results, `[[`, "coefs"), file.path(dir, paste0(name, "_coefs.rds")))
  message("wrote: ", file.path(dir, paste0(name, ".csv")), " and _coefs.rds")
}



# ---------------------------
# Labels and table cells
# ---------------------------

# Text color of the figures, and the labels of age groups and FE sets
ink <- "#52514e"
ages <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
fe_names <- c(main = "main FE", saturated = "saturated FE")

# Het vars in the order of the doc, with what their lowest and highest
# terciles are
vars <- tibble::tribble(
  ~model, ~label, ~low, ~high,
  "baseline_prcp_mm", "Annual rainfall", "driest", "wettest",
  "wettest_day_mm", "Mean annual max day", "lowest", "highest",
  "share_pop_elev_lt_10m", "Share of people below 10 m", "fewest", "most",
  "hand_pop_lt_5m", "Share of people within 5 m of a river (HAND)", "fewest", "most",
  "landslide_pop_high", "Share of people in high landslide susceptibility", "fewest", "most",
  "log_gdppc", "Income (log GDP per capita)", "poorest", "richest",
  "urban_share", "Urban share", "least urban", "most urban",
  "pop_density", "Density, GHSL pop-weighted", "least dense", "most dense",
  "landscan_pop_density", "Density, LandScan pop-weighted", "least dense", "most dense",
  "built_share_pop", "Built-up share where people live", "least built", "most built",
  "impervious_pct", "Impervious surface where people live (GMIS)", "least sealed", "most sealed",
  "tt_motor_min", "Travel time to care by car", "closest", "farthest"
)

# Table cells: estimate with stars (* p < 0.10, ** p < 0.05, *** p < 0.01)
# and its SE on the row below in small gray (\se is defined in the doc)
star_cell <- function(est, se) {
  if (length(est) != 1 || is.na(est)) return("")
  p <- 2 * pnorm(-abs(est / se))
  paste0(formatC(est, format = "f", digits = 2), if (p < 0.01) "$^{***}$" else if (p < 0.05) "$^{**}$" else if (p < 0.1) "$^{*}$" else "")
}
se_cell <- function(se) if (length(se) != 1 || is.na(se)) "" else paste0("\\se{", formatC(se, format = "f", digits = 2), "}")

# Two table rows: the estimates after the row's first columns (lead), then the SEs under them (n_lead empty columns first)
est_se_rows <- function(lead, n_lead, est, se) {
  c(paste0(lead, " & ", paste(mapply(star_cell, est, se), collapse = " & "), " \\\\"),
    paste0(strrep(" & ", n_lead), paste(sapply(se, se_cell), collapse = " & "), " \\\\"))
}

# Significant placebo: the joint test of the whole placebo curve at p < 0.05, per age group. 
# Unit trend rows are added only under such a placebo
bad_placebo <- function(joint_p) !is.na(joint_p) & joint_p < 0.05

# p-value cell, for the joint placebo test line of a table
p_cell <- function(p) if (is.na(p)) "" else formatC(p, format = "f", digits = 2)



