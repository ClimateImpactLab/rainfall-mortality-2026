#========================================================================================#
#' Hazard config: locally extreme rain days. Sourced by _common.R when VI_HAZARD = "precip_rel".
#'
#' Same panel, controls (drought, temperature) and index variables as hazards/precip.R; the
#' treatment is a count of locally extreme days instead of the daily-rain polynomial:
#'   main: days_gt_p99_f20 = days with rain above the unit's own 99th percentile of daily rain
#'         (1981-2010, all days) and above 20 mm
#' Built from the admin-level daily ERA5-Land means by
#' 1_data/climate_data/climate_aggregation_global/era5land_admin/panel/07_daily_rain_extremes.R
#' (ERA5-LAND-GLOBAL/combined/daily_rain_extremes/). Step 2 compares the other thresholds
#' (95th / 99.9th percentile, floors, 1-in-2 / 5 / 10-year days).
#========================================================================================#

source("2_analysis/index/R/hazards/precip.R")   # panel, drought join, index variables, labels
PRECIP_PREP <- prep_panel
HAZARD_NAME <- "precip_rel"

EXTREMES_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL",
                           "combined/daily_rain_extremes/era5land_daily_rain_extremes_annual.csv")
EXTREME_COLS <- c(paste0("days_gt_", rep(c("p95", "p99", "p999"), each = 3), c("", "_f10", "_f20")),
                  paste0("days_gt_rl", c(2, 5, 10)))

# Join the extreme-day counts (and their t-1, t+1) by admin_code and year. Two climate regions
# that make one panel unit are averaged, as the panel does for its climate. Cached in SCRATCH.
prep_panel <- function(p) {
  f <- file.path(SCRATCH, "daily_extremes_unit_year.rds")
  if (!file.exists(f)) {
    e <- data.table::fread(EXTREMES_FILE, select = c("admin_code", "year", EXTREME_COLS))
    e <- e[!is.na(admin_code) & admin_code != "", lapply(.SD, mean), by = .(admin_code, year)]
    shift_year <- function(k, suffix) {
      x <- data.table::copy(e)[, year := year + k]
      data.table::setnames(x, EXTREME_COLS, paste0(EXTREME_COLS, suffix))
      x
    }
    e <- Reduce(\(a, b) merge(a, b, by = c("admin_code", "year"), all.x = TRUE),
                list(e, shift_year(1, "_lag1"), shift_year(-1, "_lead1")))
    saveRDS(tibble::as_tibble(e), f)
  }
  dplyr::left_join(PRECIP_PREP(p), readRDS(f), by = c("admin_code", "year"))
}

# ---------------------------------------------------------------------------
# Treatment, controls, lags
# ---------------------------------------------------------------------------
TREAT <- "days_gt_p99_f20"
LAGGED_CONTROLS <- "spi12_dry"
HET_CONTROLS <- "spi12_dry"
STANDARDISE_TREAT <- FALSE
SAMPLE_TERMS <- c(as.vector(outer(c(TREAT, LAGGED_CONTROLS), c("", "_lag1", "_lead1"), paste0)), TEMPS)

# Reported: % change in annual deaths from one extra locally extreme day
SUMMARIES <- list(day = 1)
LAG_COMBINE <- "sum"
HEADLINE <- "day"
EFFECT_LAB <- "% change in annual deaths from one extra day above the local 99th percentile (and 20 mm)"
EFFECT_SHORT <- "from one extra locally extreme day"
EFFECT_YLAB <- "% change in annual deaths from one\nextra locally extreme day (95% CI)"
SUMMARY_LAB <- c(day = "one extra locally extreme day")
TREAT_SYM <- "E"

# Step 2: main + the other thresholds + checks. Every spec reports one extra day ("day"), so they
# share the robustness figure.
one <- function(col) list(treat = col, summaries = list(day = 1))
STEP2_SPECS <- list(
  main = list(),
  placebo = list(lead = TRUE),
  p95_f20 = one("days_gt_p95_f20"),
  p999_f20 = one("days_gt_p999_f20"),
  p99 = one("days_gt_p99"),
  p99_f10 = one("days_gt_p99_f10"),
  rl2 = one("days_gt_rl2"),
  rl5 = one("days_gt_rl5"),
  rl10 = one("days_gt_rl10"),
  # three relative bins (20-mm floor): 95-99th, 99-99.9th, above the 99.9th percentile
  relbins = list(treat = c("bin_p95_99", "bin_p99_999", "bin_p999"),
                 summaries = list(b95_99 = c(1, 0, 0), b99_999 = c(0, 1, 0), b999 = c(0, 0, 1)),
                 prep = function(p) {
                   for (w in c("", "_lag1", "_lead1")) {
                     g <- \(k) p[[paste0("days_gt_", k, "_f20", w)]]
                     p[[paste0("bin_p95_99", w)]] <- g("p95") - g("p99")
                     p[[paste0("bin_p99_999", w)]] <- g("p99") - g("p999")
                     p[[paste0("bin_p999", w)]] <- g("p999")
                   }
                   p
                 }),
  plus_total = list(extra_controls = c("prcp_poly_1", "prcp_poly_1_lag1")),   # + annual rain total
  no_phl = list(prep = function(p) dplyr::filter(p, iso != "PHL")),
  no_col_ecu = list(prep = function(p) dplyr::filter(p, !iso %in% c("COL", "ECU"))),
  unit_trend = list(fe = "admin_code^agegroup[yr] + iso^year^agegroup + fe_adm1^year^agegroup",
                    prep = function(p) dplyr::mutate(p, yr = year - 2000))
)
REPORT_SWING <- TRUE
STEP2_ROBUST <- c(main = "main: > p99, 20 mm", p95_f20 = "> p95, 20 mm", p999_f20 = "> p99.9, 20 mm",
                  p99 = "> p99, no floor", p99_f10 = "> p99, 10 mm", rl2 = "> 1-in-2-yr day",
                  rl5 = "> 1-in-5-yr day", rl10 = "> 1-in-10-yr day", plus_total = "+ annual rain total",
                  no_phl = "without the Philippines", no_col_ecu = "without COL, ECU",
                  unit_trend = "unit-specific trends")
BIN_SPECS <- "bins5"
