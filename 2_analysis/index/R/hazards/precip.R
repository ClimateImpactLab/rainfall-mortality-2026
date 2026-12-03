#========================================================================================#
#' Hazard config: extreme precipitation. Sourced by _common.R when VI_HAZARD = "precip".
#' Same structure as hazards/drought.R; design notes in 2_analysis/index/README.md.
#========================================================================================#

HAZARD_NAME <- "precip"
PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/precip_het_panel.rds")
DROUGHT_PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                                "panel_update/reg_panels/drought_het_panel.rds")
SPI_COLS <- c("spi12_dry", "spi12_dry_lag1", "spi12_dry_lead1",
              "spi12_dry_CHIRPS", "spi12_dry_CHIRPS_lag1", "spi12_dry_CHIRPS_lead1")

# Drought (spi12_dry) is a control here; the precip panel doesn't carry it, so join it in from
# the drought panel (same unit-years, same rainfall). The unit-year table is cached in SCRATCH
# the first time (step 0 builds it).
prep_panel <- function(p) {
  f <- file.path(SCRATCH, "spi12_unit_year.rds")
  if (!file.exists(f)) {
    readRDS(DROUGHT_PANEL_FILE) |>
      dplyr::distinct(admin_code, year, .keep_all = TRUE) |>
      dplyr::select(admin_code, year, dplyr::all_of(SPI_COLS)) |>
      saveRDS(f)
  }
  dplyr::left_join(p, readRDS(f), by = c("admin_code", "year"))
}
prep_units_panel <- function(p) p   # log_gdppc is already in the precip panel

# ---------------------------------------------------------------------------
# Treatment, controls, lags
# ---------------------------------------------------------------------------
# Treatment: the daily-rain polynomial (sums over the year's days of P, P^2, P^3)
TREAT <- paste0("prcp_poly_", 1:3)
# Drought at the same lags as the treatment; temperature at t
LAGGED_CONTROLS <- "spi12_dry"
TEMPS <- c("tavg_1", "tavg_2")
# Het regressions: drought is interacted with the same rank, so the precip slope doesn't pick up
# drought heterogeneity (review, 2026-12-02)
HET_CONTROLS <- "spi12_dry"
# P^3 sums reach ~1e9: divide each treatment column by its SD before fitting
STANDARDISE_TREAT <- TRUE
SAMPLE_TERMS <- c(as.vector(outer(c(TREAT, LAGGED_CONTROLS), c("", "_lag1", "_lead1"), paste0)), TEMPS)

# Reported numbers: % change in annual deaths from one day of X mm vs a dry day,
# 100 x sum_p theta_p X^p (a day of X mm adds X^p to the year's sum of P^p)
X_REF <- c(25, 50, 100, 150)
SUMMARIES <- setNames(lapply(X_REF, \(x) x^(1:3)), paste0("x", X_REF))
# t and t-1 combined: a day affects both years, so the cumulative effect is the SUM
# (drought used the average; open question for Tom)
LAG_COMBINE <- "sum"
# The summary used where one number is needed (CV choice plots, effect lines)
HEADLINE <- "x50"
EFFECT_LAB <- "% change in annual deaths from one X-mm day (vs a dry day)"
EFFECT_SHORT <- "from one 50-mm day"   # the HEADLINE summary
EFFECT_YLAB <- "% change in annual deaths from one\nday of X mm vs a dry day (95% CI)"
SUMMARY_LAB <- c(x25 = "one 25-mm day", x50 = "one 50-mm day", x100 = "one 100-mm day", x150 = "one 150-mm day")
TREAT_SYM <- "R"   # symbol in tables (rain)

# Step 2 specs: main + robustness (tails, product, wind)
POLY_CHIRPS <- paste0("prcp_poly_", 1:3, "_CHIRPS")
STEP2_SPECS <- list(
  main = list(),
  placebo = list(lead = TRUE),
  chirps = list(treat = POLY_CHIRPS, lagged_controls = "spi12_dry_CHIRPS", summaries = SUMMARIES),
  era5_chirpsample = list(prep = function(p) dplyr::filter(p, !is.na(prcp_poly_1_CHIRPS), !is.na(prcp_poly_1_CHIRPS_lag1))),
  no_col_ecu = list(prep = function(p) dplyr::filter(p, !iso %in% c("COL", "ECU"))),
  winsor = list(prep = function(p) {
    for (v in as.vector(outer(TREAT, c("", "_lag1"), paste0))) {
      cap <- stats::quantile(p[[v]], 0.999, na.rm = TRUE); p[[v]] <- pmin(p[[v]], cap)
    }
    p
  }),
  wind = list(extra_controls = c("windmax", "winddays"))
)
REPORT_SWING <- FALSE
STEP2_ROBUST <- c(main = "main", chirps = "CHIRPS", era5_chirpsample = "ERA5 on CHIRPS sample",
                  no_col_ecu = "without COL, ECU", winsor = "winsorised p99.9", wind = "+ wind")

# Het regressions: fifths only (a separate cubic per tenth rests on a handful of extreme years)
BIN_SPECS <- "bins5"

# ---------------------------------------------------------------------------
# Index variables (directions as proposed ex ante; urban and density are open, see the precip deck)
#   dir: +1 if higher raw value = more vulnerable to extreme rain, -1 otherwise
# ---------------------------------------------------------------------------
VARS <- tibble::tribble(
  ~var,                    ~concept,       ~label,                    ~source,          ~dir, ~unit,
  "log_gdppc",             "Poor",         "Income",                  "Kummu",          -1,   "US$ GDP pc",
  "urban_share",           "Urban",        "Urban share",             "GHSL",           +1,   "%",
  "pop_density",           "Urban",        "Population density",      "panel",          +1,   "people/km2",
  "built_share_pop",       "Urban",        "Building cover",          "GHSL",           +1,   "%",
  "share_pop_elev_lt_10m", "Coastal",      "Population below 10 m",   "panel",          +1,   "%",
  "hand_pop_lt_5m",        "Riverine",     "Population < 5 m above river", "HAND",      +1,   "%",
  "baseline_prcp_mm",      "Unaccustomed", "Annual rainfall",         "ERA5-Land, 1981-2010", -1, "mm",
  "wettest_day_mm",        "Unaccustomed", "Typical wettest day",     "ERA5-Land",      -1,   "mm"
)
EXTRA_VARS <- c("days_over_50mm", "share_pop_elev_lt_20m")

# Step 4: the variables kept after step 3 (all 8 until step 3 is reviewed)
STEP4_VARS <- VARS$var
STEP4_COR_CONCEPTS <- c("Poor", "Urban")
PCA_TERM_LABELS <- NULL   # default: "<Concept>: <variable>"

show_value <- function(var, x) {
  switch(var,
    log_gdppc = exp(x),
    share_pop_elev_lt_10m = 100 * x,
    hand_pop_lt_5m = 100 * x,
    x)
}
fmt_value <- function(var, x) {
  v <- show_value(var, x)
  if (var == "log_gdppc") paste0("$", scales::comma(v, accuracy = 100))
  else if (var %in% c("baseline_prcp_mm", "wettest_day_mm")) paste(scales::comma(v, accuracy = 1), "mm")
  else if (var == "pop_density") paste(scales::comma(v, accuracy = 1), "/km2")
  else paste0(scales::number(v, accuracy = if (max(abs(v)) < 10) 0.1 else 1), "%")
}
