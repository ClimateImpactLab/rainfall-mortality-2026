#========================================================================================#
#' Hazard config: drought. Sourced by _common.R when VI_HAZARD = "drought" (the default).
#'
#' Everything hazard-specific lives here: the panel, the treatment and controls, how the
#' treatment's coefficients become reported numbers, the step-2 specs, and the index variables.
#' The scripts in R/ are shared by every hazard (see hazards/precip.R).
#========================================================================================#

HAZARD_NAME <- "drought"
PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
# Applied to the panel after reading (every script): nothing for drought
prep_panel <- function(p) p
# Step 0 only: income is Kummu's 2000-2010 average
prep_units_panel <- function(p) dplyr::mutate(p, log_gdppc = log_gdppc_2000_2010)

# ---------------------------------------------------------------------------
# Treatment, controls, lags
# ---------------------------------------------------------------------------
# Treatment columns (one per year, at each lag): D = dry side of SPI-12
TREAT <- "spi12_dry"
# Controls that come at the same lags as the treatment, and temperature (year t only)
LAGGED_CONTROLS <- paste0("prcp_poly_", 1:3)
TEMPS <- c("tavg_1", "tavg_2")
# Het regressions: other lagged terms also interacted with the rank (none for drought)
HET_CONTROLS <- character()
# Divide the treatment columns by their SD before fitting (conditioning); drought's D is O(1)
STANDARDISE_TREAT <- FALSE
# Columns a row needs to be in the regression sample (Marine's: t, t-1 and the t+1 placebo)
SAMPLE_TERMS <- c(as.vector(outer(c(TREAT, LAGGED_CONTROLS), c("", "_lag1", "_lead1"), paste0)), TEMPS)

# How coefficients become reported numbers: each summary is a weight on each treatment column
# (raw units). Drought: the coefficient itself, x 100 = % change in deaths per 1 SD drier year.
SUMMARIES <- list(spi12_dry = c(spi12_dry = 1))
# t and t-1 combined: "avg" (average of the two coefficients) or "sum"
LAG_COMBINE <- "avg"
# The summary used where one number is needed (CV choice plots, effect lines)
HEADLINE <- "spi12_dry"
EFFECT_LAB <- "% change in deaths per 1 SD drier year"
EFFECT_SHORT <- "per 1 SD drier year"
EFFECT_YLAB <- "% change in annual deaths\nper 1 SD drier year (95% CI)"
SUMMARY_LAB <- c(spi12_dry = "1 SD drier year")
TREAT_SYM <- "D"   # symbol in tables

# Step 2 specs: main + checks. Each: lead (add t+1), treat / summaries (override), temps,
# extra_controls, prep (panel -> panel, run before the sample filter), sample_terms (override)
STEP2_SPECS <- list(
  main = list(),
  placebo = list(lead = TRUE),
  # SPI-12 severity bins (McKee): mild 0-1, moderate 1-1.5, severe 1.5-2, extreme 2+ SD below normal
  bins = list(
    treat = paste0("bin_", c("mild", "moderate", "severe", "extreme")),
    prep = function(p) {
      cuts <- c(mild = 0, moderate = 1, severe = 1.5, extreme = 2)
      for (w in c("", "_lag1")) {
        d <- p[[paste0("spi12_dry", w)]]
        for (k in seq_along(cuts)) {
          hi <- if (k < length(cuts)) cuts[k + 1] else Inf
          p[[paste0("bin_", names(cuts)[k], w)]] <- as.numeric(if (k == 1) d > 0 & d < hi else d >= cuts[k] & d < hi)
        }
      }
      p
    }),
  dry_wsum = list(treat = "dry_wsum"),   # Marine's monthly SPI dry side, weighted by each month's rain share
  mckee = list(treat = "mckee"),         # McKee drought magnitude
  # 4th-order temperature polynomial (sums of daily T^3, T^4 from Marine's full panel)
  temp4 = list(temps = paste0("tavg_", 1:4), prep = function(p) join_temp34(p))
)
# T^3, T^4 sums (tavg_poly_3/4_ERA5LAND) from Marine's full panel, for the temp4 check
join_temp34 <- function(p) {
  full <- data.table::fread(file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                                      "panel_update/combined_panel/03_panel_full.csv"),
                            select = c("iso", "admin_id", "year", "tavg_poly_3_ERA5LAND", "tavg_poly_4_ERA5LAND"),
                            colClasses = list(character = c("iso", "admin_id")))
  t34 <- full |> dplyr::distinct(iso, admin_id, year, .keep_all = TRUE) |>
    dplyr::transmute(admin_code = paste(iso, admin_id, sep = "_"), year, tavg_3 = tavg_poly_3_ERA5LAND, tavg_4 = tavg_poly_4_ERA5LAND)
  rm(full); invisible(gc())
  dplyr::inner_join(p, t34, by = c("admin_code", "year")) |> dplyr::filter(!is.na(tavg_3), !is.na(tavg_4))
}

# Swing (SD within a place) of a one-column treatment: est x swing = % per typical dry year
REPORT_SWING <- TRUE
# Steps 5.2-5.3 (data-chosen weights, LASSO): their code uses drought's variables
WEIGHTS_LASSO <- TRUE
# Step-2 specs shown side by side as robustness (none for drought: its checks have their own slides)
STEP2_ROBUST <- NULL

# Het regressions (steps 3-4): binned specs
BIN_SPECS <- c("bins5", "bins10")

# ---------------------------------------------------------------------------
# Index variables
#   dir: +1 if higher raw value = more vulnerable to drought, -1 otherwise
# ---------------------------------------------------------------------------
VARS <- tibble::tribble(
  ~var,                 ~concept,      ~label,                   ~source,                  ~dir, ~unit,
  "log_gdppc",          "Poor",        "Income",                 "Kummu, 2000-2010 avg",   -1,   "US$ GDP pc",
  "urban_share",        "Rural",       "Urban share",            "GHSL, ~2000",            -1,   "%",
  "baseline_prcp_mm",   "Dry",         "Annual rainfall",        "ERA5-Land, 1981-2010",   -1,   "mm",
  "baseline_prcp_cv",   "Erratic",     "Rainfall CV",            "ERA5-Land, 1981-2010",   +1,   "%",
  "cropland_share",     "Farming",     "Cropland share",         "EarthStat, 2000",        +1,   "% of land",
  "rainfed_share_land", "Farming",     "Rainfed cropland",       "SPAM, 2005",             +1,   "% of land",
  "irrigated_share",    "Unirrigated", "Irrigated share",        "HID, 2000",              -1,   "% of cropland",
  # sign is open (like CV): hotter = more evaporative demand in a dry year
  "tavg_mean",          "Hot",         "Annual mean temperature", "ERA5-Land, sample yrs", +1,   "C"
)
# Extra unit-level columns kept for checks (step 0)
EXTRA_VARS <- "irrigated_share_spam"

# Step 4: the variables kept after step 3 (Tom, 2026-12-02: dry and erratic dropped)
STEP4_VARS <- c("log_gdppc", "urban_share", "cropland_share", "rainfed_share_land", "irrigated_share", "tavg_mean")
# Concepts the step-4 indices are compared with (correlation table)
STEP4_COR_CONCEPTS <- c("Rural", "Poor")
# Short labels for the step-4 PCA loadings table
PCA_TERM_LABELS <- c(log_gdppc = "Poor: income", urban_share = "Rural: urban share", cropland_share = "Farming: cropland",
                     rainfed_share_land = "Farming: rainfed", irrigated_share = "Unirrigated: irrigated share",
                     tavg_mean = "Hot: temperature")

# Raw value as shown to people (income back to dollars, shares to %)
show_value <- function(var, x) {
  switch(var,
    log_gdppc = exp(x),
    urban_share = x,
    baseline_prcp_mm = x,
    tavg_mean = x,
    x * 100)
}
fmt_value <- function(var, x) {
  v <- show_value(var, x)
  if (var == "log_gdppc") paste0("$", scales::comma(v, accuracy = 100))
  else if (var == "baseline_prcp_mm") paste(scales::comma(v, accuracy = 10), "mm")
  else if (var == "tavg_mean") paste(scales::number(v, accuracy = 0.1), "C")
  else paste0(scales::number(v, accuracy = if (max(abs(v)) < 10) 0.1 else 1), "%")
}
