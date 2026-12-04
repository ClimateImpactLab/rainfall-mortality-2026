#========================================================================================#
#' Ad hoc: why does the precip effect fall with urban share? (precip step 3, urban_share, all units)
#'
#' The step-3 linear spec (poly x (r - 0.5), drought interacted with r too), re-run under one
#' change at a time: placebo / lag structure, functional form, FE and trends, weights, the drought
#' control, and the sample (drop one big country). r = percentile rank of urban share over all
#' reg-sample units (higher = more urban). Everything else as 2_analysis/index/R/31_het_by_rank.R.
#'
#' One spec per task: --task=0..; outputs SCRATCH/diag_urban/<spec>.csv (median and slope by age,
#' summary, window; OLS specs converted to % of the age's mean death rate).
#' Run: VI_HAZARD=precip sbatch adhoc/precip_urban/diag_urban.sbatch
#' One spec by name: --spec=<name> (e.g. VI_HAZARD=precip_rel ... --spec=placebo)
#========================================================================================#

source("2_analysis/index/R/_common.R")
stopifnot(HAZARD %in% c("precip", "precip_rel"))   # precip_rel: the base / placebo / FE / sample specs
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

SUFFIX <- c(`t+1` = "_lead1", t = "", `t-1` = "_lag1", `t-2` = "_lag2")
POLY <- TREAT
TS <- list(t = "t", `t-1` = "t-1")
Q2 <- setNames(lapply(X_REF, \(x) x^(1:2)), paste0("x", X_REF))
EUROPE <- c("AUT", "BEL", "BGR", "CHE", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "FRA", "GBR", "GRC",
            "HRV", "HUN", "IRL", "ISL", "ITA", "LIE", "LTU", "LUX", "LVA", "MKD", "MLT", "MNE", "NLD", "NOR",
            "POL", "PRT", "ROU", "SVK", "SVN", "SWE", "TUR")
drop_iso <- function(isos) function(p) filter(p, !iso %in% isos)
SPECS <- list(
  base         = list(),
  placebo      = list(lags = c("t+1", "t", "t-1")),
  event        = list(lags = c("t+1", "t", "t-1", "t-2")),
  t_only       = list(lags = "t"),
  lag2         = list(lags = c("t", "t-1", "t-2")),
  fe_country_year = list(fe = "admin_code^agegroup + iso^year^agegroup"),
  fe_urban_cy  = list(fe = paste(FE_AGE, "+ iso^year^agegroup^ut")),
  trend_r      = list(trend_r = TRUE),
  unit_trend   = list(fe = "admin_code^agegroup[yr] + iso^year^agegroup + fe_adm1^year^agegroup"),
  linear_only  = list(treat = "prcp_poly_1", summaries = list(x50 = 50, x100 = 100)),
  days100      = list(treat = "era5_days100", summaries = list(day100 = 1), standardise = FALSE),
  no_drought   = list(lagged_controls = character(), het_controls = character()),
  drought_nohet = list(het_controls = character()),
  chirps       = list(treat = paste0(POLY, "_CHIRPS"), lagged_controls = "spi12_dry_CHIRPS",
                      het_controls = "spi12_dry_CHIRPS"),
  ols_popw     = list(family = "ols", weights = "population"),
  ols_unw      = list(family = "ols"),
  pois_unitw   = list(weights = "unitw"),
  drop_USA     = list(prep = drop_iso("USA")),
  drop_JPN     = list(prep = drop_iso("JPN")),
  drop_BRA     = list(prep = drop_iso("BRA")),
  drop_PHL     = list(prep = drop_iso("PHL")),
  drop_MEX     = list(prep = drop_iso("MEX")),
  drop_COL_ECU = list(prep = drop_iso(c("COL", "ECU"))),
  from_1990    = list(prep = function(p) filter(p, year >= 1990)),
  # leave-one-out and controls for the robustness figures (Tom, 2026-12-03)
  drop_THA     = list(prep = drop_iso("THA")),
  drop_ITA     = list(prep = drop_iso("ITA")),
  drop_CHN     = list(prep = drop_iso("CHN")),
  drop_EUROPE  = list(prep = drop_iso(EUROPE)),
  plus_total_r = list(lagged_controls = c(LAGGED_CONTROLS, "prcp_poly_1"),     # annual rain total x rank too
                      het_controls = c(HET_CONTROLS, "prcp_poly_1")),
  only_PHL     = list(prep = function(p) filter(p, iso == "PHL")),
  unit_trend_placebo = list(lags = c("t+1", "t", "t-1"),
                            fe = "admin_code^agegroup[yr] + iso^year^agegroup + fe_adm1^year^agegroup"),
  drop_PHL_placebo = list(lags = c("t+1", "t", "t-1"), prep = drop_iso("PHL")),
  no_covid     = list(prep = function(p) filter(p, !year %in% 2020:2022)),
  # quadratic instead of cubic (Tom, 2026-12-03): does it help with the pre-trends?
  quad_placebo = list(treat = POLY[1:2], summaries = Q2, lags = c("t+1", "t", "t-1")),
  quad_drop_PHL_placebo = list(treat = POLY[1:2], summaries = Q2, lags = c("t+1", "t", "t-1"), prep = drop_iso("PHL")),
  quad_unit_trend_placebo = list(treat = POLY[1:2], summaries = Q2, lags = c("t+1", "t", "t-1"),
                                 fe = "admin_code^agegroup[yr] + iso^year^agegroup + fe_adm1^year^agegroup"),
  # pooled (no heterogeneity) event study, cubic and quadratic, from the same code
  pooled_quad_event    = list(pooled = TRUE, treat = POLY[1:2], summaries = Q2, lags = c("t+1", "t", "t-1", "t-2")),
  pooled_cubic_event   = list(pooled = TRUE, lags = c("t+1", "t", "t-1", "t-2")),
  # ADM1 x year x urban group FE: absorbs any rural-urban gap that moves year to year within a region
  adm1_urban_placebo      = list(lags = c("t+1", "t", "t-1"),
                                 fe = "admin_code^agegroup + iso^year^agegroup + fe_adm1^year^agegroup^ut"),
  quad_adm1_urban_placebo = list(treat = POLY[1:2], summaries = Q2, lags = c("t+1", "t", "t-1"),
                                 fe = "admin_code^agegroup + iso^year^agegroup + fe_adm1^year^agegroup^ut")
)
args <- commandArgs(trailingOnly = TRUE)
task <- as.integer(sub("^--task=", "", grep("^--task=", args, value = TRUE)))
if (!length(task)) task <- 0L
if (any(args == "--count")) { cat(length(SPECS), "\n"); quit(save = "no") }
SPEC <- names(SPECS)[task + 1]
if (length(grep("^--spec=", args))) SPEC <- sub("^--spec=", "", grep("^--spec=", args, value = TRUE))
stopifnot(SPEC %in% names(SPECS))
# Heterogeneity variable: urban share by default; --var=<VARS$var> for another (signed rank, as step 3)
HVAR <- if (length(grep("^--var=", args))) sub("^--var=", "", grep("^--var=", args, value = TRUE)) else "urban_share"
stopifnot(HVAR %in% VARS$var)
S <- SPECS[[SPEC]]
lags <- S$lags %||% c("t", "t-1")
treat <- S$treat %||% POLY
lc <- S$lagged_controls %||% LAGGED_CONTROLS
hc <- if (isTRUE(S$pooled)) character() else S$het_controls %||% HET_CONTROLS
summaries <- S$summaries %||% SUMMARIES
family <- S$family %||% "pois"
fe <- S$fe %||% FE_AGE
message("task ", task, ": ", SPEC)
OUT <- file.path(SCRATCH, "diag_urban")
dir.create(OUT, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Panel: build lag2 / lags of variables the panel doesn't lag, from the unit-year table
# ---------------------------------------------------------------------------
p <- prep_panel(readRDS(PANEL_FILE))
if (!is.null(S$prep)) p <- S$prep(p)
shift_cols <- function(p, vars, k, suffix) {
  uy <- distinct(p, admin_code, year, .keep_all = TRUE) |> select(admin_code, year, all_of(vars))
  # lag2(t) = value at t-2; for the first year of a unit also try lag1 at t-1 (rows before the sample)
  sh <- mutate(uy, year = year - k) |> rename_with(\(x) paste0(x, suffix), all_of(vars))
  left_join(select(p, -any_of(paste0(vars, suffix))), sh, by = c("admin_code", "year"))
}
base_vars <- unique(c(treat, lc))
for (l in lags) {
  cols <- paste0(base_vars, SUFFIX[[l]])
  missing <- base_vars[!cols %in% names(p)]
  if (length(missing)) p <- shift_cols(p, missing, c(`t+1` = 1, `t-1` = -1, `t-2` = -2)[[l]], SUFFIX[[l]])
}
need <- c(as.vector(outer(base_vars, SUFFIX[lags], paste0)), TEMPS)
p <- filter(p, if_all(all_of(need), \(x) !is.na(x)))

u <- readRDS(UNITS_FILE) |> filter(in_sample, !is.na(.data[[HVAR]])) |>
  mutate(r = pct_rank(if (HVAR == "urban_share") urban_share else VARS$dir[VARS$var == HVAR] * .data[[HVAR]]))
p <- inner_join(p, select(u, admin_code, r), by = "admin_code") |>
  # urban group: no urban population (39% of units, one tied rank), then the rest split at their median
  mutate(ut = if_else(r == min(u$r), 1L, if_else(r < median(u$r[u$r > min(u$r)]), 2L, 3L)), yr = year - 2000)
if (family == "ols") p <- mutate(p, rate = 1e5 * deaths / population)
if (identical(S$weights, "unitw")) {
  p <- p |> group_by(admin_code, agegroup) |> mutate(unitw = 1 / mean(deaths)) |> ungroup() |>
    filter(is.finite(unitw))
}
message(nrow(p), " rows, ", n_distinct(p$admin_code), " units, ", n_distinct(p$iso), " countries")

# Standardise the treatment (as the main spec) and the non-het controls
sdv <- setNames(rep(1, length(treat)), treat)
if (S$standardise %||% TRUE) for (v in treat) {
  sdv[[v]] <- sd(p[[v]])
  for (l in lags) p[[paste0(v, SUFFIX[[l]])]] <- p[[paste0(v, SUFFIX[[l]])]] / sdv[[v]]
}
for (v in c(TEMPS, as.vector(outer(lc, SUFFIX[lags], paste0)))) p[[v]] <- p[[v]] / sd(p[[v]])

# ---------------------------------------------------------------------------
# Regression: treatment and het controls x (r - 1/2), by age
# ---------------------------------------------------------------------------
lagged <- function(cols) as.vector(outer(cols, SUFFIX[lags], paste0))
rx <- function(v) paste0(v, "_xr")
for (v in c(treat, hc)) for (l in lags) {
  p[[paste0(rx(v), SUFFIX[[l]])]] <- p[[paste0(v, SUFFIX[[l]])]] * (p$r - 0.5)
}
controls <- c(TEMPS, lagged(setdiff(lc, hc)))
if (isTRUE(S$trend_r)) { p$rtrend <- (p$r - 0.5) * p$yr / 10; controls <- c(controls, "rtrend") }
terms <- paste0("i(agegroup, ", c(controls, lagged(c(treat, hc)), if (!isTRUE(S$pooled)) lagged(rx(c(treat, hc)))), ")")
f <- as.formula(paste(if (family == "ols") "rate" else "deaths", "~", paste(terms, collapse = " + "), "|", fe))
if (any(args == "--dry")) { print(f); print(summary(select(p, any_of(c(lagged(treat), "r", "ut"))))); quit(save = "no") }
t0 <- Sys.time()
w <- if (is.null(S$weights)) NULL else as.formula(paste0("~", S$weights))
model <- if (family == "ols") {
  feols(f, data = p, weights = w, cluster = ~adm1_code)
} else {
  fepois(f, data = p, offset = ~log(population), weights = w, cluster = ~adm1_code)
}
message("fit in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; nobs ", nobs(model))

# ---------------------------------------------------------------------------
# Summaries: each lag alone, t + t-1 (the main "sum"), and all lags summed
# ---------------------------------------------------------------------------
windows <- setNames(as.list(lags), lags)
if (all(c("t", "t-1") %in% lags)) windows$sum <- c("t", "t-1")
if (length(lags) > 2) windows$all <- lags
b <- coef(model); V <- vcov(model)
mbar <- p |> group_by(agegroup) |>
  filter(!is.na(deaths)) |>
  summarise(m = if (is.null(S$weights)) mean(1e5 * deaths / population) else weighted.mean(1e5 * deaths / population, population))
res <- map(names(AGES), \(a) {
  pre <- paste0("agegroup::", a, ":")
  bind_rows(
    treat_summary(b, V, \(col, lag) paste0(pre, col, lag), treat, summaries, windows, sdv, SUFFIX) |>
      mutate(summary = term, term = "median"),
    treat_summary(b, V, \(col, lag) paste0(pre, col, lag), rx(treat), summaries, windows, sdv, SUFFIX) |>
      mutate(summary = term, term = "slope")
  ) |> mutate(agegroup = a)
}) |> bind_rows()
if (family == "ols") {
  res <- res |> left_join(mutate(mbar, agegroup = as.character(agegroup)), by = "agegroup") |>
    mutate(est = est / m, se = se / m) |> select(-m)
}
n_units <- n_distinct(p$admin_code)
res <- res |> mutate(spec = SPEC, age = AGES[agegroup], p = 2 * pnorm(-abs(est / se)), n_obs = nobs(model),
                     n_units = n_units)
res$var <- HVAR
write_csv(res, file.path(OUT, paste0(SPEC, if (HVAR != "urban_share") paste0("__", HVAR), ".csv")))
print(filter(res, summary %in% c("x50", "day100")) |> select(age, term, window, est, se, p), n = Inf)
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
