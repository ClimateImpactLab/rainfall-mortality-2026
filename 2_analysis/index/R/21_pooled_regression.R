#========================================================================================#
#' Step 2: the pooled regression for the hazard (VI_HAZARD), no heterogeneity, plus checks
#'
#' Marine's pooled spec: fepois of deaths on the treatment x age at t and t-1, with the hazard's
#' lagged controls (drought: the precip poly; precip: drought) at the same lags and temperature
#' (tavg_1, tavg_2) x age; FE admin x age, country x year x age, ADM1 x year x age; offset log(pop);
#' unweighted; SEs clustered by ADM1. The main spec has no t+1 (lead); the placebo adds it.
#' Reported: the hazard's SUMMARIES (drought: the coefficient on D; precip: one X-mm day vs a dry
#' day) x 100 = % change in deaths, for t, t-1 and the two combined (LAG_COMBINE: avg or sum).
#'
#' One spec per run (Slurm array): --spec=<name>, or --spec-index=<i> (0-based) into STEP2_SPECS
#' in the hazard config (drought: main, placebo, bins, dry_wsum, mckee, temp4; precip: main,
#' placebo, chirps, era5_chirpsample, no_col_ecu, winsor, wind).
#' The climate controls are divided by their SD (and the treatment too if STANDARDISE_TREAT) for
#' numerical conditioning: daily-power sums reach ~1e9 and fixest otherwise floors a non-PSD vcov.
#'
#' Outputs: SCRATCH/step2/coefs_<spec>.csv, sample_<spec>.csv; main (and temp4): model_<spec>.rds
#' (coefficients, vcov and SDs, for 23_climate_response_curves.R); drought main: d_variation.csv
#' Run: sbatch 2_analysis/index/slurm/2_pooled_response.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)  # Marine: jobs on more threads got stuck on Midway

args <- commandArgs(trailingOnly = TRUE)
SPEC <- sub("^--spec=", "", grep("^--spec=", args, value = TRUE))
i <- sub("^--spec-index=", "", grep("^--spec-index=", args, value = TRUE))
if (length(i)) SPEC <- names(STEP2_SPECS)[as.integer(i) + 1]
if (!length(SPEC)) SPEC <- "main"
stopifnot(SPEC %in% names(STEP2_SPECS))
S <- STEP2_SPECS[[SPEC]]
lead <- isTRUE(S$lead)
treat <- S$treat %||% TREAT
lagged_controls <- S$lagged_controls %||% LAGGED_CONTROLS
temps <- S$temps %||% TEMPS
extra <- S$extra_controls %||% character()
fe <- S$fe %||% FE_AGE   # optional: other FE (e.g. unit-specific trends)
# Summaries: the spec's own, else the hazard's for the default treatment, else one per column
summaries <- S$summaries %||% (if (is.null(S$treat)) SUMMARIES else setNames(lapply(seq_along(treat), \(k) as.numeric(seq_along(treat) == k)), treat))

OUT <- file.path(SCRATCH, "step2")
dir.create(OUT, showWarnings = FALSE)
WHEN <- if (lead) c(LAGS, LEAD) else LAGS
WINDOWS <- windows_for(lead)

# ---------------------------------------------------------------------------
# Panel: rows with every treatment, control and temp term
# ---------------------------------------------------------------------------
t0 <- Sys.time()
panel <- load_panel(WHEN, treat, lagged_controls, temps, prep = S$prep, extra = extra)
message(HAZARD, " / ", SPEC, ": ", nrow(panel), " rows, ", n_distinct(panel$admin_code), " admin units, ",
        n_distinct(panel$iso), " countries, ", min(panel$year), "-", max(panel$year))
stopifnot(all(as.character(unique(panel$agegroup)) %in% names(AGES)))

# Standardise the controls (and the treatment if the hazard asks): see the header
CONTROLS <- c(temps, as.vector(outer(lagged_controls, WHEN, paste0)), extra)
CTRL_SD <- sapply(CONTROLS, \(v) sd(panel[[v]]))
for (v in names(CTRL_SD)) panel[[v]] <- panel[[v]] / CTRL_SD[[v]]
st <- standardise_treat(panel, treat, WHEN)
panel <- st$panel; TREAT_SD <- st$sd

# ---------------------------------------------------------------------------
# The regression
# ---------------------------------------------------------------------------
controls <- paste0("i(agegroup, ", CONTROLS, ")")
treatment <- paste0("i(agegroup, ", as.vector(outer(treat, WHEN, paste0)), ")")
f <- as.formula(paste("deaths ~", paste(c(controls, treatment), collapse = " + "), "|", fe))
model <- fepois(f, data = panel, offset = ~log(population), cluster = ~adm1_code)
message("fit in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; nobs ", nobs(model))
# main spec: keep the full coefficient vector and covariance, with every SD used (for the
# temperature and precip response curves in 23_climate_response_curves.R)
if (SPEC %in% c("main", "temp4")) {
  saveRDS(list(coef = coef(model), vcov = vcov(model), ctrl_sd = c(CTRL_SD, if (STANDARDISE_TREAT) TREAT_SD)),
          file.path(OUT, paste0("model_", SPEC, ".rds")))
}

# Reported summaries by age
b <- coef(model); V <- vcov(model)
coefs <- map(names(AGES), \(a) {
  treat_summary(b, V, \(col, lag) paste0("agegroup::", a, ":", col, lag), treat, summaries, WINDOWS, TREAT_SD) |>
    mutate(agegroup = a)
}) |> bind_rows() |> relocate(agegroup)

# Swing (one-column treatments, REPORT_SWING): SD of the treatment within a place (its deviation
# from the place's mean), so est x swing = % change per typical event, comparable across measures
uy <- distinct(panel, admin_code, year, .keep_all = TRUE)
swing <- if (REPORT_SWING && length(treat) == 1) {
  sd(uy[[treat]] - ave(uy[[treat]], uy$admin_code))
} else NA_real_

coefs <- coefs |>
  mutate(spec = SPEC, age = AGES[agegroup], p = 2 * pnorm(-abs(est / se)),
         swing = swing, est_per_sd = est * swing, se_per_sd = se * swing,
         n_obs = nobs(model))
write_csv(coefs, file.path(OUT, paste0("coefs_", SPEC, ".csv")))
print(select(coefs, age, term, window, est, se, p), n = Inf)

write_csv(tibble(spec = SPEC, n_obs = nobs(model), rows = nrow(panel), units = n_distinct(panel$admin_code),
                 countries = n_distinct(panel$iso), first_year = min(panel$year), last_year = max(panel$year),
                 unit_years = nrow(uy), swing = swing),
          file.path(OUT, paste0("sample_", SPEC, ".csv")))

# ---------------------------------------------------------------------------
# Main spec, one-column treatment (drought): how much of D's variation is left for identification
# ---------------------------------------------------------------------------
if (SPEC == "main" && length(TREAT) == 1) {
  D <- TREAT
  FE_UY <- "admin_code + iso^year + fe_adm1^year"
  ctl_all <- paste(as.vector(outer(LAGGED_CONTROLS, LAGS, paste0)), collapse = " + ")
  m_unit <- feols(as.formula(paste(D, "~", ctl_all, "| admin_code")), uy, notes = FALSE)
  m_fe <- feols(as.formula(paste(D, "~ 1 |", FE_UY)), uy, notes = FALSE)
  m_all <- feols(as.formula(paste(D, "~", ctl_all, "+", paste(TEMPS, collapse = " + "), "|", FE_UY)), uy, notes = FALSE)
  sd_within <- sd(uy[[D]] - ave(uy[[D]], uy$admin_code))
  dv <- tibble(
    what = c("SD of D within unit", "SD of D left after unit FE + precip poly",
             "SD of D left after all FE", "SD of D left after all FE + precip poly + temp",
             "share of unit-years with D > 0"),
    value = c(sd_within, sd(resid(m_unit)), sd(resid(m_fe)), sd(resid(m_all)), mean(uy[[D]] > 0))
  )
  write_csv(dv, file.path(OUT, "d_variation.csv"))
  print(dv)
}
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
