#========================================================================================#
#' Step 4c: how well does each index (and each single variable) explain the data?
#'
#' Fits, on ONE common sample (reg-sample units with all the step-4 variables), the main spec
#' (no lead) with no interaction (baseline), and the linear interaction T x (r - 0.5) (every
#' treatment column, as 31_het_by_rank.R) for each step-4 variable and each step-4 index, ranked
#' over all units or within country. Ranks of the single variables are recomputed on the common sample.
#' Saves fit statistics: within pseudo-R2 (fixest "wpr2"), log-likelihood, deviance. The
#' interaction models are nested in the baseline, so 2 x (logLik - baseline logLik) is a
#' likelihood-ratio statistic (drought: 6 df = t and t-1 x 3 age groups; precip: 18 + drought's 6).
#'
#' One task per model: 0 = baseline, then (step-4 variables + 5 indices) x 2 cuts. --task=0..
#' Outputs: SCRATCH/step4_fit/<model>_<cut>.csv
#' Run: sbatch 2_analysis/index/slurm/43_fit_compare.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

INDICES <- c("additive", "bundle", "weakest", "pca_vars", "pca_concepts")
TASKS <- bind_rows(tibble(model = "baseline", cut = "none"),
                   expand_grid(model = c(STEP4_VARS, INDICES), cut = c("all", "within")))
args <- commandArgs(trailingOnly = TRUE)
task <- as.integer(sub("^--task=", "", grep("^--task=", args, value = TRUE)))
if (!length(task)) task <- 0L
MODEL <- TASKS$model[task + 1]; CUT <- TASKS$cut[task + 1]
message("task ", task, ": ", MODEL, ", cut ", CUT)

OUT <- file.path(SCRATCH, "step4_fit")
dir.create(OUT, showWarnings = FALSE)

WHEN <- LAGS
lagged <- function(cols) as.vector(outer(cols, WHEN, paste0))

# Common sample: units with all the step-4 variables (STEP4_VARS; = the units the indices exist for)
units <- readRDS(UNITS_FILE) |> filter(in_sample, if_all(all_of(STEP4_VARS), \(x) !is.na(x)))
if (MODEL %in% STEP4_VARS) {
  x <- VARS$dir[VARS$var == MODEL] * units[[MODEL]]
  units$r <- if (CUT == "all") pct_rank(x) else ave(x, units$country_group, FUN = pct_rank)
} else if (MODEL %in% INDICES) {
  idx <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == CUT)
  units <- left_join(units, transmute(idx, admin_code, r = .data[[MODEL]]), by = "admin_code")
} else {
  units$r <- 0.5  # baseline: no interaction
}
stopifnot(!anyNA(units$r))

t0 <- Sys.time()
panel <- load_panel(WHEN) |>
  inner_join(select(units, admin_code, r), by = "admin_code")
panel <- standardise_treat(panel)$panel
message(nrow(panel), " rows, ", n_distinct(panel$admin_code), " units")

# As 31_het_by_rank.R (linear): every treatment column (and HET_CONTROLS) x (r - 1/2), by age
controls <- paste0("i(agegroup, ", c(TEMPS, lagged(setdiff(LAGGED_CONTROLS, HET_CONTROLS))), ")")
terms <- paste0("i(agegroup, ", lagged(c(TREAT, HET_CONTROLS)), ")")
if (MODEL != "baseline") {
  for (v in c(TREAT, HET_CONTROLS)) for (l in WHEN) panel[[paste0(v, "_xr", l)]] <- panel[[paste0(v, l)]] * (panel$r - 0.5)
  terms <- c(terms, paste0("i(agegroup, ", lagged(paste0(c(TREAT, HET_CONTROLS), "_xr")), ")"))
}
f <- as.formula(paste("deaths ~", paste(c(controls, terms), collapse = " + "), "|", FE_AGE))
fm <- fepois(f, data = panel, offset = ~log(population), cluster = ~adm1_code)
message("fit in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

# Within pseudo-R2 = 1 - logLik(model) / logLik(FE-only model) (McFadden, as fixest's "wpr2";
# fixest's own refit fails here, so the baseline task fits the FE-only model once)
ll_fe <- NA_real_
if (MODEL == "baseline") {
  f0 <- as.formula(paste("deaths ~ 1 |", FE_AGE))
  ll_fe <- as.numeric(logLik(fepois(f0, data = panel, offset = ~log(population))))
}
fit <- tibble(model = MODEL, cut = CUT, n_obs = nobs(fm), n_units = n_distinct(panel$admin_code),
              n_coef = length(coef(fm)), loglik = as.numeric(logLik(fm)),
              deviance = deviance(fm), ll_fe = ll_fe)
write_csv(fit, file.path(OUT, paste0(MODEL, "_", CUT, ".csv")))
print(fit, width = Inf)
