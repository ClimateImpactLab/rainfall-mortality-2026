#========================================================================================#
#' Step 3: heterogeneity in the hazard's effect (VI_HAZARD), one variable at a time
#'
#' The main step-2 spec (treatment at t and t-1, no lead; the hazard's lagged controls; temp;
#' FE admin x age, country x year x age, ADM1 x year x age; offset log pop; SEs by ADM1), with
#' every treatment column interacted with one variable's signed percentile rank r (higher = more
#' vulnerable, VARS$dir), ranked over all reg-sample units ("all") or within country group.
#' HET_CONTROLS (precip: drought) are interacted with the same rank / bins.
#'
#'   linear   T + T x (r - 0.5), by age: effect at the median unit ("median"), and the slope
#'            ("slope": change in the effect from the least to the most vulnerable unit, r 0 -> 1)
#'   bins5    a separate treatment effect in each fifth of r, by age (ties kept in one bin)
#'   bins10   same, tenths (BIN_SPECS: drought only)
#' Every number is a SUMMARY of the treatment (hazard config; column `summary`), for t, t-1 and
#' the two combined (LAG_COMBINE).
#'
#' One task = one var x cut x spec, --task=0..; outputs SCRATCH/step3/<var>_<cut>_<spec>.csv
#' Run: sbatch 2_analysis/index/slurm/3_het_one_variable.sbatch
#'
#' Step 4 reuses this with --set=index: r = a step-4 index (additive, bundle, weakest, pca_vars,
#' pca_concepts; already a signed percentile rank, from 41_build_indices.R); outputs
#' SCRATCH/step4/<index>_<cut>_<spec>.csv. Run: sbatch 2_analysis/index/slurm/42_het_by_index.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

args <- commandArgs(trailingOnly = TRUE)
SET <- sub("^--set=", "", grep("^--set=", args, value = TRUE))
if (!length(SET)) SET <- "vars"
stopifnot(SET %in% c("vars", "index"))
RANKED <- if (SET == "vars") VARS$var else c("additive", "bundle", "weakest", "pca_vars", "pca_concepts")
TASKS <- expand_grid(spec = c("linear", BIN_SPECS), cut = c("all", "within"), var = RANKED)
task <- as.integer(sub("^--task=", "", grep("^--task=", args, value = TRUE)))
if (!length(task)) task <- 0L
VAR <- TASKS$var[task + 1]; CUT <- TASKS$cut[task + 1]; SPEC <- TASKS$spec[task + 1]
message("set ", SET, ", task ", task, ": ", VAR, ", cut ", CUT, ", ", SPEC)

OUT <- file.path(SCRATCH, if (SET == "vars") "step3" else "step4")
dir.create(OUT, showWarnings = FALSE)

WHEN <- LAGS
WINDOWS <- windows_for()

# ---------------------------------------------------------------------------
# Signed rank of the variable, over reg-sample units that have it
# ---------------------------------------------------------------------------
if (SET == "vars") {
  units <- readRDS(UNITS_FILE) |>
    filter(in_sample, !is.na(.data[[VAR]])) |>
    mutate(x = VARS$dir[VARS$var == VAR] * .data[[VAR]])
  units$r <- if (CUT == "all") pct_rank(units$x) else ave(units$x, units$country_group, FUN = pct_rank)
} else {
  # the step-4 index for this cut (already a signed percentile rank)
  units <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |>
    filter(cut == CUT) |>
    mutate(r = .data[[VAR]])
}

t0 <- Sys.time()
panel <- load_panel(WHEN) |>
  inner_join(select(units, admin_code, r), by = "admin_code")
st <- standardise_treat(panel)
panel <- st$panel
message(nrow(panel), " rows, ", n_distinct(panel$admin_code), " units")

# ---------------------------------------------------------------------------
# Regression
# ---------------------------------------------------------------------------
lagged <- function(cols) as.vector(outer(cols, WHEN, paste0))
controls <- paste0("i(agegroup, ", c(TEMPS, lagged(setdiff(LAGGED_CONTROLS, HET_CONTROLS))), ")")
rx <- function(v) paste0(v, "_xr")   # base name of column v x (r - 1/2); the lag suffix goes after it
if (SPEC == "linear") {
  for (v in c(TREAT, HET_CONTROLS)) for (l in WHEN) panel[[paste0(rx(v), l)]] <- panel[[paste0(v, l)]] * (panel$r - 0.5)
  terms <- paste0("i(agegroup, ", c(lagged(c(TREAT, HET_CONTROLS)), lagged(rx(c(TREAT, HET_CONTROLS)))), ")")
} else {
  n <- as.integer(sub("bins", "", SPEC))
  # Bins cut at the unique quantiles of r over units (as Marine's cut_n): units with tied ranks
  # (e.g. the 39% with no urban population) stay in one bin, so there are no empty or sliver
  # bins; a variable with a big tied block gets fewer than n bins. Each bin is plotted at the
  # mean rank of its units (bin_r).
  u <- distinct(panel, admin_code, r)
  u$bin <- cut(u$r, unique(quantile(u$r, 0:n / n)), include.lowest = TRUE, labels = FALSE)
  panel <- left_join(panel, select(u, admin_code, bin), by = "admin_code")
  panel$cell <- paste(panel$agegroup, panel$bin, sep = "_")
  terms <- paste0("i(cell, ", lagged(c(TREAT, HET_CONTROLS)), ")")
}
f <- as.formula(paste("deaths ~", paste(c(controls, terms), collapse = " + "), "|", FE_AGE))
model <- fepois(f, data = panel, offset = ~log(population), cluster = ~adm1_code)
message("fit in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; nobs ", nobs(model))

# Reported summaries of the treatment block (and of its interaction with r)
b <- coef(model); V <- vcov(model)
summ <- function(prefix, cols) treat_summary(b, V, \(col, lag) paste0(prefix, col, lag), cols, SUMMARIES, WINDOWS, st$sd)
if (SPEC == "linear") {
  res <- map(names(AGES), \(a) bind_rows(
    summ(paste0("agegroup::", a, ":"), TREAT) |> mutate(summary = term, term = "median"),
    summ(paste0("agegroup::", a, ":"), rx(TREAT)) |> mutate(summary = term, term = "slope")
  ) |> mutate(agegroup = a)) |> bind_rows()
} else {
  bins_used <- sort(unique(panel$bin))
  res <- map(names(AGES), \(a) map(bins_used, \(bn) {
    summ(paste0("cell::", a, "_", bn, ":"), TREAT) |> mutate(summary = term, term = as.character(bn))
  }) |> bind_rows() |> mutate(agegroup = a)) |> bind_rows()
  bin_units <- u |> group_by(bin) |> summarise(bin_units = n(), bin_r = mean(r))
}
res <- res |>
  relocate(agegroup, term, summary) |>
  mutate(var = VAR, cut = CUT, spec = SPEC, age = AGES[agegroup], p = 2 * pnorm(-abs(est / se)),
         n_obs = nobs(model), n_units = n_distinct(panel$admin_code))
if (SPEC != "linear") res <- left_join(res, mutate(bin_units, term = as.character(bin)) |> select(-bin), by = "term")

write_csv(res, file.path(OUT, paste0(VAR, "_", CUT, "_", SPEC, ".csv")))
print(filter(res, window == COMB) |> select(age, term, summary, est, se, p), n = Inf)
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
