#========================================================================================#
#' Step 5, model 0: OLS with additive interactions between the hazard's treatment and the step-4
#' concept ranks, by age (the full sample; no cross-fitting).
#'
#' Outcome m = deaths per 100,000; feols, weighted by population; same controls and FE as
#' the main spec (no lead; treatment at t and t-1; the hazard's lagged controls; temp; FE admin x
#' age, country x year x age, ADM1 x year x age); SEs clustered by ADM1.
#' Treatment terms: sum_l sum_c [beta_acl + sum_k gamma_ackl (r_ik - 1/2)] T_icl, every term by age
#' a (c: the treatment columns; drought has one, D).
#' r_ik: the step-4 concept ranks over all units (the concepts of STEP4_VARS; drought: poor,
#' rural, farming, unirrigated, hot).
#' Reported per age, for each SUMMARY of the treatment (column `summary`): gamma_ak combined over
#' t and t-1 (LAG_COMBINE), in % (100 x / mean rate of age a); the effect at the median unit;
#' within R2, also for the model with no interaction.
#'
#' Output: SCRATCH/step5/ols/full.csv
#' Run: sbatch 2_analysis/index/slurm/51_model0.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

OUT <- file.path(SCRATCH, "step5", "ols")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
WHEN <- LAGS
lagged <- function(cols) as.vector(outer(cols, WHEN, paste0))
# The step-4 concepts (lower case, as in indices_step4.rds: c_<concept>)
K <- tolower(unique(VARS$concept[VARS$var %in% STEP4_VARS]))

# ---------------------------------------------------------------------------
# Data: unit ranks (over all units) and the panel, deaths per 100k
# ---------------------------------------------------------------------------
t0 <- Sys.time()
ranks <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |>
  filter(cut == "all") |>
  select(admin_code, all_of(paste0("c_", K))) |>
  rename_with(\(x) sub("^c_", "", x), -admin_code)
panel <- load_panel(WHEN) |>
  filter(!is.na(deaths), population > 0) |>
  inner_join(ranks, by = "admin_code") |>
  mutate(m = 1e5 * deaths / population, agegroup = as.character(agegroup))
st <- standardise_treat(panel)
panel <- st$panel
# T_c x (r_k - 1/2) for every treatment column, rank and lag: column <c>_x_<k><lag>
for (cc in TREAT) for (k in K) for (w in WHEN) {
  panel[[paste0(cc, "_x_", k, w)]] <- panel[[paste0(cc, w)]] * (panel[[k]] - 0.5)
}
# population-weighted mean death rate by age: converts rate effects to %
mbar_tab <- panel |> group_by(agegroup) |> summarise(mbar = weighted.mean(m, population))
mbar <- setNames(mbar_tab$mbar, mbar_tab$agegroup)
message(nrow(panel), " rows, ", n_distinct(panel$admin_code), " units; mean rates ",
        paste(names(mbar), round(mbar, 1), collapse = ", "), " (", round(difftime(Sys.time(), t0, units = "secs")), "s)")

CONTROLS <- paste0("i(agegroup, ", c(TEMPS, lagged(LAGGED_CONTROLS)), ")")
ols <- function(terms, data) {
  f <- as.formula(paste("m ~", paste(c(CONTROLS, terms), collapse = " + "), "|", FE_AGE))
  feols(f, data = data, weights = ~population, cluster = ~adm1_code, notes = FALSE)
}
base_terms <- paste0("i(agegroup, ", lagged(TREAT), ")")
learn_terms <- function(ks) c(base_terms, paste0("i(agegroup, ", lagged(as.vector(outer(TREAT, ks, paste, sep = "_x_"))), ")"))

# ---------------------------------------------------------------------------
# Fit: no interaction, then the concepts
# ---------------------------------------------------------------------------
base <- ols(base_terms, panel)
fm <- ols(learn_terms(K), panel)
b <- coef(fm); V <- vcov(fm)
# the combined window only (as before: t and t-1 combined), in rate units (treat_summary gives x 100)
summ <- function(a, cols) {
  treat_summary(b, V, \(col, lag) paste0("agegroup::", a, ":", col, lag), cols, SUMMARIES,
                windows_for()[COMB], st$sd) |>
    transmute(summary = term, est = est / 100, se = se / 100)
}
rows <- list(tibble(spec = "none", agegroup = names(AGES), term = "wr2", est = unname(r2(base, "wr2")), se = NA),
             tibble(spec = "full", agegroup = names(AGES), term = "wr2", est = unname(r2(fm, "wr2")), se = NA))
for (a in names(AGES)) {
  rows[[length(rows) + 1]] <- summ(a, TREAT) |> mutate(spec = "full", agegroup = a, term = "median_effect")
  for (k in K) rows[[length(rows) + 1]] <- summ(a, paste0(TREAT, "_x_", k)) |> mutate(spec = "full", agegroup = a, term = k)
}
full <- bind_rows(rows) |>
  relocate(spec, agegroup, term, summary) |>
  mutate(age = AGES[agegroup], mbar = mbar[agegroup],
         est_pct = ifelse(term == "wr2", NA, 100 * est / mbar), se_pct = ifelse(term == "wr2", NA, 100 * se / mbar),
         n_obs = nobs(base))
write_csv(full, file.path(OUT, "full.csv"))
print(full, n = Inf, width = Inf)
message("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
