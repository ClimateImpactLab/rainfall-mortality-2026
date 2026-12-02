#========================================================================================#
#' Step 5, model 0: OLS with additive interactions between drought and the 5 concept ranks,
#' by age (the full sample; no cross-fitting).
#'
#' Outcome m = deaths per 100,000; feols, weighted by population; same controls and FE as
#' the main spec (no lead; D at t and t-1; temp; precip poly at t, t-1; FE admin x age,
#' country x year x age, ADM1 x year x age); SEs clustered by ADM1.
#' Drought terms: sum_l [beta_al + sum_k gamma_akl (r_ik - 1/2)] D_il, every term by age a.
#' r_ik: the step-4 concept ranks over all units (poor, rural, farming, unirrigated, hot).
#' Reported per age: gamma_ak averaged over t and t-1, in % (100 x / mean rate of age a);
#' the effect at the median unit; within R2, also for the model with no interaction.
#'
#' Output: SCRATCH/step5/ols/full.csv
#' Run: sbatch 2_analysis/index/slurm/51_model0.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)


PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
OUT <- file.path(SCRATCH, "step5", "ols")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
WHEN <- c(t = "", `t-1` = "_lag1")
POLY <- as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0))
FE <- "admin_code^agegroup + iso^year^agegroup + fe_adm1^year^agegroup"
SPECS <- list(full = c("poor", "rural", "farming", "unirrigated", "hot"))   # the 5 concepts

# ---------------------------------------------------------------------------
# Data: unit ranks (over all units) and the panel, deaths per 100k
# ---------------------------------------------------------------------------
t0 <- Sys.time()
ranks <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |>
  filter(cut == "all") |>
  transmute(admin_code, poor = c_poor, rural = c_rural, farming = c_farming, hot = c_hot,
            unirrigated = c_unirrigated)
panel <- readRDS(PANEL_FILE) |>
  filter(if_all(all_of(c(paste0("spi12_dry", WHEN), POLY, "tavg_1", "tavg_2")), \(x) !is.na(x)),
         !is.na(deaths), population > 0) |>
  inner_join(ranks, by = "admin_code") |>
  mutate(m = 1e5 * deaths / population, agegroup = as.character(agegroup))
# D x (r_k - 1/2) for every rank and lag
for (k in SPECS$full) for (w in WHEN) {
  panel[[paste0("D_", k, w)]] <- panel[[paste0("spi12_dry", w)]] * (panel[[k]] - 0.5)
}
# population-weighted mean death rate by age: converts rate effects to %
mbar_tab <- panel |> group_by(agegroup) |> summarise(mbar = weighted.mean(m, population))
mbar <- setNames(mbar_tab$mbar, mbar_tab$agegroup)
message(nrow(panel), " rows, ", n_distinct(panel$admin_code), " units; mean rates ",
        paste(names(mbar), round(mbar, 1), collapse = ", "), " (", round(difftime(Sys.time(), t0, units = "secs")), "s)")

CONTROLS <- paste0("i(agegroup, ", c("tavg_1", "tavg_2", POLY), ")")
ols <- function(drought, data) {
  f <- as.formula(paste("m ~", paste(c(CONTROLS, drought), collapse = " + "), "|", FE))
  feols(f, data = data, weights = ~population, cluster = ~adm1_code, notes = FALSE)
}
learn_terms <- function(ks) c(paste0("i(agegroup, spi12_dry", WHEN, ")"),
                              as.vector(outer(ks, WHEN, \(k, w) paste0("i(agegroup, D_", k, w, ")"))))
# Average over t and t-1 of the coefs named <prefix><lag>, with its SE (rate units)
avg_coef <- function(fm, prefix) {
  nm <- paste0(prefix, WHEN)
  b <- coef(fm); V <- vcov(fm)
  if (!all(nm %in% names(b))) return(c(est = NA, se = NA))
  a <- setNames(rep(0, length(b)), names(b)); a[nm] <- 1 / length(nm)
  c(est = sum(a * b), se = sqrt(as.numeric(t(a) %*% V %*% a)))
}

# ---------------------------------------------------------------------------
# Fit: no interaction, then the 5 concepts
# ---------------------------------------------------------------------------
K <- SPECS$full
base <- ols(paste0("i(agegroup, spi12_dry", WHEN, ")"), panel)
fm <- ols(learn_terms(K), panel)
rows <- list(tibble(spec = "none", agegroup = names(AGES), term = "wr2", est = unname(r2(base, "wr2")), se = NA),
             tibble(spec = "full", agegroup = names(AGES), term = "wr2", est = unname(r2(fm, "wr2")), se = NA))
for (a in names(AGES)) {
  med <- avg_coef(fm, paste0("agegroup::", a, ":spi12_dry"))
  rows[[length(rows) + 1]] <- tibble(spec = "full", agegroup = a, term = "median_effect", est = med["est"], se = med["se"])
  for (k in K) {
    g <- avg_coef(fm, paste0("agegroup::", a, ":D_", k))
    rows[[length(rows) + 1]] <- tibble(spec = "full", agegroup = a, term = k, est = g["est"], se = g["se"])
  }
}
full <- bind_rows(rows) |>
  mutate(age = AGES[agegroup], mbar = mbar[agegroup],
         est_pct = ifelse(term == "wr2", NA, 100 * est / mbar), se_pct = ifelse(term == "wr2", NA, 100 * se / mbar),
         n_obs = nobs(base))
write_csv(full, file.path(OUT, "full.csv"))
print(full, n = Inf, width = Inf)
message("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
