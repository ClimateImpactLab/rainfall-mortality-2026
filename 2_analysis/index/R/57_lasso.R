#========================================================================================#
#' Step 5, Model L: which variables and interactions sort the drought effect, by age group?
#' Residualise-then-LASSO on the full sample (cheap version: no cross-fitting; Tom, 2026-12-02).
#'
#' Features (the 5 step-4 concept ranks over all units, as model 0, centred z_k = r_k - 1/2):
#'   pairwise  z_k, z_k^2, z_j z_k                                        (5 + 5 + 10 = 20)
#'   cubic     + z_k^3, z_j^2 z_k (j != k), z_i z_j z_k                    (+ 5 + 20 + 10 = 55)
#' Each enters as Dsum x feature, Dsum = D_t + D_{t-1}: its coefficient shifts the drought effect
#' at t and at t-1 equally, so it is the shift in the AVERAGE effect (our reported window).
#'
#' Per age group a (its own rows):
#'   1. outcome m = deaths per 100k, population weights (as model 0);
#'   2. residualise m, D_t, D_{t-1} and the Dsum x feature terms on the FE (admin, country x year,
#'      ADM1 x year; fixest::demean, weighted) and then on the climate controls (tavg_1, tavg_2,
#'      precip poly at t, t-1; weighted OLS): Frisch-Waugh, so the LASSO never sees FE or controls;
#'   3. weighted LASSO (glmnet), D_t and D_{t-1} unpenalised; lambda by 5-fold CV with folds
#'      blocked by ADM1 region; keep lambda.min and lambda.1se;
#'   4. post-LASSO: feols on the original data with the selected terms (coefficients in %; SEs
#'      clustered by ADM1 are naive after selection), within R2 vs no interaction;
#'   5. learned index S_ai = sum_f gamma_f x_f(i) (extra % per 1 SD drier year), saved per unit;
#'   6. the order in which terms enter the LASSO path (largest lambda at which each is nonzero).
#'
#' --spec=pairwise|cubic. Outputs: SCRATCH/step5/lasso/<spec>_{selected,cv,fit,S,entry}.csv
#' Run: sbatch 2_analysis/index/slurm/54_lasso.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
# This step uses drought's variables (D = spi12_dry, the precip poly as controls): it runs only for
# a hazard whose config sets WEIGHTS_LASSO (drought). run_all.sh and 9_figures.sbatch skip it otherwise.
if (!isTRUE(get0("WEIGHTS_LASSO"))) stop("step runs for drought only (WEIGHTS_LASSO in the hazard config)")
suppressPackageStartupMessages({ library(fixest); library(glmnet) })
setFixest_nthreads(1)

args <- commandArgs(trailingOnly = TRUE)
SPEC <- sub("^--spec=", "", grep("^--spec=", args, value = TRUE))
if (!length(SPEC)) SPEC <- "pairwise"
stopifnot(SPEC %in% c("pairwise", "cubic"))
set.seed(20261202)

PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
OUT <- file.path(SCRATCH, "step5", "lasso")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
WHEN <- c(t = "", `t-1` = "_lag1")
POLY <- as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0))
CONTROLS <- c("tavg_1", "tavg_2", POLY)

# ---------------------------------------------------------------------------
# Unit features: the 4 step-4 concept ranks over all units, centred (same as model 0; Tom,
# 2026-12-02: drop dry and erratic; hot kept). Farming = PC1 of cropland and rainfed, re-ranked.
# ---------------------------------------------------------------------------
t0 <- Sys.time()
units <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == "all")
Z <- tibble(poor = units$c_poor, rural = units$c_rural, farming = units$c_farming,
            unirrig = units$c_unirrigated, hot = units$c_hot) |> mutate(across(everything(), \(x) x - 0.5))
k <- names(Z)
feats <- list()
for (a in k) feats[[a]] <- Z[[a]]
for (a in k) feats[[paste0(a, "^2")]] <- Z[[a]]^2
for (p in combn(k, 2, simplify = FALSE)) feats[[paste(p, collapse = " x ")]] <- Z[[p[1]]] * Z[[p[2]]]
if (SPEC == "cubic") {
  for (a in k) feats[[paste0(a, "^3")]] <- Z[[a]]^3
  for (a in k) for (b in setdiff(k, a)) feats[[paste0(a, "^2 x ", b)]] <- Z[[a]]^2 * Z[[b]]
  for (p in combn(k, 3, simplify = FALSE)) feats[[paste(p, collapse = " x ")]] <- Z[[p[1]]] * Z[[p[2]]] * Z[[p[3]]]
}
X_unit <- as_tibble(feats) |> mutate(admin_code = units$admin_code)
FEAT <- setdiff(names(X_unit), "admin_code")
message(SPEC, ": ", length(FEAT), " features, ", nrow(units), " units")

# ---------------------------------------------------------------------------
# Panel
# ---------------------------------------------------------------------------
panel <- readRDS(PANEL_FILE) |>
  filter(if_all(all_of(c(paste0("spi12_dry", WHEN), CONTROLS)), \(x) !is.na(x)),
         !is.na(deaths), population > 0) |>
  filter(admin_code %in% units$admin_code) |>
  mutate(m = 1e5 * deaths / population, agegroup = as.character(agegroup),
         Dsum = spi12_dry + spi12_dry_lag1)
message(nrow(panel), " rows (", round(difftime(Sys.time(), t0, units = "secs")), "s)")

# Weighted OLS residuals of each column of Y on the columns of C
resid_on <- function(Y, C, w) {
  sw <- sqrt(w)
  qrC <- qr(C * sw)
  (qr.resid(qrC, Y * sw)) / sw
}

selected <- list(); cvtab <- list(); fits <- list(); Sout <- list(); entry <- list()
for (a in names(AGES)) {
  ta <- Sys.time()
  d <- filter(panel, agegroup == a) |> left_join(X_unit, by = "admin_code")
  w <- d$population
  XD <- as.matrix(d[FEAT]) * d$Dsum
  colnames(XD) <- FEAT
  M <- cbind(m = d$m, D_t = d$spi12_dry, D_l = d$spi12_dry_lag1, as.matrix(d[CONTROLS]), XD)
  # 2. residualise on FE (weighted), then on controls
  Md <- demean(M, f = d[, c("admin_code")] |> mutate(cy = paste(d$iso, d$year), sy = paste(d$fe_adm1, d$year)),
               weights = w)
  Cd <- Md[, CONTROLS, drop = FALSE]
  R <- resid_on(Md[, c("m", "D_t", "D_l", FEAT), drop = FALSE], Cd, w)
  message(AGES[a], ": residualised in ", round(difftime(Sys.time(), ta, units = "mins"), 1), " min")

  # 3. LASSO, base drought terms unpenalised, lambda by ADM1-blocked 5-fold CV
  adm1 <- unique(d$adm1_code)
  fold_of <- setNames(sample(rep_len(1:5, length(adm1))), adm1)
  x <- R[, c("D_t", "D_l", FEAT)]
  cv <- cv.glmnet(x, R[, "m"], weights = w, foldid = fold_of[d$adm1_code], alpha = 1,
                  penalty.factor = c(0, 0, rep(1, length(FEAT))), standardize = TRUE, intercept = FALSE)
  cvtab[[a]] <- tibble(age = AGES[a], lambda = cv$lambda, cvm = cv$cvm, cvsd = cv$cvsd, nzero = cv$nzero - 2,
                       lambda_min = cv$lambda.min, lambda_1se = cv$lambda.1se)
  mbar <- weighted.mean(d$m, w)
  # order of entry along the LASSO path: the largest lambda at which each term is non-zero
  # (rank 1 = first term in = the one the data support most, whatever penalty is chosen)
  B <- as.matrix(cv$glmnet.fit$beta)[FEAT, , drop = FALSE]
  entry_lambda <- apply(B != 0, 1, \(nz) if (any(nz)) max(cv$glmnet.fit$lambda[nz]) else 0)
  b_min <- as.matrix(coef(cv, s = "lambda.min"))[FEAT, 1]
  entry[[a]] <- tibble(age = AGES[a], term = FEAT, entry_lambda = entry_lambda,
                       entry_rank = ifelse(entry_lambda > 0, rank(-entry_lambda, ties.method = "min"), NA_integer_),
                       sign_at_min = sign(b_min), lambda_min = cv$lambda.min, lambda_1se = cv$lambda.1se)

  base_fit <- feols(m ~ spi12_dry + spi12_dry_lag1 + tavg_1 + tavg_2 + .[POLY] | admin_code + iso^year + fe_adm1^year,
                    data = d, weights = ~population, cluster = ~adm1_code, notes = FALSE)
  fits[[length(fits) + 1]] <- tibble(age = AGES[a], rule = "none", n_terms = 0, wr2 = unname(r2(base_fit, "wr2")),
                                     n_obs = nobs(base_fit), mbar = mbar)
  for (rule in c("lambda.min", "lambda.1se")) {
    b <- as.matrix(coef(cv, s = rule))[, 1]
    keep <- setdiff(names(b)[b != 0], c("(Intercept)", "D_t", "D_l"))
    message(AGES[a], " ", rule, ": ", length(keep), " terms")
    # 4. post-LASSO refit on the original data
    if (length(keep)) {
      dd <- d
      newn <- paste0("X", seq_along(keep))
      for (j in seq_along(keep)) dd[[newn[j]]] <- XD[, keep[j]]
      f <- as.formula(paste("m ~ spi12_dry + spi12_dry_lag1 + tavg_1 + tavg_2 + .[POLY] +",
                            paste(newn, collapse = " + "), "| admin_code + iso^year + fe_adm1^year"))
      pf <- feols(f, data = dd, weights = ~population, cluster = ~adm1_code, notes = FALSE)
      g <- coef(pf)[newn]; se <- se(pf)[newn]
      selected[[length(selected) + 1]] <- tibble(age = AGES[a], rule = rule, term = keep, lasso = b[keep],
                                                 post = g, post_se = se, post_pct = 100 * g / mbar,
                                                 post_se_pct = 100 * se / mbar)
      fits[[length(fits) + 1]] <- tibble(age = AGES[a], rule = rule, n_terms = length(keep), wr2 = unname(r2(pf, "wr2")),
                                         n_obs = nobs(pf), mbar = mbar)
      # 5. learned index per unit (in %)
      S <- as.matrix(X_unit[keep]) %*% (100 * g / mbar)
      Sout[[length(Sout) + 1]] <- tibble(admin_code = X_unit$admin_code, age = AGES[a], rule = rule, S = as.numeric(S))
    } else {
      fits[[length(fits) + 1]] <- tibble(age = AGES[a], rule = rule, n_terms = 0, wr2 = unname(r2(base_fit, "wr2")),
                                         n_obs = nobs(base_fit), mbar = mbar)
    }
  }
  message(AGES[a], " done in ", round(difftime(Sys.time(), ta, units = "mins"), 1), " min")
}

write_csv(bind_rows(selected), file.path(OUT, paste0(SPEC, "_selected.csv")))
write_csv(bind_rows(cvtab), file.path(OUT, paste0(SPEC, "_cv.csv")))
write_csv(bind_rows(fits), file.path(OUT, paste0(SPEC, "_fit.csv")))
write_csv(bind_rows(Sout), file.path(OUT, paste0(SPEC, "_S.csv")))
write_csv(bind_rows(entry), file.path(OUT, paste0(SPEC, "_entry.csv")))
print(bind_rows(fits))
print(bind_rows(selected) |> filter(rule == "lambda.1se") |> select(age, term, post_pct, post_se_pct) |> arrange(age, desc(abs(post_pct))), n = 60)
message("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
