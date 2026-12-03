#========================================================================================#
#' Step 5: choose each age's concepts by cross-validation (Tom, 2026-12-02).
#'
#' Candidates per age (concepts poor, rural, farming, unirrigated, hot; r~ = rank - 1/2), 26 models:
#'   none; one concept (5); two concepts, additive (10); two concepts + their interaction (10).
#' Model, one age at a time (deaths per 100k, population-weighted, controls and FE as model 0):
#'   m = beta_t D_t + beta_t-1 D_t-1 + (D_t + D_t-1) [ sum_k gamma_k r~_k (+ gamma_jk r~_j r~_k) ] + controls + FE
#' CV: 5 folds blocked by ADM1 region, 20 repeats (different fold draws), the same folds for every model.
#'   Metric: population-weighted out-of-fold MSE, % improvement over "none".
#'   SEs from the fold-level paired differences: sqrt(5) x sd over the 5 folds, averaged over repeats.
#'   Choice (a) best mean gain; (b) 1-SE rule: the simplest model (fewest terms) whose gain is within
#'   1 SE (of its paired difference with the best) of the best.
#' Fast: residualise once per age on FE (fixest::demean) and controls (weighted QR), as in 57_lasso.R;
#'   per-ADM1 cross-products of the 17 regressors, so each fold x model is a solve of at most 5 x 5.
#'   With unit FE and ADM1-blocked folds, a held-out unit's FE can only come from its own data, so
#'   partialling out on the full sample changes only the (shared) control coefficients.
#' Then: full-sample feols of each age's chosen models (both rules), gammas in % (100 x / mean rate).
#'
#' Outputs (SCRATCH/step5/cv_subsets/): cv_reps.csv, cv_summary.csv, chosen_coefs.csv,
#'   chosen_<age>_<rule>.rds (avg drought coef + gammas and their vcov, %, for the effect plots)
#' Run: sbatch 2_analysis/index/slurm/52_cv_concepts.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)
set.seed(20261202)

PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
OUT <- file.path(SCRATCH, "step5", "cv_subsets")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
WHEN <- c(t = "", `t-1` = "_lag1")
POLY <- as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0))
CONTROLS <- c("tavg_1", "tavg_2", POLY)
K <- c("poor", "rural", "farming", "unirrigated", "hot")
N_FOLDS <- 5; N_REP <- 20

# ---------------------------------------------------------------------------
# Candidate models: name, type, the concept terms used (columns of X besides D_t, D_l)
# ---------------------------------------------------------------------------
PAIRS <- combn(K, 2, simplify = FALSE)
cand <- c(list(list(name = "none", type = "none", terms = character())),
          map(K, \(k) list(name = k, type = "one concept", terms = paste0("L_", k))),
          map(PAIRS, \(p) list(name = paste(p, collapse = " + "), type = "two, additive",
                               terms = paste0("L_", p))),
          map(PAIRS, \(p) list(name = paste(p, collapse = " * "), type = "two + interaction",
                               terms = c(paste0("L_", p), paste0("P_", p[1], "_", p[2])))))
names(cand) <- map_chr(cand, "name")
message(length(cand), " candidate models")

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
t0 <- Sys.time()
ranks <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == "all") |>
  transmute(admin_code, poor = c_poor, rural = c_rural, farming = c_farming,
            unirrigated = c_unirrigated, hot = c_hot)
panel <- readRDS(PANEL_FILE) |>
  filter(if_all(all_of(c(paste0("spi12_dry", WHEN), CONTROLS)), \(x) !is.na(x)),
         !is.na(deaths), population > 0) |>
  inner_join(ranks, by = "admin_code") |>
  mutate(m = 1e5 * deaths / population, agegroup = as.character(agegroup),
         Dsum = spi12_dry + spi12_dry_lag1)
for (v in CONTROLS) panel[[v]] <- panel[[v]] / sd(panel[[v]])   # conditioning only (as 21_pooled_regression.R)
for (k in K) panel[[paste0("L_", k)]] <- panel$Dsum * (panel[[k]] - 0.5)
for (p in PAIRS) panel[[paste0("P_", p[1], "_", p[2])]] <- panel$Dsum * (panel[[p[1]]] - 0.5) * (panel[[p[2]]] - 0.5)
XCOL <- c("D_t", "D_l", paste0("L_", K), map_chr(PAIRS, \(p) paste0("P_", p[1], "_", p[2])))
message(nrow(panel), " rows (", round(difftime(Sys.time(), t0, units = "secs")), "s)")

resid_on <- function(Y, C, w) { sw <- sqrt(w); (qr.resid(qr(C * sw), Y * sw)) / sw }

reps <- list(); summ <- list(); coefs <- list()
for (a in names(AGES)) {
  ta <- Sys.time()
  d <- filter(panel, agegroup == a)
  w <- d$population
  M <- cbind(m = d$m, D_t = d$spi12_dry, D_l = d$spi12_dry_lag1, as.matrix(d[CONTROLS]),
             as.matrix(d[setdiff(XCOL, c("D_t", "D_l"))]))
  Md <- demean(M, f = data.frame(u = d$admin_code, cy = paste(d$iso, d$year), sy = paste(d$fe_adm1, d$year)),
               weights = w)
  R <- resid_on(Md[, c("m", XCOL)], Md[, CONTROLS], w)
  rm(M, Md); invisible(gc())

  # Per-ADM1 sufficient statistics: G = sum w x x', g = sum w x y, yy = sum w y^2
  cl <- factor(d$adm1_code); n_cl <- nlevels(cl)
  X <- R[, XCOL]; y <- R[, "m"]
  Gc <- array(0, c(n_cl, length(XCOL), length(XCOL)), dimnames = list(NULL, XCOL, XCOL))
  for (j in XCOL) for (k in XCOL) Gc[, j, k] <- rowsum(w * X[, j] * X[, k], cl, reorder = TRUE)[, 1]
  gc_ <- sapply(XCOL, \(j) rowsum(w * X[, j] * y, cl, reorder = TRUE)[, 1])
  yyc <- rowsum(w * y^2, cl, reorder = TRUE)[, 1]
  message(AGES[[a]], ": ", nrow(d), " rows, ", n_cl, " ADM1 regions; residualised in ",
          round(difftime(Sys.time(), ta, units = "mins"), 1), " min")

  # CV: SSE per (repeat, fold, model)
  sse <- array(NA_real_, c(N_REP, N_FOLDS, length(cand)), dimnames = list(NULL, NULL, names(cand)))
  Gall <- apply(Gc, c(2, 3), sum); gall <- colSums(gc_)
  for (r in seq_len(N_REP)) {
    fold <- sample(rep_len(seq_len(N_FOLDS), n_cl))
    for (f in seq_len(N_FOLDS)) {
      idx <- fold == f
      Gf <- apply(Gc[idx, , , drop = FALSE], c(2, 3), sum); gf <- colSums(gc_[idx, , drop = FALSE]); yyf <- sum(yyc[idx])
      Gt <- Gall - Gf; gt <- gall - gf
      for (m in seq_along(cand)) {
        J <- c("D_t", "D_l", cand[[m]]$terms)
        th <- solve(Gt[J, J], gt[J])
        sse[r, f, m] <- yyf - 2 * sum(th * gf[J]) + as.numeric(t(th) %*% Gf[J, J] %*% th)
      }
    }
  }
  tot <- apply(sse, c(1, 3), sum)                       # repeat x model
  gmat <- 100 * (tot[, "none"] - tot) / tot[, "none"]   # % improvement over none, per repeat
  # SE of a paired difference (model vs ref), in % of the none SSE: sqrt(5) x sd over folds, mean over repeats
  se_vs <- function(m, ref) mean(sapply(seq_len(N_REP), \(r) sqrt(N_FOLDS) * sd(100 * (sse[r, , ref] - sse[r, , m]) / tot[r, "none"])))
  best <- names(cand)[which.max(colMeans(gmat))]
  first <- table(factor(names(cand)[apply(gmat, 1, which.max)], names(cand))) / N_REP
  s <- tibble(age = AGES[[a]], model = names(cand), type = map_chr(cand, "type"),
              n_terms = map_int(cand, \(x) length(x$terms)),
              gain = colMeans(gmat), gain_sd_reps = apply(gmat, 2, sd),
              se_vs_none = map_dbl(names(cand), \(m) if (m == "none") 0 else se_vs(m, "none")),
              se_vs_best = map_dbl(names(cand), \(m) if (m == best) 0 else se_vs(m, best)),
              share_first = as.numeric(first[names(cand)]))
  gbest <- max(s$gain)
  pick_1se <- s |> filter(gain >= gbest - se_vs_best) |> arrange(n_terms, desc(gain)) |> slice(1) |> pull(model)
  s <- mutate(s, chosen_best = model == best, chosen_1se = model == pick_1se)
  summ[[a]] <- s
  reps[[a]] <- as_tibble(gmat) |> mutate(rep = row_number()) |>
    pivot_longer(-rep, names_to = "model", values_to = "gain") |> mutate(age = AGES[[a]])
  message(AGES[[a]], ": best = ", best, " (", round(gbest, 3), "%), 1-SE = ", pick_1se,
          " (", round(difftime(Sys.time(), ta, units = "mins"), 1), " min)")

  # Full-sample feols of the chosen models
  mbar <- weighted.mean(d$m, w)
  for (rule in c("best", "1se")) {
    mod <- cand[[if (rule == "best") best else pick_1se]]
    rhs <- c(CONTROLS, "spi12_dry", "spi12_dry_lag1", mod$terms)
    fm <- feols(as.formula(paste("m ~", paste(rhs, collapse = " + "), "| admin_code + iso^year + fe_adm1^year")),
                data = d, weights = ~population, cluster = ~adm1_code, notes = FALSE)
    b <- coef(fm); V <- vcov(fm)
    # avg drought effect at the median unit = (beta_t + beta_t-1) / 2; gammas apply to both years, so
    # the average-of-t-and-t-1 effect is (beta_t + beta_t-1)/2 + sum gamma r~ (same units as model 0)
    nm <- c("spi12_dry", "spi12_dry_lag1", mod$terms)
    A <- matrix(0, 1 + length(mod$terms), length(b), dimnames = list(c("D", mod$terms), names(b)))
    A["D", c("spi12_dry", "spi12_dry_lag1")] <- 0.5
    for (tm in mod$terms) A[tm, tm] <- 1
    bb <- 100 * as.vector(A %*% b) / mbar; names(bb) <- rownames(A)
    VV <- 1e4 * A %*% V %*% t(A) / mbar^2
    saveRDS(list(age = AGES[[a]], rule = rule, model = mod$name, terms = mod$terms, b = bb, V = VV, mbar = mbar,
                 wr2 = r2(fm, "wr2"), n_obs = nobs(fm)),
            file.path(OUT, paste0("chosen_", AGES[[a]], "_", rule, ".rds")))
    coefs[[paste(a, rule)]] <- tibble(age = AGES[[a]], rule = rule, model = mod$name, term = names(bb),
                                      est = bb, se = sqrt(diag(VV)), p = 2 * pnorm(-abs(bb / sqrt(diag(VV)))),
                                      wr2 = r2(fm, "wr2"), n_obs = nobs(fm), units = n_distinct(d$admin_code))
  }
  rm(d, R, X, Gc); invisible(gc())
}
summ <- bind_rows(summ); reps <- bind_rows(reps); coefs <- bind_rows(coefs)
write_csv(summ, file.path(OUT, "cv_summary.csv"))
write_csv(reps, file.path(OUT, "cv_reps.csv"))
write_csv(coefs, file.path(OUT, "chosen_coefs.csv"))
print(summ |> group_by(age) |> slice_max(gain, n = 6) |> select(age, model, gain, se_vs_none, se_vs_best, share_first, chosen_best, chosen_1se), n = Inf, width = Inf)
print(coefs, n = Inf, width = Inf)
message("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
