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

OUT <- file.path(SCRATCH, "step5", "cv_subsets")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
WHEN <- LAGS
CONTROLS <- c(TEMPS, as.vector(outer(LAGGED_CONTROLS, WHEN, paste0)))
BASE <- as.vector(outer(TREAT, WHEN, paste0))     # the treatment at t and t-1 (drought: D_t, D_t-1)
K <- tolower(unique(VARS$concept[VARS$var %in% STEP4_VARS]))   # the step-4 concepts
N_FOLDS <- 5; N_REP <- 20
# A concept brings one column per treatment column: Tsum_c x r~_k (drought: one, Dsum x r~_k)
Lcols <- function(k) paste0("L_", TREAT, "_", k)
Pcols <- function(p) paste0("P_", TREAT, "_", p[1], "_", p[2])

# ---------------------------------------------------------------------------
# Candidate models: name, type, the concept terms used (columns of X besides D_t, D_l)
# ---------------------------------------------------------------------------
PAIRS <- combn(K, 2, simplify = FALSE)
cand <- c(list(list(name = "none", type = "none", terms = character())),
          map(K, \(k) list(name = k, type = "one concept", terms = Lcols(k))),
          map(PAIRS, \(p) list(name = paste(p, collapse = " + "), type = "two, additive",
                               terms = c(Lcols(p[1]), Lcols(p[2])))),
          map(PAIRS, \(p) list(name = paste(p, collapse = " * "), type = "two + interaction",
                               terms = c(Lcols(p[1]), Lcols(p[2]), Pcols(p)))))
names(cand) <- map_chr(cand, "name")
message(length(cand), " candidate models")

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
t0 <- Sys.time()
ranks <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == "all") |>
  select(admin_code, all_of(paste0("c_", K))) |>
  rename_with(\(x) sub("^c_", "", x), -admin_code)
panel <- load_panel(WHEN) |>
  filter(!is.na(deaths), population > 0) |>
  inner_join(ranks, by = "admin_code") |>
  mutate(m = 1e5 * deaths / population, agegroup = as.character(agegroup))
for (v in CONTROLS) panel[[v]] <- panel[[v]] / sd(panel[[v]])   # conditioning only (as 21_pooled_regression.R)
st <- standardise_treat(panel); panel <- st$panel
for (cc in TREAT) {
  Tsum <- panel[[cc]] + panel[[paste0(cc, "_lag1")]]
  for (k in K) panel[[paste0("L_", cc, "_", k)]] <- Tsum * (panel[[k]] - 0.5)
  for (p in PAIRS) panel[[paste0("P_", cc, "_", p[1], "_", p[2])]] <- Tsum * (panel[[p[1]]] - 0.5) * (panel[[p[2]]] - 0.5)
}
XCOL <- c(BASE, unlist(map(K, Lcols)), unlist(map(PAIRS, Pcols)))
message(nrow(panel), " rows (", round(difftime(Sys.time(), t0, units = "secs")), "s)")

resid_on <- function(Y, C, w) { sw <- sqrt(w); (qr.resid(qr(C * sw), Y * sw)) / sw }

reps <- list(); summ <- list(); coefs <- list()
for (a in names(AGES)) {
  ta <- Sys.time()
  d <- filter(panel, agegroup == a)
  w <- d$population
  M <- cbind(m = d$m, as.matrix(d[BASE]), as.matrix(d[CONTROLS]), as.matrix(d[setdiff(XCOL, BASE)]))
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
        J <- c(BASE, cand[[m]]$terms)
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
              n_terms = map_int(cand, \(x) length(x$terms) %/% length(TREAT)),   # concept terms, not columns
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
    rhs <- c(CONTROLS, BASE, mod$terms)
    fm <- feols(as.formula(paste("m ~", paste(rhs, collapse = " + "), "| admin_code + iso^year + fe_adm1^year")),
                data = d, weights = ~population, cluster = ~adm1_code, notes = FALSE)
    b <- coef(fm); V <- vcov(fm)
    # Per summary: the effect at the median unit = the treatment combined over t and t-1
    # (avg: (beta_t + beta_t-1)/2; sum: beta_t + beta_t-1); each concept term (gamma on Tsum, so it
    # applies to both years: weight 1 for avg, 2 for sum), in % (100 x / mean rate)
    gw <- if (LAG_COMBINE == "avg") 1 else 2
    groups <- unique(sub(paste0("^(L|P)_(", paste(TREAT, collapse = "|"), ")_"), "\\1_", mod$terms))   # L_<k>, P_<k1>_<k2>
    per_s <- map(names(SUMMARIES), \(sn) {
      wv <- unname(SUMMARIES[[sn]]) / unname(st$sd)
      A <- matrix(0, 1 + length(groups), length(b), dimnames = list(c("D", groups), names(b)))
      A["D", BASE] <- rep(wv, length(WHEN)) * (if (LAG_COMBINE == "avg") 1 / length(WHEN) else 1)
      for (g in groups) A[g, paste0(sub("_.*", "", g), "_", TREAT, sub("^(L|P)", "", g))] <- gw * wv
      bb <- 100 * as.vector(A %*% b) / mbar; names(bb) <- rownames(A)
      list(b = bb, V = 1e4 * A %*% V %*% t(A) / mbar^2)
    }) |> set_names(names(SUMMARIES))
    saveRDS(list(age = AGES[[a]], rule = rule, model = mod$name, terms = groups,
                 b = per_s[[HEADLINE]]$b, V = per_s[[HEADLINE]]$V, summaries = per_s, mbar = mbar,
                 wr2 = r2(fm, "wr2"), n_obs = nobs(fm)),
            file.path(OUT, paste0("chosen_", AGES[[a]], "_", rule, ".rds")))
    coefs[[paste(a, rule)]] <- imap(per_s, \(x, sn) tibble(age = AGES[[a]], rule = rule, model = mod$name, term = names(x$b), summary = sn,
                                      est = x$b, se = sqrt(diag(x$V)), p = 2 * pnorm(-abs(x$b / sqrt(diag(x$V)))),
                                      wr2 = r2(fm, "wr2"), n_obs = nobs(fm), units = n_distinct(d$admin_code))) |> bind_rows()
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
