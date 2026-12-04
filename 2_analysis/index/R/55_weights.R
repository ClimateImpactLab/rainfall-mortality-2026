#========================================================================================#
#' Step 5: choose the weights of the index from the data, by age group (Tom, 2026-12-02)
#'
#' Index over the 5 step-4 concept ranks c_k (poor, rural, farming, unirrigated, hot; over all units):
#'   CES / power mean   S = (sum_k w_k c_k^rho)^(1/rho), w >= 0, sum w = 1
#'                      rho = 1 additive, rho -> 0 geometric (bundle), rho -> -inf min (weakest
#'                      link), rho > 1 towards max
#'   Ridge to equal     gamma_k = gamma0 / K + delta_k, penalty on delta (columns standardised),
#'                      lambda by 5-fold CV with folds blocked by ADM1; lambda = 0 is the free
#'                      additive OLS (model 0 with one common lag), lambda -> inf equal weights
#' Model, per age (its own rows), OLS on deaths per 100k with population weights (as model 0):
#'   m = beta_t D_t + beta_l D_{t-1} + gamma * (D_t + D_{t-1}) * S + controls + FE
#' Everything is residualised once on the FE (admin, country x year, ADM1 x year) and the climate
#' controls (Frisch-Waugh), then reduced to per-ADM1 sufficient statistics, so every grid point,
#' bootstrap rep (B = 200, ADM1 clusters; for the CES choice) and CV fold is a 3 x 3 (or 8 x 8) solve.
#' Fit = within R2 gain over no heterogeneity term (share of the FE-demeaned outcome variance).
#'
#' --task=0,1,2 (age 0-4, 5-64, 65+). Outputs SCRATCH/step5/weights/<age>_{ces,ces_boot,ridge,compare}.csv
#' Run: sbatch 2_analysis/index/slurm/53_weights.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
# This step uses drought's variables (D = spi12_dry, the precip poly as controls): it runs only for
# a hazard whose config sets WEIGHTS_LASSO (drought). run_all.sh and 9_figures.sbatch skip it otherwise.
if (!isTRUE(get0("WEIGHTS_LASSO"))) stop("step runs for drought only (WEIGHTS_LASSO in the hazard config)")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

args <- commandArgs(trailingOnly = TRUE)
task <- as.integer(sub("^--task=", "", grep("^--task=", args, value = TRUE)))
if (!length(task)) task <- 0L
AGE_CODE <- c("1", "2", "3")[task + 1]; AGE <- c("0-4", "5-64", "65+")[task + 1]
set.seed(100 + task)
B <- 200
RHO <- c(-8, -2, -1, -0.5, 0, 0.5, 2, 4)        # rho = 1 done separately on a finer grid
STEP_FINE <- 0.05; STEP_CES <- 0.1

PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
OUT <- file.path(SCRATCH, "step5", "weights")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
WHEN <- c("", "_lag1")
POLY <- as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0))
CONTROLS <- c("tavg_1", "tavg_2", POLY)
CON <- c("poor", "rural", "farming", "unirrigated", "hot")   # hot kept (Tom, 2026-12-02)
K <- length(CON)

# ---------------------------------------------------------------------------
# Data and residualisation
# ---------------------------------------------------------------------------
t0 <- Sys.time()
ranks <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == "all") |>
  transmute(admin_code, country_group, poor = c_poor, rural = c_rural, farming = c_farming, unirrigated = c_unirrigated, hot = c_hot,
            pca = NA_real_)
d <- readRDS(PANEL_FILE) |>
  filter(agegroup == AGE_CODE,
         if_all(all_of(c(paste0("spi12_dry", WHEN), CONTROLS)), \(x) !is.na(x)),
         !is.na(deaths), population > 0, admin_code %in% ranks$admin_code) |>
  mutate(m = 1e5 * deaths / population, Dsum = spi12_dry + spi12_dry_lag1)
w <- d$population
mbar <- weighted.mean(d$m, w)
ui <- match(d$admin_code, ranks$admin_code)
CU <- as.matrix(ranks[CON])                         # unit x 4 concept ranks
fe <- data.frame(a = d$admin_code, cy = paste(d$iso, d$year), sy = paste(d$fe_adm1, d$year))
cl <- d$adm1_code
message(AGE, ": ", nrow(d), " rows, ", length(unique(cl)), " ADM1 clusters")

dm <- function(M) demean(as.matrix(M), f = fe, weights = w)
base_cols <- cbind(m = d$m, D_t = d$spi12_dry, D_l = d$spi12_dry_lag1, d[CONTROLS])
Md <- dm(base_cols)
sst <- sum(w * Md[, "m"]^2)                          # FE-demeaned outcome variance (weighted)
qrC <- qr(Md[, CONTROLS] * sqrt(w))
rc <- function(X) qr.resid(qrC, as.matrix(X) * sqrt(w)) / sqrt(w)   # partial out controls
R0 <- rc(Md[, c("m", "D_t", "D_l")])
X4 <- rc(dm(d$Dsum * CU[ui, ]))                      # Dsum x c_k, residualised (linear building blocks)
colnames(X4) <- CON
message("residualised (", round(difftime(Sys.time(), t0, units = "mins"), 1), " min)")

# ---------------------------------------------------------------------------
# Sufficient statistics by ADM1 cluster, and the fit of one candidate column
# ---------------------------------------------------------------------------
y <- R0[, "m"]; Dt <- R0[, "D_t"]; Dl <- R0[, "D_l"]
csum <- function(v) rowsum(v, cl, reorder = TRUE)
base_stats <- cbind(yy = w * y * y, ty = w * Dt * y, ly = w * Dl * y, tt = w * Dt * Dt, tl = w * Dt * Dl, ll = w * Dl * Dl)
BS <- csum(base_stats)                               # clusters x 6
col_stats <- function(X) list(xx = csum(w * X * X), xy = csum(w * X * y), xt = csum(w * X * Dt), xl = csum(w * X * Dl))
ssr_base <- function(b) { M <- matrix(c(b["tt"], b["tl"], b["tl"], b["ll"]), 2); v <- c(b["ty"], b["ly"]); b["yy"] - sum(v * solve(M, v)) }
# gain for each column, given cluster weights cw (bootstrap multiplicities)
gains <- function(S, cw = rep(1, nrow(BS))) {
  b <- colSums(BS * cw); base <- ssr_base(b)
  xx <- colSums(S$xx * cw); xy <- colSums(S$xy * cw); xt <- colSums(S$xt * cw); xl <- colSums(S$xl * cw)
  vapply(seq_along(xx), \(j) {
    M <- matrix(c(b["tt"], b["tl"], xt[j], b["tl"], b["ll"], xl[j], xt[j], xl[j], xx[j]), 3)
    v <- c(b["ty"], b["ly"], xy[j])
    ok <- tryCatch(solve(M, v), error = \(e) NULL)
    if (is.null(ok)) NA_real_ else (base - (b["yy"] - sum(v * ok)))
  }, numeric(1)) / sst
}
# slope (rate units) on the candidate column, full sample
slope <- function(S, j) {
  b <- colSums(BS); M <- matrix(c(b["tt"], b["tl"], sum(S$xt[, j]), b["tl"], b["ll"], sum(S$xl[, j]),
                                  sum(S$xt[, j]), sum(S$xl[, j]), sum(S$xx[, j])), 3)
  solve(M, c(b["ty"], b["ly"], sum(S$xy[, j])))[3]
}
simplex <- function(step) {
  g <- seq(0, 1, by = step)
  W <- as.matrix(do.call(expand.grid, rep(list(g), K - 1))); W <- W[rowSums(W) <= 1 + 1e-9, , drop = FALSE]
  W <- cbind(W, 1 - rowSums(W)); W[abs(W) < 1e-9] <- 0
  colnames(W) <- CON; W
}
clusters <- rownames(BS)
# Linear candidates X4 %*% w without building them: per-cluster cross-products of the 4 columns
L4 <- local({
  G <- do.call(cbind, lapply(seq_len(K), \(j) do.call(cbind, lapply(seq_len(K), \(k) csum(w * X4[, j] * X4[, k])))))   # clusters x 16
  list(G = G, vy = csum(w * X4 * y), vt = csum(w * X4 * Dt), vl = csum(w * X4 * Dl))
})
lin_stats <- function(Wm) {
  Wm <- as.matrix(Wm)
  WW <- do.call(cbind, lapply(seq_len(K), \(j) do.call(cbind, lapply(seq_len(K), \(k) Wm[, j] * Wm[, k]))))           # cand x 16
  list(xx = L4$G %*% t(WW), xy = L4$vy %*% t(Wm), xt = L4$vt %*% t(Wm), xl = L4$vl %*% t(Wm))
}
# Non-linear candidates: residualise in chunks of columns to keep memory low
chunk_stats <- function(Su, size = 40) {
  parts <- split(seq_len(ncol(Su)), ceiling(seq_len(ncol(Su)) / size))
  st <- lapply(parts, \(ix) { Xr <- rc(dm(d$Dsum * Su[ui, ix, drop = FALSE])); r <- col_stats(Xr); rm(Xr); invisible(gc()); r })
  list(xx = do.call(cbind, lapply(st, `[[`, "xx")), xy = do.call(cbind, lapply(st, `[[`, "xy")),
       xt = do.call(cbind, lapply(st, `[[`, "xt")), xl = do.call(cbind, lapply(st, `[[`, "xl")))
}
boot_w <- replicate(B, tabulate(match(sample(clusters, replace = TRUE), clusters), nbins = length(clusters)))

# ---------------------------------------------------------------------------
# 1. Linear (rho = 1) on the fine simplex: candidate = X4 %*% w
# ---------------------------------------------------------------------------
W1 <- simplex(STEP_FINE)
S1 <- lin_stats(W1)
g1 <- gains(S1)
best1 <- which.max(g1)
message("linear simplex: best w ", paste(round(W1[best1, ], 2), collapse = ", "), " (", round(difftime(Sys.time(), t0, units = "mins"), 1), " min)")

# ---------------------------------------------------------------------------
# 2. CES for rho != 1 on the coarser simplex (each candidate residualised once)
# ---------------------------------------------------------------------------
Wc <- simplex(STEP_CES)
pmean <- function(Wm, rho) {
  if (rho == 0) exp(log(CU) %*% t(Wm)) else (CU^rho %*% t(Wm))^(1 / rho)
}
ces <- list(); ces_stats <- list()
for (rho in RHO) {
  Su <- pmean(Wc, rho)                              # units x candidates
  st <- chunk_stats(Su)
  ces_stats[[as.character(rho)]] <- st
  ces[[as.character(rho)]] <- as_tibble(Wc) |> mutate(gain = gains(st), rho = rho)
  message("rho ", rho, " done (", round(difftime(Sys.time(), t0, units = "mins"), 1), " min)")
}
S1c <- lin_stats(Wc); ces_stats[["1"]] <- S1c        # rho = 1 on the same coarse grid
ces[["1"]] <- as_tibble(Wc) |> mutate(gain = gains(S1c), rho = 1)
ces_all <- bind_rows(ces)
# bootstrap: best (rho, w) per rep
ces_boot <- map(seq_len(B), \(r) {
  per <- map(names(ces_stats), \(k) { gr <- gains(ces_stats[[k]], boot_w[, r]); j <- which.max(gr); tibble(rho = as.numeric(k), j = j, gain = gr[j]) }) |> bind_rows()
  top <- per[which.max(per$gain), ]
  as_tibble(as.list(Wc[top$j, ])) |> mutate(rep = r, rho = top$rho, gain = top$gain)
}) |> bind_rows()

# ---------------------------------------------------------------------------
# 3. Ridge towards equal weights, lambda by ADM1-blocked 5-fold CV
# ---------------------------------------------------------------------------
sdk <- sqrt(colSums(w * X4^2) / sum(w))
Z <- cbind(D_t = Dt, D_l = Dl, eq = rowMeans(X4), sweep(X4, 2, sdk, "/"))
P <- diag(c(0, 0, 0, rep(1, K)))
fold <- setNames(sample(rep_len(1:5, length(clusters))), clusters)[cl]
gram <- function(idx) list(G = crossprod(Z[idx, ] * sqrt(w[idx])), g = crossprod(Z[idx, ], w[idx] * y[idx]), yy = sum(w[idx] * y[idx]^2))
Gall <- gram(TRUE); Gf <- map(1:5, \(f) gram(fold == f))
lam0 <- sum(diag(Gall$G)[3 + seq_len(K)]) / K
LAMS <- lam0 * 10^seq(-6, 3, by = 0.25)
cv_err <- map_dbl(LAMS, \(l) sum(map_dbl(1:5, \(f) {
  Gt <- Gall$G - Gf[[f]]$G; gt <- Gall$g - Gf[[f]]$g
  th <- solve(Gt + l * P, gt)
  Gf[[f]]$yy - 2 * sum(th * Gf[[f]]$g) + as.numeric(t(th) %*% Gf[[f]]$G %*% th)
})))
ridge_path <- map(seq_along(LAMS), \(i) {
  th <- solve(Gall$G + LAMS[i] * P, Gall$g)
  gam <- th[3] / K + th[3 + seq_len(K)] / sdk         # raw gamma_k
  tibble(lambda = LAMS[i], lambda_rel = LAMS[i] / lam0, cv = cv_err[i], concept = CON, gamma = gam,
         weight = gam / sum(gam))
}) |> bind_rows()
lam_cv <- LAMS[which.min(cv_err)]

# ---------------------------------------------------------------------------
# Comparison of index weightings (fit gain, full sample) and outputs
# ---------------------------------------------------------------------------
pcl <- pc1(as.matrix(ranks[CON]), country_weights(ranks$country_group))$loadings
cmp_w <- rbind(equal = rep(1 / K, K),
               pca_concepts = pcl / sum(pcl),
               best_linear = W1[best1, ],
               ridge_cv = filter(ridge_path, lambda == lam_cv)$weight)
ix <- c(1, 2, 3 + seq_len(K))
ols <- solve(Gall$G[ix, ix], Gall$g[ix])
g_ols <- ols[2 + seq_len(K)] / sdk
cmp_w <- rbind(cmp_w, unconstrained_ols = g_ols / sum(g_ols))
Scmp <- lin_stats(cmp_w)
cmp <- as_tibble(cmp_w, rownames = "scheme") |> mutate(gain = gains(Scmp), rho = 1,
                                                       slope_pct = 100 * map_dbl(seq_len(nrow(cmp_w)), \(j) slope(Scmp, j)) / mbar)
bc <- ces_all[which.max(ces_all$gain), ]
cmp <- bind_rows(cmp, tibble(scheme = "best_ces", poor = bc$poor, rural = bc$rural, farming = bc$farming,
                             unirrigated = bc$unirrigated, hot = bc$hot, gain = bc$gain, rho = bc$rho, slope_pct = NA))
cmp <- mutate(cmp, age = AGE, gain_free_ols = gains(lin_stats(rbind(g_ols / sum(g_ols)))))

write_csv(ces_all |> mutate(age = AGE), file.path(OUT, paste0(AGE, "_ces.csv")))
write_csv(ces_boot |> mutate(age = AGE), file.path(OUT, paste0(AGE, "_ces_boot.csv")))
write_csv(ridge_path |> mutate(age = AGE, lambda_cv = lam_cv), file.path(OUT, paste0(AGE, "_ridge.csv")))
write_csv(cmp, file.path(OUT, paste0(AGE, "_compare.csv")))
print(cmp, width = Inf)
print(ces_all |> group_by(rho) |> slice_max(gain, n = 1) |> ungroup(), width = Inf)
print(table(ces_boot$rho))
message("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
