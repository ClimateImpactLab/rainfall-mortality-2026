#!/usr/bin/env Rscript
# ==============================================================================
# 09_era5_vs_chirps_extremes.R
#
# Directly tests how well ERA5-Land (0.1 deg reanalysis) captures precipitation
# extremes relative to CHIRPS v2.0 (0.05 deg satellite + station blend), and
# which product predicts observed Groundsource floods across:
#   1. Exact 183.6M joint admin-days (20 CHIRPS countries, 2000-2025):
#      - 9x9 joint `(ERA5 mm bin x CHIRPS mm bin)` distribution & 2D flood-onset
#        surface (`tab17a_joint_mm_bin_matrix.csv`)
#      - 1981-2010 unit-level extreme thresholds (`p99`, `p99.9`, `RL10`, tail
#        ratios `RL10/p95`) across 19,332 admin units (`tab17b_unit_threshold_comparison.csv`)
#   2. Daily within-(unit x year x month) flood-prediction horse-races on the
#      7,034,058 common active admin-days (`strata_daily`):
#      - Single-ERA5, single-CHIRPS, and joint (`ERA5 + CHIRPS`) conditional
#        Poisson models from 3-day total rain up to `>= 150 mm` and `> RL10`
#        (`tab17c_daily_extreme_horserace.csv`)
#      - Non-parametric 9-bin daily mm curves: single-product vs. joint
#        `i(era5_bin) + i(chirps_bin)` in the same regression (`tab17d_daily_joint_mm_bins.csv`)
#      - Country-by-country daily flood-prediction horse-races across all 20
#        CHIRPS countries (`tab17e_country_daily_horserace.csv`)
#   3. Monthly 20-country common panel (~6.03M unit-months, `unit x mo + ADM1 x ym` FE):
#      - Raw & within-stratum residualised correlation + `+-1d` Jaccard/recall/
#        precision ladder from monthly totals (`P^1`) to `>= 150 mm` & `sum R^3`
#        (`tab17f_tail_correlation_ladder.csv`)
#      - Single & joint (`ERA5 + CHIRPS`) monthly LPM & FE Poisson flood
#        horse-races across thresholds & daily cubics (`tab17g_monthly_20ctry_horserace.csv`)
#   4. Monthly `03_panel_full_rainfall.parquet` 11-ISO common sample (`3,349,700`
#      post-2000 unit-months, exact `temperature_response.pdf` Saturated FE +
#      quartic K=4 temperature lags 0+1 + wind controls):
#      - Joint `Flood ~ ERA5_poly(lag 0+1) + CHIRPS_poly(lag 0+1)` horse-races
#        (K=3, K=4, unweighted LPM, pop-weighted LPM, FE Poisson episodes,
#         active flood days, 2020-24 modern news, and ex-COL/ECU)
#        (`tab17h_temp_panel_joint_poly_curves.csv`,
#         `tab17i_temp_panel_joint_poly_summary.csv`,
#         `tab17j_temp_panel_iso_poly_horserace.csv`)
# ==============================================================================

.adhoc <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a) == 1) dirname(normalizePath(sub("^--file=", "", a))) else normalizePath(getwd())
  while (!file.exists(file.path(d, "_common.R")) && dirname(d) != d) d <- dirname(d)
  d
})
source(file.path(.adhoc, "_common.R"))

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(fixest)
})

N_TH <- max(1L, min(4L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))
data.table::setDTthreads(N_TH)
suppressWarnings(fixest::setFixest_nthreads(N_TH))

cli_args <- commandArgs(trailingOnly = TRUE)
RUN_MODE <- if (any(grepl("^--mode=", cli_args))) sub("^--mode=", "", grep("^--mode=", cli_args, value = TRUE)[1]) else "all"
if (!RUN_MODE %in% c("all", "skip_block1", "monthly_only")) {
  stop("Unsupported --mode=", RUN_MODE, " (expected 'all', 'skip_block1', or 'monthly_only')")
}

dirs <- out_dirs("groundsource_floods")
DIR_DATA <- dirs$data
DIR_TAB  <- dirs$tab

PROC_DIR <- Sys.getenv(
  "GROUNDSOURCE_PROC_DIR",
  unset = "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)
JOINED_UNIT_MON_PARQUET <- file.path(DIR_DATA, "monthly_admin_floods_12iso.parquet")

t0_all <- Sys.time()
log_step <- function(...) {
  el <- round(as.numeric(difftime(Sys.time(), t0_all, units = "secs")), 1)
  message(sprintf("[%6.1fs] %s", el, paste0(...)))
}

CORD_CTRY <- c("COL", "ECU", "CRI")
MM_EDGES  <- c(-Inf, 0.1, 5, 10, 25, 50, 75, 100, 150, Inf)
MM_LABELS <- c("0-0.1", "0.1-5", "5-10", "10-25", "25-50", "50-75", "75-100", "100-150", "150+")
R_GRID    <- seq(0, 200, by = 5)

get_dll <- function(m, ll_null_override = NA_real_) {
  ll <- as.numeric(logLik(m))
  if (is.finite(ll_null_override)) return(ll - ll_null_override)
  if (!is.null(m$ll_null) && is.finite(m$ll_null)) return(ll - as.numeric(m$ll_null))
  pr2 <- tryCatch(as.numeric(fitstat(m, "pr2")[[1]]), error = function(e) NA_real_)
  if (is.finite(pr2) && pr2 < 1) return(ll - ll / (1 - pr2))
  NA_real_
}

ll_pois_fe_null <- function(y, g) {
  dt_g <- data.table(y = as.numeric(y), g = g)
  ag <- dt_g[, .(S = sum(y), n = .N), by = g][S > 0]
  sum(ag$S * log(ag$S / ag$n) - ag$S) - sum(lgamma(dt_g$y[dt_g$y > 1] + 1))
}

ll_pois_uncond_null <- function(y) {
  yv <- as.numeric(y)
  S <- sum(yv); n <- length(yv)
  (S * log(S / n) - S) - sum(lgamma(yv[yv > 1] + 1))
}

wald_f_stat <- function(b_vec, V_mat, nms) {
  nms <- intersect(nms, names(b_vec))
  if (length(nms) == 0L) return(NA_real_)
  b_s <- as.numeric(b_vec[nms])
  V_s <- V_mat[nms, nms, drop = FALSE]
  tryCatch(as.numeric(t(b_s) %*% solve(V_s, b_s)) / length(nms), error = function(e) NA_real_)
}

lincomb_vec <- function(b_vec, V_mat, w_named, scale = 1.0) {
  nms <- names(w_named)
  if (!all(nms %in% names(b_vec))) return(list(est = NA_real_, se = NA_real_, p = NA_real_))
  wv  <- as.numeric(w_named)
  est <- scale * sum(wv * b_vec[nms])
  se  <- scale * sqrt(max(0, as.numeric(t(wv) %*% V_mat[nms, nms, drop = FALSE] %*% wv)))
  p   <- if (se > 0) 2 * pnorm(-abs(est / se)) else NA_real_
  list(est = est, se = se, p = p)
}

eval_poly_curves <- function(b_vec, V_mat, prefix, order_r = 3L, sc_main = 1.0) {
  W_base <- sapply(1:order_r, function(r) ((R_GRID / 100)^r) / 30)
  out_list <- list()
  nm0 <- paste0(prefix, 1:order_r, "_l0")
  nm1 <- paste0(prefix, 1:order_r, "_l1")

  if (all(nm0 %in% names(b_vec))) {
    b0 <- b_vec[nm0]; V0 <- V_mat[nm0, nm0, drop = FALSE]
    e0 <- as.numeric(W_base %*% b0)
    s0 <- sqrt(pmax(rowSums((W_base %*% V0) * W_base), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "lag0", rain_mm = R_GRID, est = sc_main * e0, se = sc_main * s0
    )
  }
  if (all(c(nm0, nm1) %in% names(b_vec))) {
    b1 <- b_vec[nm1]; V1 <- V_mat[nm1, nm1, drop = FALSE]
    e1 <- as.numeric(W_base %*% b1)
    s1 <- sqrt(pmax(rowSums((W_base %*% V1) * W_base), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "lag1", rain_mm = R_GRID, est = sc_main * e1, se = sc_main * s1
    )

    nm01 <- c(nm0, nm1)
    W01  <- cbind(W_base, W_base)
    b01  <- b_vec[nm01]; V01 <- V_mat[nm01, nm01, drop = FALSE]
    e01  <- as.numeric(W01 %*% b01)
    s01  <- sqrt(pmax(rowSums((W01 %*% V01) * W01), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "cum_lag0_1", rain_mm = R_GRID, est = sc_main * e01, se = sc_main * s01
    )
  }
  rbindlist(out_list)
}

# ==============================================================================
# BLOCK 1: Exact 183.6M-Day 9x9 Joint `(ERA5 bin x CHIRPS bin)` Matrix &
#          1981-2010 Unit-Level Threshold Comparison
# ==============================================================================
log_step("--- BLOCK 1: 183.6M-day 9x9 joint mm-bin matrix & unit threshold comparison ---")

units <- as.data.table(read_parquet(file.path(DIR_DATA, "unit_crosswalk_and_traits.parquet")))
cthr <- open_dataset(file.path(PROC_DIR, "chirps_thresholds_by_country")) |>
  collect() |>
  as.data.table()
units <- merge(units, cthr, by = c("climate_country", "region_id"), all.x = TRUE)
rm(cthr); invisible(gc())

if (RUN_MODE == "all") {
# 1A. Unit-level 1981-2010 extreme threshold comparison (ERA5-Land vs CHIRPS)
u_both <- units[is.finite(rl10_mm) & is.finite(chirps_rl10_mm) & is.finite(p99_mm) & is.finite(chirps_p99_mm)]
summ_thr <- function(dt, grp_name) {
  dt[, .(
    climate_country              = grp_name,
    n_units                      = .N,
    med_era5_p95_mm              = median(p95_mm, na.rm = TRUE),
    med_chirps_p95_mm            = median(chirps_p95_mm, na.rm = TRUE),
    med_era5_p99_mm              = median(p99_mm, na.rm = TRUE),
    med_chirps_p99_mm            = median(chirps_p99_mm, na.rm = TRUE),
    med_era5_p999_mm             = median(p999_mm, na.rm = TRUE),
    med_chirps_p999_mm           = median(chirps_p999_mm, na.rm = TRUE),
    med_era5_rl10_mm             = median(rl10_mm, na.rm = TRUE),
    med_chirps_rl10_mm           = median(chirps_rl10_mm, na.rm = TRUE),
    med_ratio_chirps_era5_rl10   = median(chirps_rl10_mm / pmax(rl10_mm, 1e-3), na.rm = TRUE),
    share_chirps_gt_era5_rl10_pct = 100 * mean(chirps_rl10_mm > rl10_mm, na.rm = TRUE),
    med_era5_tail_rl10_p95       = median(rl10_mm / pmax(p95_mm, 1), na.rm = TRUE),
    med_chirps_tail_rl10_p95     = median(chirps_rl10_mm / pmax(chirps_p95_mm, 1), na.rm = TRUE),
    cor_unit_rl10                = if (.N >= 5) cor(rl10_mm, chirps_rl10_mm, use = "complete.obs") else NA_real_
  )]
}
tab17b_ctry <- rbindlist(lapply(sort(unique(u_both$climate_country)), function(cc) {
  summ_thr(u_both[climate_country == cc], cc)
}))
tab17b <- rbindlist(list(
  tab17b_ctry[order(-n_units)],
  summ_thr(u_both[climate_country %in% CORD_CTRY], "CORDILLERA_3"),
  summ_thr(u_both[!climate_country %in% CORD_CTRY], "EX_CORDILLERA_17"),
  summ_thr(u_both, "ALL_20")
), use.names = TRUE)
fwrite(tab17b, file.path(DIR_TAB, "tab17b_unit_threshold_comparison.csv"))
rm(u_both, tab17b_ctry); invisible(gc())

# 1B. Exact 183.6M-day 9x9 joint `(era5_mm_bin x chirps_mm_bin)` matrix & 2D flood onset
bins_comm <- open_dataset(file.path(PROC_DIR, "bin_counts")) |>
  filter(chirps_mm_bin >= 0L) |>
  select(climate_country, period, era5_mm_bin, chirps_mm_bin, n_days, sum_prcp_era5,
         n_episode_main, n_episode_local) |>
  collect() |>
  as.data.table()

agg_joint_bins <- function(dt, sample_lab, period_lab) {
  ag <- dt[, .(
    n_days         = sum(as.numeric(n_days)),
    mean_era5_mm   = sum(as.numeric(sum_prcp_era5)) / sum(as.numeric(n_days)),
    n_ep_main      = sum(as.numeric(n_episode_main)),
    n_ep_local     = sum(as.numeric(n_episode_local))
  ), by = .(era5_mm_bin, chirps_mm_bin)]
  grid <- CJ(era5_mm_bin = 0:8, chirps_mm_bin = 0:8)
  ag <- merge(grid, ag, by = c("era5_mm_bin", "chirps_mm_bin"), all.x = TRUE)
  for (cl in c("n_days", "n_ep_main", "n_ep_local")) ag[is.na(get(cl)), (cl) := 0]
  ag[, `:=`(
    sample             = sample_lab,
    period             = period_lab,
    era5_bin_label     = MM_LABELS[era5_mm_bin + 1L],
    chirps_bin_label   = MM_LABELS[chirps_mm_bin + 1L],
    onset_main_pct     = fifelse(n_days > 0, 100 * n_ep_main / n_days, NA_real_),
    onset_local_pct    = fifelse(n_days > 0, 100 * n_ep_local / n_days, NA_real_)
  )]
  ag[, share_given_chirps_pct := if (sum(n_days) > 0) 100 * n_days / sum(n_days) else rep(NA_real_, .N), by = chirps_mm_bin]
  ag[, share_given_era5_pct   := if (sum(n_days) > 0) 100 * n_days / sum(n_days) else rep(NA_real_, .N), by = era5_mm_bin]
  ag
}

tab17a <- rbindlist(list(
  agg_joint_bins(bins_comm, "All 20 CHIRPS countries", "2000-2025"),
  agg_joint_bins(bins_comm[period == "2020-2025"], "All 20 CHIRPS countries", "2020-2025"),
  agg_joint_bins(bins_comm[climate_country %in% CORD_CTRY], "Tropical Cordillera (COL + ECU + CRI)", "2000-2025"),
  agg_joint_bins(bins_comm[!climate_country %in% CORD_CTRY], "Excl. COL, ECU & CRI", "2000-2025")
), use.names = TRUE)
fwrite(tab17a, file.path(DIR_TAB, "tab17a_joint_mm_bin_matrix.csv"))
rm(bins_comm); invisible(gc())
log_step("Block 1 complete.")
} else {
  log_step("Skipping Block 1 (--mode=", RUN_MODE, "); using existing tab17a & tab17b.")
}

# ==============================================================================
# BLOCK 2: Daily Flood-Prediction Horse-Races (`strata_daily`, 7.03M active days)
# ==============================================================================
if (RUN_MODE != "monthly_only") {
log_step("--- BLOCK 2: Daily within-(unit x year x month) flood horse-races ---")

sd_act <- open_dataset(file.path(PROC_DIR, "strata_daily")) |>
  filter(is_active_stratum == 1L & !is.na(prcp_era5) & !is.na(prcp_chirps) &
           !is.na(prcp_era5_3d) & !is.na(prcp_chirps_3d)) |>
  select(
    climate_country, region_id, year, month,
    episode_main, episode_local,
    prcp_era5, prcp_era5_3d, prcp_chirps, prcp_chirps_3d
  ) |>
  collect() |>
  as.data.table()

u_thr <- units[, .(
  climate_country, region_id, cluster_int,
  e_p95  = pmax(p95_mm, 10),         c_p95  = pmax(chirps_p95_mm, 10),
  e_p99  = pmax(p99_mm, 20),         c_p99  = pmax(chirps_p99_mm, 20),
  e_p999 = pmax(p999_mm, 20),        c_p999 = pmax(chirps_p999_mm, 20),
  e_rl10 = pmax(rl10_mm, p999_mm, 20), c_rl10 = pmax(chirps_rl10_mm, chirps_p999_mm, 20)
)]
sd_act <- merge(sd_act, u_thr, by = c("climate_country", "region_id"), all.x = TRUE)
sd_act[is.na(cluster_int), cluster_int := .GRP, by = climate_country]
sd_act[, unit_ym := .GRP, by = .(climate_country, region_id, year, month)]
sd_act[, sum_ep_uym := sum(episode_main), by = unit_ym]
sd_act <- sd_act[sum_ep_uym > 0L][, sum_ep_uym := NULL]
sd_act[, unit_ym := .GRP, by = unit_ym]
invisible(gc())

ll_fe_all20 <- ll_pois_fe_null(sd_act$episode_main, sd_act$unit_ym)
ll_u0_all20 <- ll_pois_uncond_null(sd_act$episode_main)
ll_fe_ex17  <- ll_pois_fe_null(sd_act[!climate_country %in% CORD_CTRY, episode_main],
                               sd_act[!climate_country %in% CORD_CTRY, unit_ym])
ll_u0_ex17  <- ll_pois_uncond_null(sd_act[!climate_country %in% CORD_CTRY, episode_main])

log_step("Loaded episode_main-active daily strata: N = ", format(nrow(sd_act), big.mark = ","),
         " across ", uniqueN(sd_act$climate_country), " countries.")

run_daily_pair <- function(dt, e_expr, c_expr, spec_id, spec_label, tier_ord, sample_lab) {
  ev_vec <- as.numeric(eval(e_expr, envir = dt))
  cv_vec <- as.numeric(eval(c_expr, envir = dt))
  ok <- is.finite(ev_vec) & is.finite(cv_vec)
  d <- data.table(
    episode_main = dt$episode_main[ok],
    unit_ym      = dt$unit_ym[ok],
    cluster_int  = dt$cluster_int[ok],
    ev           = ev_vec[ok],
    cv           = cv_vec[ok]
  )
  rm(ev_vec, cv_vec, ok)

  r_raw <- cor(d$ev, d$cv)
  dm_mat <- as.matrix(fixest::demean(cbind(d$ev, d$cv), f = list(d$unit_ym)))
  r_within <- cor(dm_mat[, 1], dm_mat[, 2])
  rm(dm_mat)

  m_e <- fepois(episode_main ~ ev | unit_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_c <- fepois(episode_main ~ cv | unit_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_j <- fepois(episode_main ~ ev + cv | unit_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  ct_e <- coeftable(m_e)
  ct_c <- coeftable(m_c)
  ct_j <- coeftable(m_j)
  dll_e <- get_dll(m_e)
  dll_c <- get_dll(m_c)
  dll_j <- get_dll(m_j)
  n_o   <- nobs(m_j)
  rm(m_e, m_c, m_j, d); invisible(gc())

  data.table(
    sample           = sample_lab,
    tier_order       = tier_ord,
    spec_id          = spec_id,
    spec_label       = spec_label,
    n_active_obs     = n_o,
    cor_raw_daily    = r_raw,
    cor_within_uym   = r_within,
    era5_single_b    = ct_e["ev", 1], era5_single_se   = ct_e["ev", 2], era5_single_t   = ct_e["ev", 3],
    chirps_single_b  = ct_c["cv", 1], chirps_single_se = ct_c["cv", 2], chirps_single_t = ct_c["cv", 3],
    era5_joint_b     = ct_j["ev", 1], era5_joint_se    = ct_j["ev", 2], era5_joint_t    = ct_j["ev", 3],
    chirps_joint_b   = ct_j["cv", 1], chirps_joint_se  = ct_j["cv", 2], chirps_joint_t  = ct_j["cv", 3],
    dll_era5_single  = dll_e,
    dll_chirps_single = dll_c,
    dll_joint        = dll_j,
    dll_gain_add_chirps = dll_j - dll_e,
    dll_gain_add_era5   = dll_j - dll_c,
    chirps_share_joint_b_pct = 100 * pmax(0, ct_j["cv", 1]) /
      pmax(1e-9, pmax(0, ct_j["ev", 1]) + pmax(0, ct_j["cv", 1]))
  )
}

daily_specs <- list(
  list("rain_3d_50mm", "3-day cumulative rain (/ 50 mm)", 1L,
       quote(prcp_era5_3d / 50), quote(prcp_chirps_3d / 50)),
  list("rain_1d_50mm", "Same-day rain (/ 50 mm)", 2L,
       quote(prcp_era5 / 50), quote(prcp_chirps / 50)),
  list("ge_25mm", "Same-day >= 25 mm", 3L,
       quote(prcp_era5 >= 25), quote(prcp_chirps >= 25)),
  list("gt_p95", "Same-day > local p95 (>=10 mm)", 4L,
       quote(ifelse(is.finite(e_p95) & is.finite(c_p95), as.numeric(prcp_era5 > e_p95), NA_real_)),
       quote(ifelse(is.finite(e_p95) & is.finite(c_p95), as.numeric(prcp_chirps > c_p95), NA_real_))),
  list("ge_50mm", "Same-day >= 50 mm", 5L,
       quote(prcp_era5 >= 50), quote(prcp_chirps >= 50)),
  list("gt_p99", "Same-day > local p99 (>=20 mm)", 6L,
       quote(ifelse(is.finite(e_p99) & is.finite(c_p99), as.numeric(prcp_era5 > e_p99), NA_real_)),
       quote(ifelse(is.finite(e_p99) & is.finite(c_p99), as.numeric(prcp_chirps > c_p99), NA_real_))),
  list("ge_80mm", "Same-day >= 80 mm", 7L,
       quote(prcp_era5 >= 80), quote(prcp_chirps >= 80)),
  list("gt_p999", "Same-day > local p99.9 (>=20 mm)", 8L,
       quote(ifelse(is.finite(e_p999) & is.finite(c_p999), as.numeric(prcp_era5 > e_p999), NA_real_)),
       quote(ifelse(is.finite(e_p999) & is.finite(c_p999), as.numeric(prcp_chirps > c_p999), NA_real_))),
  list("gt_rl10", "Same-day > 1-in-10-yr (RL10)", 9L,
       quote(ifelse(is.finite(e_rl10) & is.finite(c_rl10), as.numeric(prcp_era5 > e_rl10), NA_real_)),
       quote(ifelse(is.finite(e_rl10) & is.finite(c_rl10), as.numeric(prcp_chirps > c_rl10), NA_real_))),
  list("ge_100mm", "Same-day >= 100 mm", 10L,
       quote(prcp_era5 >= 100), quote(prcp_chirps >= 100)),
  list("ge_150mm", "Same-day >= 150 mm", 11L,
       quote(prcp_era5 >= 150), quote(prcp_chirps >= 150))
)

if (RUN_MODE == "all") {
res_d_all <- rbindlist(lapply(daily_specs, function(sp) {
  log_step("  daily spec (All 20): ", sp[[2]])
  run_daily_pair(sd_act, sp[[4]], sp[[5]], sp[[1]], sp[[2]], sp[[3]], "All 20 CHIRPS countries")
}))

sd_ex <- sd_act[!climate_country %in% CORD_CTRY]
res_d_ex <- rbindlist(lapply(daily_specs[c(1, 6, 7, 8, 9, 10, 11)], function(sp) {
  log_step("  daily spec (Excl. COL/ECU/CRI): ", sp[[2]])
  run_daily_pair(sd_ex, sp[[4]], sp[[5]], sp[[1]], sp[[2]], sp[[3]], "Excl. COL, ECU & CRI")
}))
rm(sd_ex); invisible(gc())

tab17c <- rbind(res_d_all, res_d_ex)
} else {
  log_step("Reusing existing tab17c_daily_extreme_horserace.csv and rebasing dll above unit_ym FE...")
  tab17c <- fread(file.path(DIR_TAB, "tab17c_daily_extreme_horserace.csv"))
}
fe_shift_20 <- ll_fe_all20 - ll_u0_all20
fe_shift_17 <- ll_fe_ex17  - ll_u0_ex17
tab17c[, fe_ll_shift := fifelse(sample == "All 20 CHIRPS countries", fe_shift_20, fe_shift_17)]
tab17c[, `:=`(
  dll_above_fe_era5   = dll_era5_single - fe_ll_shift,
  dll_above_fe_chirps = dll_chirps_single - fe_ll_shift,
  dll_above_fe_joint  = dll_joint - fe_ll_shift
)]
tab17c[, fe_ll_shift := NULL]
fwrite(tab17c, file.path(DIR_TAB, "tab17c_daily_extreme_horserace.csv"))

# 2B. Non-parametric 9-bin daily mm curves: Single ERA5 vs Single CHIRPS vs Joint `i(e_bin) + i(c_bin)`
log_step("  fitting non-parametric 9-bin single & joint daily mm models...")
sd_act[, `:=`(
  e_bin = as.integer(cut(prcp_era5,   breaks = MM_EDGES, right = FALSE, labels = FALSE)) - 1L,
  c_bin = as.integer(cut(prcp_chirps, breaks = MM_EDGES, right = FALSE, labels = FALSE)) - 1L
)]

fit_9bin_set <- function(dt, sample_lab) {
  ll0_fe <- ll_pois_fe_null(dt$episode_main, dt$unit_ym)

  m_eb <- fepois(episode_main ~ i(e_bin, ref = 0) | unit_ym, data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct_eb <- coeftable(m_eb); dll_eb <- as.numeric(logLik(m_eb)) - ll0_fe
  rm(m_eb); invisible(gc())

  m_cb <- fepois(episode_main ~ i(c_bin, ref = 0) | unit_ym, data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct_cb <- coeftable(m_cb); dll_cb <- as.numeric(logLik(m_cb)) - ll0_fe
  rm(m_cb); invisible(gc())

  m_jb <- fepois(episode_main ~ i(e_bin, ref = 0) + i(c_bin, ref = 0) | unit_ym,
                 data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct_jb <- coeftable(m_jb); dll_jb <- as.numeric(logLik(m_jb)) - ll0_fe
  rm(m_jb); invisible(gc())

  ext_i <- function(ct, prefix, prod_lab, mod_lab, dll_val) {
    sub_ct <- as.data.table(ct, keep.rownames = "term")[grepl(paste0("^", prefix, "::"), term)]
    setnames(sub_ct, c("term", "log_rr", "se", "tval", "pval"))
    sub_ct[, bin := as.integer(sub(paste0("^", prefix, "::"), "", term))]
    ref <- data.table(term = "ref", log_rr = 0, se = 0, tval = NA_real_, pval = NA_real_, bin = 0L)
    out <- rbind(ref, sub_ct)[order(bin)]
    out[, `:=`(
      sample       = sample_lab,
      model        = mod_lab,
      product      = prod_lab,
      bin_label    = MM_LABELS[bin + 1L],
      rr           = exp(log_rr),
      rr_lo        = exp(log_rr - 1.96 * se),
      rr_hi        = exp(log_rr + 1.96 * se),
      delta_loglik = dll_val
    )]
    out
  }

  rbindlist(list(
    ext_i(ct_eb, "e_bin", "ERA5-Land (0.1 deg)",   "Single-product", dll_eb),
    ext_i(ct_cb, "c_bin", "CHIRPS v2.0 (0.05 deg)","Single-product", dll_cb),
    ext_i(ct_jb, "e_bin", "ERA5-Land (0.1 deg)",   "Joint (ERA5 + CHIRPS bins)", dll_jb),
    ext_i(ct_jb, "c_bin", "CHIRPS v2.0 (0.05 deg)","Joint (ERA5 + CHIRPS bins)", dll_jb)
  ))
}

tab17d <- rbind(
  fit_9bin_set(sd_act, "All 20 CHIRPS countries"),
  fit_9bin_set(sd_act[!climate_country %in% CORD_CTRY], "Excl. COL, ECU & CRI")
)
fwrite(tab17d, file.path(DIR_TAB, "tab17d_daily_joint_mm_bins.csv"))

# 2C. Country-by-country daily flood-prediction comparison across all 20 CHIRPS countries
log_step("  fitting country-by-country daily extreme flood horse-races across 20 countries...")
ctry_list <- sort(unique(sd_act$climate_country))
ctry_rows <- list()

for (cc in ctry_list) {
  dc <- sd_act[climate_country == cc]
  n_cl <- uniqueN(dc$cluster_int)
  cl_fml <- if (n_cl >= 8L) ~cluster_int else ~region_id

  c_specs <- list(
    list("rain_3d_50mm", "3-day rain (/ 50 mm)", dc$prcp_era5_3d / 50, dc$prcp_chirps_3d / 50),
    list("ge_80mm", "Same-day >= 80 mm", as.numeric(dc$prcp_era5 >= 80), as.numeric(dc$prcp_chirps >= 80)),
    list("gt_p999", "Same-day > local p99.9",
         ifelse(is.finite(dc$e_p999) & is.finite(dc$c_p999), as.numeric(dc$prcp_era5 > dc$e_p999), NA_real_),
         ifelse(is.finite(dc$e_p999) & is.finite(dc$c_p999), as.numeric(dc$prcp_chirps > dc$c_p999), NA_real_))
  )

  for (sp in c_specs) {
    ok <- is.finite(sp[[3]]) & is.finite(sp[[4]])
    if (sum(ok) < 100L) next
    dsub <- data.table(
      episode_main = dc$episode_main[ok],
      unit_ym      = dc$unit_ym[ok],
      cluster_int  = dc$cluster_int[ok],
      region_id    = dc$region_id[ok],
      ev           = sp[[3]][ok],
      cv           = sp[[4]][ok]
    )
    if (sd(dsub$ev) == 0 || sd(dsub$cv) == 0) next
    fit_ok <- tryCatch({
      me <- fepois(episode_main ~ ev | unit_ym, data = dsub, cluster = cl_fml, notes = FALSE, lean = TRUE)
      mc <- fepois(episode_main ~ cv | unit_ym, data = dsub, cluster = cl_fml, notes = FALSE, lean = TRUE)
      mj <- fepois(episode_main ~ ev + cv | unit_ym, data = dsub, cluster = cl_fml, notes = FALSE, lean = TRUE)
      list(me = me, mc = mc, mj = mj)
    }, error = function(e) NULL)
    if (is.null(fit_ok)) next

    ll0_c <- ll_pois_fe_null(dsub$episode_main, dsub$unit_ym)
    ce <- coeftable(fit_ok$me); cc_t <- coeftable(fit_ok$mc); cj <- coeftable(fit_ok$mj)
    de <- as.numeric(logLik(fit_ok$me)) - ll0_c
    dc_ll <- as.numeric(logLik(fit_ok$mc)) - ll0_c
    dj <- as.numeric(logLik(fit_ok$mj)) - ll0_c
    ctry_rows[[length(ctry_rows) + 1L]] <- data.table(
      climate_country   = cc,
      spec_id           = sp[[1]],
      spec_label        = sp[[2]],
      n_active_obs      = nobs(fit_ok$mj),
      n_episodes        = sum(dsub$episode_main),
      era5_single_b     = ce["ev", 1],   era5_single_se   = ce["ev", 2],
      chirps_single_b   = cc_t["cv", 1], chirps_single_se = cc_t["cv", 2],
      era5_joint_b      = cj["ev", 1],   era5_joint_se    = cj["ev", 2],   era5_joint_t   = cj["ev", 3],
      chirps_joint_b    = cj["cv", 1],   chirps_joint_se  = cj["cv", 2],   chirps_joint_t = cj["cv", 3],
      dll_era5_single   = de,
      dll_chirps_single = dc_ll,
      dll_joint         = dj,
      dll_diff_chirps_minus_era5 = dc_ll - de
    )
  }
}
tab17e <- rbindlist(ctry_rows, fill = TRUE)
fwrite(tab17e, file.path(DIR_TAB, "tab17e_country_daily_horserace.csv"))
rm(sd_act, u_thr, ctry_rows); invisible(gc())
log_step("Block 2 complete.")
} else {
  log_step("Skipping Block 2 (--mode=monthly_only); using existing tab17c..tab17e.")
}

# ==============================================================================
# BLOCK 3: Monthly 20-Country Tail-Correlation Ladder & Flood Horse-Races
# ==============================================================================
log_step("--- BLOCK 3: Monthly 20-country tail-correlation ladder & flood horse-races ---")

m_base <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
  select(
    climate_country, region_id, year, month,
    episodes_main, any_episode_main, tmean_c,
    prcp_total_mm, prcp_max1d_mm, prcp_max3d_mm,
    days_gt_25mm, days_gt_50mm, days_gt_100mm, days_gt_150mm,
    days_gt_p95_f20, days_gt_p99_f20, days_gt_p999_f20, days_gt_rl10,
    chirps_total_mm, chirps_max1d_mm, chirps_max3d_mm,
    chirps_days_gt_25mm, chirps_days_gt_50mm, chirps_days_gt_100mm, chirps_days_gt_150mm
  ) |>
  collect() |>
  as.data.table()

m_conf <- open_dataset(file.path(PROC_DIR, "confirmed_monthly_by_country")) |>
  select(
    climate_country, region_id, year, month,
    era5_days_gt_80mm, chirps_days_gt_80mm,
    agree_days50, agree_days80, agree_days100, agree_days150,
    chirps_days_gt_p95_f20, chirps_days_gt_p99_f20, chirps_days_gt_p999_f20, chirps_days_gt_rl10,
    agree_days_p999, agree_days_rl10,
    era5_poly_1, era5_poly_2, era5_poly_3,
    chirps_poly_1, chirps_poly_2, chirps_poly_3
  ) |>
  collect() |>
  as.data.table()

mon_c <- merge(m_base, m_conf, by = c("climate_country", "region_id", "year", "month"))
rm(m_base, m_conf); invisible(gc())

u_meta <- units[, .(climate_country, region_id, fe_adm1, cluster_int)]
mon_c <- merge(mon_c, u_meta, by = c("climate_country", "region_id"), all.x = TRUE)
mon_c[is.na(fe_adm1) | !nzchar(fe_adm1), fe_adm1 := climate_country]
mon_c[is.na(cluster_int), cluster_int := .GRP, by = climate_country]

common_ok <- !is.na(mon_c$tmean_c) & !is.na(mon_c$days_gt_p99_f20) & !is.na(mon_c$days_gt_rl10) &
  !is.na(mon_c$chirps_days_gt_p99_f20) & !is.na(mon_c$chirps_days_gt_rl10) &
  !is.na(mon_c$agree_days100) & !is.na(mon_c$era5_poly_1) & !is.na(mon_c$chirps_poly_1) &
  !is.na(mon_c$prcp_max3d_mm) & !is.na(mon_c$chirps_max3d_mm)
mon_c <- mon_c[common_ok]
rm(common_ok, u_meta); invisible(gc())

mon_c[, unit_moy := .GRP, by = .(climate_country, region_id, month)]
mon_c[, adm1_ym  := .GRP, by = .(climate_country, fe_adm1, year, month)]
mon_c[, any_ep_pct := 100 * as.numeric(any_episode_main)]

log_step("Common 20-country monthly sample: ", format(nrow(mon_c), big.mark = ","), " unit-months.")

# Exact +-1d daily Jaccard, recall, precision from tab10a_daily_confirm_buckets.csv
t10a <- fread(file.path(DIR_TAB, "tab10a_daily_confirm_buckets.csv"))[period == "2000-2025"]
extract_ov <- function(samp_t10, reg_nm, is_abs = TRUE) {
  sub <- t10a[sample == samp_t10 & regime == reg_nm]
  if (nrow(sub) == 0L) return(list(jaccard = NA_real_, recall = NA_real_, precision = NA_real_))
  if (is_abs) {
    e_on <- sum(sub[bucket_code %in% c(1L, 2L), n_days])
    c_on <- sum(sub[bucket_code == 3L, n_days])
    conf <- sum(sub[bucket_code == 4L, n_days])
  } else {
    e_on <- sum(sub[bucket_code == 1L, n_days])
    c_on <- sum(sub[bucket_code == 2L, n_days])
    conf <- sum(sub[bucket_code == 3L, n_days])
  }
  list(
    jaccard   = 100 * conf / pmax(1, e_on + c_on + conf),
    recall    = 100 * conf / pmax(1, c_on + conf),
    precision = 100 * conf / pmax(1, e_on + conf)
  )
}

corr_pairs <- list(
  list(1L,  "total_mm",    "Monthly total rain (P^1)",     "prcp_total_mm",    "chirps_total_mm",         NA_character_, FALSE),
  list(2L,  "gt_25mm",     "Days > 25 mm",                 "days_gt_25mm",     "chirps_days_gt_25mm",     NA_character_, FALSE),
  list(3L,  "gt_p95",      "Days > local p95 (>=20 mm)",   "days_gt_p95_f20",  "chirps_days_gt_p95_f20",  NA_character_, FALSE),
  list(4L,  "gt_50mm",     "Days > 50 mm",                 "days_gt_50mm",     "chirps_days_gt_50mm",     "ag50_mon",    TRUE),
  list(5L,  "gt_p99",      "Days > local p99 (>=20 mm)",   "days_gt_p99_f20",  "chirps_days_gt_p99_f20",  NA_character_, FALSE),
  list(6L,  "max3d_mm",    "Monthly max 3-day rain",       "prcp_max3d_mm",    "chirps_max3d_mm",         NA_character_, FALSE),
  list(7L,  "max1d_mm",    "Monthly max 1-day rain",       "prcp_max1d_mm",    "chirps_max1d_mm",         NA_character_, FALSE),
  list(8L,  "poly_p2",     "Daily sum R^2 (quadratic)",    "era5_poly_2",      "chirps_poly_2",           NA_character_, FALSE),
  list(9L,  "ge_80mm",     "Days >= 80 mm",                "era5_days_gt_80mm","chirps_days_gt_80mm",     "abs_80mm",    TRUE),
  list(10L, "gt_p999",     "Days > local p99.9 (>=20 mm)", "days_gt_p999_f20", "chirps_days_gt_p999_f20", "rel_p999",    FALSE),
  list(11L, "gt_rl10",     "Days > 1-in-10-yr (RL10)",     "days_gt_rl10",     "chirps_days_gt_rl10",     "rel_rl10",    FALSE),
  list(12L, "ge_100mm",    "Days >= 100 mm",               "days_gt_100mm",    "chirps_days_gt_100mm",    "abs_100mm",   TRUE),
  list(13L, "poly_p3",     "Daily sum R^3 (cubic)",        "era5_poly_3",      "chirps_poly_3",           NA_character_, FALSE),
  list(14L, "ge_150mm",    "Days >= 150 mm",               "days_gt_150mm",    "chirps_days_gt_150mm",    "abs_150mm",   TRUE)
)

build_corr_ladder <- function(dt, sample_lab, t10_samp_lab) {
  f_fe <- list(dt$unit_moy, dt$adm1_ym)
  rbindlist(lapply(corr_pairs, function(cp) {
    ev <- as.numeric(dt[[cp[[4]]]])
    cv <- as.numeric(dt[[cp[[5]]]])
    r_raw <- cor(ev, cv, use = "complete.obs")
    dm <- as.matrix(fixest::demean(cbind(ev, cv), f = f_fe))
    r_w <- cor(dm[, 1], dm[, 2])
    rm(dm)

    ov <- list(jaccard = NA_real_, recall = NA_real_, precision = NA_real_)
    if (!is.na(cp[[6]])) {
      if (cp[[6]] == "ag50_mon") {
        ag50_sum <- sum(dt$agree_days50, na.rm = TRUE)
        e50_sum  <- sum(dt$days_gt_50mm, na.rm = TRUE)
        c50_sum  <- sum(dt$chirps_days_gt_50mm, na.rm = TRUE)
        ov$precision <- 100 * ag50_sum / pmax(1, e50_sum)
        ov$recall    <- 100 * ag50_sum / pmax(1, c50_sum)
        ov$jaccard   <- 100 * ag50_sum / pmax(1, e50_sum + c50_sum - ag50_sum)
      } else {
        ov <- extract_ov(t10_samp_lab, cp[[6]], cp[[7]])
      }
    }
    data.table(
      sample                     = sample_lab,
      tier_order                 = cp[[1]],
      metric_id                  = cp[[2]],
      metric_label               = cp[[3]],
      n_unit_months              = nrow(dt),
      era5_mean_per_yr           = 12 * mean(ev, na.rm = TRUE),
      chirps_mean_per_yr         = 12 * mean(cv, na.rm = TRUE),
      cor_raw_monthly            = r_raw,
      cor_within_fe_monthly      = r_w,
      jaccard_pm1d_pct           = ov$jaccard,
      era5_recall_of_chirps_pct  = ov$recall,
      era5_precision_pct         = ov$precision
    )
  }))
}

tab17f <- rbindlist(list(
  build_corr_ladder(mon_c, "All 20 CHIRPS countries", "All 20 CHIRPS countries"),
  build_corr_ladder(mon_c[!climate_country %in% CORD_CTRY], "Excl. COL, ECU & CRI", "All CHIRPS countries excl. COL, ECU & CRI"),
  build_corr_ladder(mon_c[climate_country %in% CORD_CTRY], "Tropical Cordillera (COL + ECU + CRI)", "Tropical Cordillera (COL + ECU + CRI)")
))

# 3B. Monthly 20-country single vs. joint flood-prediction horse-races
log_step("  fitting monthly 20-country single & joint flood horse-races...")
m_null_20 <- fepois(episodes_main ~ tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                    data = mon_c, notes = FALSE, lean = TRUE)
ll_null_20 <- as.numeric(logLik(m_null_20))
rm(m_null_20); invisible(gc())

run_mon20_pair <- function(dt, e_col, c_col, scale_div, spec_id, spec_label, tier_ord, ll0_val) {
  d <- dt[, .(
    any_ep_pct, episodes_main, tmean_c, unit_moy, adm1_ym, cluster_int,
    ev = as.numeric(get(e_col)) / scale_div,
    cv = as.numeric(get(c_col)) / scale_div
  )]

  ml_e <- feols(any_ep_pct ~ ev + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ml_c <- feols(any_ep_pct ~ cv + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ml_j <- feols(any_ep_pct ~ ev + cv + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  mp_e <- fepois(episodes_main ~ ev + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  mp_c <- fepois(episodes_main ~ cv + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  mp_j <- fepois(episodes_main ~ ev + cv + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym, data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  cle <- coeftable(ml_e); clc <- coeftable(ml_c); clj <- coeftable(ml_j)
  cpe <- coeftable(mp_e); cpc <- coeftable(mp_c); cpj <- coeftable(mp_j)
  dll_e <- as.numeric(logLik(mp_e)) - ll0_val
  dll_c <- as.numeric(logLik(mp_c)) - ll0_val
  dll_j <- as.numeric(logLik(mp_j)) - ll0_val
  rm(ml_e, ml_c, ml_j, mp_e, mp_c, mp_j, d); invisible(gc())

  data.table(
    tier_order        = tier_ord,
    spec_id           = spec_id,
    spec_label        = spec_label,
    lpm_era5_single   = cle["ev", 1], lpm_era5_single_se   = cle["ev", 2],
    lpm_chirps_single = clc["cv", 1], lpm_chirps_single_se = clc["cv", 2],
    lpm_era5_joint    = clj["ev", 1], lpm_era5_joint_se    = clj["ev", 2], lpm_era5_joint_t   = clj["ev", 3],
    lpm_chirps_joint  = clj["cv", 1], lpm_chirps_joint_se  = clj["cv", 2], lpm_chirps_joint_t = clj["cv", 3],
    pois_era5_single  = cpe["ev", 1], pois_era5_single_se  = cpe["ev", 2],
    pois_chirps_single = cpc["cv", 1], pois_chirps_single_se = cpc["cv", 2],
    pois_era5_joint   = cpj["ev", 1], pois_era5_joint_se   = cpj["ev", 2], pois_era5_joint_t  = cpj["ev", 3],
    pois_chirps_joint = cpj["cv", 1], pois_chirps_joint_se = cpj["cv", 2], pois_chirps_joint_t = cpj["cv", 3],
    wald_F_era5_given_chirps_lpm   = clj["ev", 3]^2,
    wald_F_chirps_given_era5_lpm   = clj["cv", 3]^2,
    wald_F_era5_given_chirps_pois  = cpj["ev", 3]^2,
    wald_F_chirps_given_era5_pois  = cpj["cv", 3]^2,
    dll_era5_single   = dll_e,
    dll_chirps_single = dll_c,
    dll_joint         = dll_j
  )
}

run_mon20_cubic_pair <- function(dt, x_mm, spec_id, spec_label, tier_ord, ll0_val) {
  ecols <- paste0("era5_poly_", 1:3)
  ccols <- paste0("chirps_poly_", 1:3)
  we <- setNames((x_mm / 100)^(1:3), ecols)
  wc <- setNames((x_mm / 100)^(1:3), ccols)

  ml_e <- feols(any_ep_pct ~ era5_poly_1 + era5_poly_2 + era5_poly_3 + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ml_c <- feols(any_ep_pct ~ chirps_poly_1 + chirps_poly_2 + chirps_poly_3 + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ml_j <- feols(any_ep_pct ~ era5_poly_1 + era5_poly_2 + era5_poly_3 + chirps_poly_1 + chirps_poly_2 + chirps_poly_3 +
                  tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  mp_e <- fepois(episodes_main ~ era5_poly_1 + era5_poly_2 + era5_poly_3 + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                 data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  mp_c <- fepois(episodes_main ~ chirps_poly_1 + chirps_poly_2 + chirps_poly_3 + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                 data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  mp_j <- fepois(episodes_main ~ era5_poly_1 + era5_poly_2 + era5_poly_3 + chirps_poly_1 + chirps_poly_2 + chirps_poly_3 +
                   tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                 data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  le_s <- lincomb_vec(coef(ml_e), vcov(ml_e), we); lc_s <- lincomb_vec(coef(ml_c), vcov(ml_c), wc)
  le_j <- lincomb_vec(coef(ml_j), vcov(ml_j), we); lc_j <- lincomb_vec(coef(ml_j), vcov(ml_j), wc)
  pe_s <- lincomb_vec(coef(mp_e), vcov(mp_e), we); pc_s <- lincomb_vec(coef(mp_c), vcov(mp_c), wc)
  pe_j <- lincomb_vec(coef(mp_j), vcov(mp_j), we); pc_j <- lincomb_vec(coef(mp_j), vcov(mp_j), wc)

  fe_lpm  <- wald_f_stat(coef(ml_j), vcov(ml_j), ecols)
  fc_lpm  <- wald_f_stat(coef(ml_j), vcov(ml_j), ccols)
  fe_pois <- wald_f_stat(coef(mp_j), vcov(mp_j), ecols)
  fc_pois <- wald_f_stat(coef(mp_j), vcov(mp_j), ccols)

  dll_e <- as.numeric(logLik(mp_e)) - ll0_val
  dll_c <- as.numeric(logLik(mp_c)) - ll0_val
  dll_j <- as.numeric(logLik(mp_j)) - ll0_val
  rm(ml_e, ml_c, ml_j, mp_e, mp_c, mp_j); invisible(gc())

  data.table(
    tier_order        = tier_ord,
    spec_id           = spec_id,
    spec_label        = spec_label,
    lpm_era5_single   = le_s$est, lpm_era5_single_se   = le_s$se,
    lpm_chirps_single = lc_s$est, lpm_chirps_single_se = lc_s$se,
    lpm_era5_joint    = le_j$est, lpm_era5_joint_se    = le_j$se, lpm_era5_joint_t   = le_j$est / le_j$se,
    lpm_chirps_joint  = lc_j$est, lpm_chirps_joint_se  = lc_j$se, lpm_chirps_joint_t = lc_j$est / lc_j$se,
    pois_era5_single  = pe_s$est, pois_era5_single_se  = pe_s$se,
    pois_chirps_single = pc_s$est, pois_chirps_single_se = pc_s$se,
    pois_era5_joint   = pe_j$est, pois_era5_joint_se   = pe_j$se, pois_era5_joint_t  = pe_j$est / pe_j$se,
    pois_chirps_joint = pc_j$est, pois_chirps_joint_se = pc_j$se, pois_chirps_joint_t = pc_j$est / pc_j$se,
    wald_F_era5_given_chirps_lpm  = fe_lpm,
    wald_F_chirps_given_era5_lpm  = fc_lpm,
    wald_F_era5_given_chirps_pois = fe_pois,
    wald_F_chirps_given_era5_pois = fc_pois,
    dll_era5_single   = dll_e,
    dll_chirps_single = dll_c,
    dll_joint         = dll_j
  )
}

tab17g <- rbindlist(list(
  run_mon20_pair(mon_c, "prcp_total_mm",    "chirps_total_mm",         100, "total_100mm", "Monthly total rain (/ 100 mm)",   1L, ll_null_20),
  run_mon20_pair(mon_c, "prcp_max3d_mm",    "chirps_max3d_mm",          50, "max3d_50mm",  "Monthly max 3-day rain (/ 50 mm)",2L, ll_null_20),
  run_mon20_pair(mon_c, "prcp_max1d_mm",    "chirps_max1d_mm",          50, "max1d_50mm",  "Monthly max 1-day rain (/ 50 mm)",3L, ll_null_20),
  run_mon20_pair(mon_c, "days_gt_50mm",     "chirps_days_gt_50mm",       1, "gt_50mm",     "Days > 50 mm",                    4L, ll_null_20),
  run_mon20_pair(mon_c, "days_gt_p99_f20",  "chirps_days_gt_p99_f20",    1, "gt_p99",      "Days > local p99 (>=20 mm)",      5L, ll_null_20),
  run_mon20_pair(mon_c, "era5_days_gt_80mm","chirps_days_gt_80mm",       1, "ge_80mm",     "Days >= 80 mm",                   6L, ll_null_20),
  run_mon20_pair(mon_c, "days_gt_p999_f20", "chirps_days_gt_p999_f20",   1, "gt_p999",     "Days > local p99.9 (>=20 mm)",    7L, ll_null_20),
  run_mon20_pair(mon_c, "days_gt_rl10",     "chirps_days_gt_rl10",       1, "gt_rl10",     "Days > 1-in-10-yr (RL10)",        8L, ll_null_20),
  run_mon20_pair(mon_c, "days_gt_100mm",    "chirps_days_gt_100mm",      1, "ge_100mm",    "Days >= 100 mm",                  9L, ll_null_20),
  run_mon20_pair(mon_c, "days_gt_150mm",    "chirps_days_gt_150mm",      1, "ge_150mm",    "Days >= 150 mm",                 10L, ll_null_20),
  run_mon20_cubic_pair(mon_c, 150, "cubic_150mm", "Daily cubic polynomial (150-mm day)", 11L, ll_null_20)
))
fwrite(tab17g, file.path(DIR_TAB, "tab17g_monthly_20ctry_horserace.csv"))
rm(mon_c, units); invisible(gc())
log_step("Block 3 complete.")

# ==============================================================================
# BLOCK 4: Joint ERA5 + CHIRPS Daily Polynomial Horse-Races on
#          `03_panel_full_rainfall.parquet` (`monthly_admin_floods_12iso.parquet`)
# ==============================================================================
log_step("--- BLOCK 4: Joint ERA5 + CHIRPS polynomial horse-races on 03_panel_full_rainfall ---")

s1_cols <- c(
  "iso", "admin_code", "adm1_code", "fe_adm1", "year", "month", "year_month", "pop_all",
  "any_flood_l0", "any_flood_pp", "n_episodes_l0", "flood_days_l0",
  "X1_l0", "X2_l0", "X3_l0", "X4_l0", "X1_l1", "X2_l1", "X3_l1", "X4_l1", "windmax", "winddays",
  "P1_l0", "P2_l0", "P3_l0", "P4_l0", "P1_l1", "P2_l1", "P3_l1", "P4_l1",
  "C1_l0", "C2_l0", "C3_l0", "C4_l0", "C1_l1", "C2_l1", "C3_l1", "C4_l1"
)
um <- as.data.table(read_parquet(JOINED_UNIT_MON_PARQUET, col_select = all_of(s1_cols)))
um <- um[iso != "FRA" & !is.na(any_flood_l0) & year >= 2000L & !is.na(C1_l0) & !is.na(C1_l1) & !is.na(P1_l0) & !is.na(P1_l1)]
invisible(gc())
log_step("Loaded 11-ISO Monthly Deaths CHIRPS Sample: N = ", format(nrow(um), big.mark = ","),
         " across ", uniqueN(um$iso), " ISOs.")

# Append R^1..R^4 correlation ladder on the 11-ISO Monthly Deaths CHIRPS Sample to tab17f
um[, `:=`(
  fe_um = .GRP
), by = .(admin_code, month)]
um[, `:=`(
  fe_aym = .GRP
), by = .(fe_adm1, year_month)]

poly11_corr <- rbindlist(lapply(1:4, function(r) {
  ev <- um[[paste0("P", r, "_l0")]]
  cv <- um[[paste0("C", r, "_l0")]]
  ok <- is.finite(ev) & is.finite(cv)
  dm <- as.matrix(fixest::demean(cbind(ev[ok], cv[ok]), f = list(um$fe_um[ok], um$fe_aym[ok])))
  data.table(
    sample                    = "Monthly Deaths CHIRPS Sample (11 ISOs, 03_panel_full_rainfall)",
    tier_order                = 20L + r,
    metric_id                 = paste0("panel_poly_p", r),
    metric_label              = sprintf("Daily sum R^%d (11-ISO panel)", r),
    n_unit_months             = sum(ok),
    era5_mean_per_yr          = 12 * 30 * mean(ev[ok]),
    chirps_mean_per_yr        = 12 * 30 * mean(cv[ok]),
    cor_raw_monthly           = cor(ev[ok], cv[ok]),
    cor_within_fe_monthly     = cor(dm[, 1], dm[, 2]),
    jaccard_pm1d_pct          = NA_real_,
    era5_recall_of_chirps_pct = NA_real_,
    era5_precision_pct        = NA_real_
  )
}))
um[, c("fe_um", "fe_aym") := NULL]
tab17f <- rbind(tab17f, poly11_corr)
fwrite(tab17f, file.path(DIR_TAB, "tab17f_tail_correlation_ladder.csv"))

x_ctrl <- "X1_l0 + X2_l0 + X3_l0 + X4_l0 + X1_l1 + X2_l1 + X3_l1 + X4_l1 + windmax + winddays"
FE_SAT <- "admin_code^month + fe_adm1^year_month"

joint_curves <- list()
joint_summ   <- list()

run_joint_poly <- function(dat, spec_id, spec_label, order_r, lhs,
                           model = c("ols_unwt", "ols_popwt", "fepois"),
                           extra_mask = NULL) {
  model <- match.arg(model)
  p_l0 <- paste0("P", 1:order_r, "_l0"); p_l1 <- paste0("P", 1:order_r, "_l1")
  c_l0 <- paste0("C", 1:order_r, "_l0"); c_l1 <- paste0("C", 1:order_r, "_l1")
  req_cols <- c(lhs, p_l0, p_l1, c_l0, c_l1)
  ok <- complete.cases(dat[, ..req_cols])
  if (!is.null(extra_mask)) ok <- ok & extra_mask
  sub_idx <- if (all(ok)) NULL else which(ok)

  rhs <- paste(c(p_l0, p_l1, c_l0, c_l1, x_ctrl), collapse = " + ")
  fml <- as.formula(paste(lhs, "~", rhs, "|", FE_SAT))

  fit <- if (model == "ols_unwt") {
    feols(fml, data = dat, subset = sub_idx, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
  } else if (model == "ols_popwt") {
    feols(fml, data = dat, subset = sub_idx, weights = ~pop_all, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
  } else {
    fepois(fml, data = dat, subset = sub_idx, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
  }

  cf  <- coef(fit)
  V   <- vcov(fit)
  n_o <- as.integer(fit$nobs)
  ll  <- as.numeric(logLik(fit))
  rm(fit, ok, sub_idx); invisible(gc())

  f_e_l0   <- wald_f_stat(cf, V, p_l0)
  f_e_both <- wald_f_stat(cf, V, c(p_l0, p_l1))
  f_c_l0   <- wald_f_stat(cf, V, c_l0)
  f_c_both <- wald_f_stat(cf, V, c(c_l0, c_l1))

  sc_m <- if (model == "fepois") 100.0 else 1.0
  cv_e <- eval_poly_curves(cf, V, prefix = "P", order_r = order_r, sc_main = sc_m)[, product := "ERA5-Land | CHIRPS"]
  cv_c <- eval_poly_curves(cf, V, prefix = "C", order_r = order_r, sc_main = sc_m)[, product := "CHIRPS | ERA5-Land"]
  cv_both <- rbind(cv_e, cv_c)
  cv_both[, `:=`(spec_id = spec_id, spec_label = spec_label, poly_order = order_r,
                 lhs = lhs, model = model, n_obs = n_o)]
  joint_curves[[length(joint_curves) + 1L]] <<- cv_both

  ge <- cv_e[component == "cum_lag0_1"]
  gc <- cv_c[component == "cum_lag0_1"]
  joint_summ[[length(joint_summ) + 1L]] <<- data.table(
    spec_id    = spec_id,
    spec_label = spec_label,
    lhs        = lhs,
    model      = model,
    poly_order = order_r,
    n_obs      = n_o,
    loglik     = ll,
    wald_F_era5_lag0          = f_e_l0,
    wald_F_era5_lag0_1        = f_e_both,
    wald_F_chirps_lag0        = f_c_l0,
    wald_F_chirps_lag0_1      = f_c_both,
    era5_est_100mm   = ge[rain_mm == 100, est], era5_se_100mm   = ge[rain_mm == 100, se],
    era5_est_150mm   = ge[rain_mm == 150, est], era5_se_150mm   = ge[rain_mm == 150, se],
    era5_est_200mm   = ge[rain_mm == 200, est], era5_se_200mm   = ge[rain_mm == 200, se],
    chirps_est_100mm = gc[rain_mm == 100, est], chirps_se_100mm = gc[rain_mm == 100, se],
    chirps_est_150mm = gc[rain_mm == 150, est], chirps_se_150mm = gc[rain_mm == 150, se],
    chirps_est_200mm = gc[rain_mm == 200, est], chirps_se_200mm = gc[rain_mm == 200, se]
  )
  log_step(sprintf("  [%s | %s] N=%s | F(ERA5|CHIRPS)=%.1f vs F(CHIRPS|ERA5)=%.1f | 150mm: ERA5=%+.2f (%.2f) vs CHIRPS=%+.2f (%.2f)",
                   spec_id, model, format(n_o, big.mark = ","), f_e_both, f_c_both,
                   ge[rain_mm == 150, est], ge[rain_mm == 150, se],
                   gc[rain_mm == 150, est], gc[rain_mm == 150, se]))
}

run_joint_poly(um, "joint_11iso_k3",    "Joint ERA5 + CHIRPS K=3 (11 CHIRPS ISOs)",          3L, "any_flood_pp",  "ols_unwt")
run_joint_poly(um, "joint_11iso_k3",    "Joint ERA5 + CHIRPS K=3 (11 CHIRPS ISOs)",          3L, "any_flood_pp",  "ols_popwt")
run_joint_poly(um, "joint_11iso_k3",    "Joint ERA5 + CHIRPS K=3 (11 CHIRPS ISOs)",          3L, "n_episodes_l0", "fepois")
run_joint_poly(um, "joint_ex_colecu_k3","Joint ERA5 + CHIRPS K=3 (ex-COL/ECU, 9 ISOs)",      3L, "any_flood_pp",  "ols_unwt",  extra_mask = !(um$iso %in% c("COL", "ECU")))
run_joint_poly(um, "joint_ex_colecu_k3","Joint ERA5 + CHIRPS K=3 (ex-COL/ECU, 9 ISOs)",      3L, "n_episodes_l0", "fepois",    extra_mask = !(um$iso %in% c("COL", "ECU")))
run_joint_poly(um, "joint_2020_24_k3",  "Joint ERA5 + CHIRPS K=3 (2020-2024 modern news)",   3L, "any_flood_pp",  "ols_unwt",  extra_mask = (um$year >= 2020L))
run_joint_poly(um, "joint_11iso_k4",    "Joint ERA5 + CHIRPS K=4 (11 CHIRPS ISOs, quartic)", 4L, "any_flood_pp",  "ols_unwt")
run_joint_poly(um, "joint_11iso_fd_k3", "Joint ERA5 + CHIRPS K=3 -> Active flood days",      3L, "flood_days_l0", "ols_unwt")

fwrite(rbindlist(joint_curves), file.path(DIR_TAB, "tab17h_temp_panel_joint_poly_curves.csv"))
fwrite(rbindlist(joint_summ),   file.path(DIR_TAB, "tab17i_temp_panel_joint_poly_summary.csv"))

# 4B. Per-ISO polynomial horse-race across the 11 CHIRPS ISOs of `03_panel_full_rainfall.parquet`
log_step("  fitting per-ISO single & joint K=3 polynomial flood models across 11 ISOs...")
iso_rows <- list()
for (ic in sort(unique(um$iso))) {
  di <- um[iso == ic]
  n_cl <- uniqueN(di$adm1_code)
  cl_f <- if (n_cl >= 8L) ~adm1_code else ~admin_code
  fe_i <- if (uniqueN(di$fe_adm1) > 1L) "admin_code^month + fe_adm1^year_month" else "admin_code^month + year_month"

  p_terms <- c("P1_l0", "P2_l0", "P3_l0", "P1_l1", "P2_l1", "P3_l1")
  c_terms <- c("C1_l0", "C2_l0", "C3_l0", "C1_l1", "C2_l1", "C3_l1")

  fe_s <- tryCatch(feols(as.formula(paste("any_flood_pp ~", paste(c(p_terms, x_ctrl), collapse = " + "), "|", fe_i)),
                         data = di, cluster = cl_f, notes = FALSE, lean = TRUE), error = function(e) NULL)
  fc_s <- tryCatch(feols(as.formula(paste("any_flood_pp ~", paste(c(c_terms, x_ctrl), collapse = " + "), "|", fe_i)),
                         data = di, cluster = cl_f, notes = FALSE, lean = TRUE), error = function(e) NULL)
  fj_s <- tryCatch(feols(as.formula(paste("any_flood_pp ~", paste(c(p_terms, c_terms, x_ctrl), collapse = " + "), "|", fe_i)),
                         data = di, cluster = cl_f, notes = FALSE, lean = TRUE), error = function(e) NULL)
  if (is.null(fe_s) || is.null(fc_s) || is.null(fj_s)) next

  ce_s <- eval_poly_curves(coef(fe_s), vcov(fe_s), "P", 3L, 1.0)[component == "cum_lag0_1" & rain_mm == 150]
  cc_s <- eval_poly_curves(coef(fc_s), vcov(fc_s), "C", 3L, 1.0)[component == "cum_lag0_1" & rain_mm == 150]
  ce_j <- eval_poly_curves(coef(fj_s), vcov(fj_s), "P", 3L, 1.0)[component == "cum_lag0_1" & rain_mm == 150]
  cc_j <- eval_poly_curves(coef(fj_s), vcov(fj_s), "C", 3L, 1.0)[component == "cum_lag0_1" & rain_mm == 150]

  iso_rows[[length(iso_rows) + 1L]] <- data.table(
    iso                        = ic,
    n_obs                      = as.integer(fj_s$nobs),
    flood_months               = sum(di$any_flood_l0 == 1L),
    wald_F_era5_single         = wald_f_stat(coef(fe_s), vcov(fe_s), p_terms),
    wald_F_chirps_single       = wald_f_stat(coef(fc_s), vcov(fc_s), c_terms),
    wald_F_era5_given_chirps   = wald_f_stat(coef(fj_s), vcov(fj_s), p_terms),
    wald_F_chirps_given_era5   = wald_f_stat(coef(fj_s), vcov(fj_s), c_terms),
    era5_single_150mm_pp       = ce_s$est, era5_single_150mm_se   = ce_s$se,
    chirps_single_150mm_pp     = cc_s$est, chirps_single_150mm_se = cc_s$se,
    era5_joint_150mm_pp        = ce_j$est, era5_joint_150mm_se    = ce_j$se,
    chirps_joint_150mm_pp      = cc_j$est, chirps_joint_150mm_se  = cc_j$se
  )
}
fwrite(rbindlist(iso_rows), file.path(DIR_TAB, "tab17j_temp_panel_iso_poly_horserace.csv"))
rm(um); invisible(gc())

log_step("ALL BLOCKS OF 09_era5_vs_chirps_extremes.R COMPLETED SUCCESSFULLY!")
