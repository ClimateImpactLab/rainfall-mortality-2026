#!/usr/bin/env Rscript
# ==============================================================================
# 07b_validate_rain_and_index.R
#
# Flood-only validation of extreme-rainfall functional forms (ERA5-Land vs.
# CHIRPS vs. +-1d cross-product confirmed deluges) and Vulnerability-Index
# covariates (`2_analysis/index/`) on the CHIRPS Global Sample (20 countries,
# 19,332 admin units, 2000-2025).
#
# Outputs written to `output/tables/groundsource_floods/`:
#   - tab10a_daily_confirm_buckets.csv    (exact 183.6M-day cross-product buckets)
#   - tab10b_country_confirm_rates.csv    (country confirmation & phantom rates)
#   - tab10c_daily_confirm_fepois.csv     (within-unit-ym daily fepois)
#   - tab11a_monthly_rain_horserace.csv   (candidate rain specs on monthly floods)
#   - tab11b_monthly_confirm_joint.csv    (joint confirmed vs unconfirmed + flow)
#   - tab12a_index_concepts_stage1.csv    (5 index concepts & composite indices -> flood)
#   - tab12b_index_profiles_stage1.csv    (target urban/coastal/riverine profiles -> flood)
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

N_TH <- max(1L, min(4L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))))
data.table::setDTthreads(N_TH)
suppressWarnings(fixest::setFixest_nthreads(min(2L, N_TH)))

dirs <- out_dirs("groundsource_floods")
DIR_DATA <- dirs$data
DIR_TAB  <- dirs$tab

PROC_DIR <- Sys.getenv(
  "GROUNDSOURCE_PROC_DIR",
  unset = "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)

t0_all <- Sys.time()
log_step <- function(...) {
  el <- round(as.numeric(difftime(Sys.time(), t0_all, units = "secs")), 1)
  message(sprintf("[%6.1fs] %s", el, paste0(...)))
}

pct_rank <- function(x) {
  n_ok <- sum(!is.na(x))
  if (n_ok == 0L) return(rep(NA_real_, length(x)))
  (rank(x, ties.method = "average", na.last = "keep") - 0.5) / n_ok
}

country_weights <- function(country) {
  tb <- table(country)
  w <- 1 / as.numeric(tb[as.character(country)])
  w / sum(w)
}

pc1_weighted <- function(X, w) {
  X <- as.matrix(X)
  cw <- cov.wt(X, wt = w / sum(w), cor = TRUE)
  e <- eigen(cw$cor, symmetric = TRUE)
  load <- e$vectors[, 1] * sign(sum(e$vectors[, 1]))
  names(load) <- colnames(X)
  z <- sweep(sweep(X, 2, cw$center, "-"), 2, sqrt(pmax(diag(cw$cov), 1e-12)), "/")
  list(score = as.numeric(z %*% load), loadings = load, var_share = e$values[1] / ncol(X))
}

lincomb_vec <- function(b, V, w_named, scale = 1) {
  nms <- names(w_named)
  if (!all(nms %in% names(b))) return(list(est = NA_real_, se = NA_real_, p = NA_real_))
  wv <- as.numeric(w_named)
  est <- scale * sum(wv * b[nms])
  se  <- scale * sqrt(max(0, as.numeric(t(wv) %*% V[nms, nms, drop = FALSE] %*% wv)))
  p   <- if (se > 0) 2 * pnorm(-abs(est / se)) else NA_real_
  list(est = est, se = se, p = p)
}

# ==============================================================================
# 0. Build 8-Variable / 5-Concept Indices & Target Terrain Profiles on `units`
# ==============================================================================
log_step("--- 0. Building 8-variable / 5-concept indices & target profiles ---")

units <- as.data.table(read_parquet(file.path(DIR_DATA, "unit_crosswalk_and_traits.parquet")))
cthr <- open_dataset(file.path(PROC_DIR, "chirps_thresholds_by_country")) |>
  collect() |>
  as.data.table()
units <- merge(units, cthr, by = c("climate_country", "region_id"), all.x = TRUE)

IDX_VARS <- data.table(
  var     = c("log_gdppc", "urban_share", "pop_density", "built_share_pop",
              "share_pop_elev_lt_10m", "hand_pop_lt_5m", "baseline_prcp_mm", "wettest_day_mm"),
  concept = c("Poor", "Urban", "Urban", "Urban",
              "Coastal", "Riverine", "Unaccustomed", "Unaccustomed"),
  dir     = c(-1, +1, +1, +1, +1, +1, -1, -1)
)

has_all8 <- complete.cases(units[, .SD, .SDcols = IDX_VARS$var])
log_step("Full-sample units with all 8 index covariates: ", sum(has_all8), " / ", nrow(units))

# Target terrain profiles defined on the CHIRPS Global Sample (`chirps_p99_mm` non-missing)
u_ch_dedup <- units[!is.na(chirps_p99_mm) & !is.na(log_gdppc) & !duplicated(admin_code)]
inc_p50 <- median(exp(u_ch_dedup$log_gdppc), na.rm = TRUE)

units[, gdppc := exp(log_gdppc)]
units[, `:=`(
  is_poor      = !is.na(gdppc) & gdppc <= inc_p50,
  is_rich11k   = !is.na(gdppc) & gdppc > 11000,
  is_urban50   = !is.na(urban_share) & urban_share >= 50,
  is_coastal10 = !is.na(share_pop_elev_lt_10m) & share_pop_elev_lt_10m >= 0.10,
  is_river10   = !is.na(hand_pop_lt_5m) & hand_pop_lt_5m >= 0.10
)]

units[, `:=`(
  grp_upc        = is_urban50 & is_coastal10 & is_poor,
  grp_rich_uc    = is_urban50 & is_coastal10 & is_rich11k,
  grp_upr        = is_urban50 & is_river10 & is_poor,
  grp_rural_poor = (!is_urban50) & is_poor & !is.na(urban_share)
)]

build_index_cols <- function(sub_dt) {
  w <- country_weights(sub_dt$country_grp)
  rk_fn <- function(z) pct_rank(z)

  R <- data.table()
  for (i in seq_len(nrow(IDX_VARS))) {
    v <- IDX_VARS$var[i]
    R[, (v) := rk_fn(IDX_VARS$dir[i] * sub_dt[[v]])]
  }

  c_poor    <- R$log_gdppc
  c_coastal <- R$share_pop_elev_lt_10m
  c_river   <- R$hand_pop_lt_5m
  c_urban   <- rk_fn(pc1_weighted(R[, .(urban_share, pop_density, built_share_pop)], w)$score)
  c_unacc   <- rk_fn(pc1_weighted(R[, .(baseline_prcp_mm, wettest_day_mm)], w)$score)

  C_mat <- cbind(Poor = c_poor, Urban = c_urban, Coastal = c_coastal,
                 Riverine = c_river, Unaccustomed = c_unacc)
  pc <- pc1_weighted(C_mat, w)

  c_lowlying <- rk_fn(pmax(c_coastal, c_river))
  C3_mat <- cbind(Poor = c_poor, Urban = c_urban, LowLying = c_lowlying)

  data.table(
    c_poor           = c_poor,
    c_urban          = c_urban,
    c_coastal        = c_coastal,
    c_riverine       = c_river,
    c_unaccustomed   = c_unacc,
    idx_additive     = rk_fn(rowMeans(C_mat)),
    idx_bundle       = rk_fn(exp(rowMeans(log(pmax(C_mat, 1e-6))))),
    idx_weakest      = rk_fn(do.call(pmin, as.data.frame(C_mat))),
    idx_pca_concepts = rk_fn(pc$score),
    idx_3c_additive  = rk_fn(rowMeans(C3_mat)),
    idx_3c_bundle    = rk_fn(exp(rowMeans(log(pmax(C3_mat, 1e-6)))))
  )
}

# Compute 5-concept & composite index ranks strictly on the CHIRPS Global Sample
u8 <- units[has_all8 & !is.na(chirps_p99_mm) & !is.na(chirps_rl10_mm)]
log_step("CHIRPS Global Sample units with all 8 index covariates: ", nrow(u8))
u8_idx <- cbind(u8[, .(climate_country, region_id)], build_index_cols(u8))
units <- merge(units, u8_idx, by = c("climate_country", "region_id"), all.x = TRUE)
rm(u8, u8_idx, u_ch_dedup); invisible(gc())

# ==============================================================================
# BLOCK 1: Daily Cross-Product Confirmation (ERA5-Land vs. CHIRPS +-1d)
# ==============================================================================
log_step("--- BLOCK 1: Daily cross-product confirmation (CHIRPS Global Sample) ---")

sum_files <- list.files(file.path(PROC_DIR, "confirmed_daily_summaries"),
                        pattern = "_daily_confirm_summary\\.csv$", full.names = TRUE)
sum_files <- sum_files[file.info(sum_files)$size > 10]
dsum <- rbindlist(lapply(sum_files, fread), fill = TRUE)

agg_buckets <- function(dt, sample_label) {
  ag <- dt[, .(
    n_days     = sum(n_days),
    n_ep_main  = sum(n_ep_main),
    n_ep_local = sum(n_ep_local),
    n_ep_broad = sum(n_ep_broad)
  ), by = .(regime, period, bucket_code, bucket)]
  ag[, `:=`(
    sample          = sample_label,
    onset_main_pct  = 100 * n_ep_main / n_days,
    onset_local_pct = 100 * n_ep_local / n_days,
    is_era5_bucket  = (grepl("^abs_", regime) & bucket_code %in% c(1L, 2L, 4L)) |
                      (!grepl("^abs_", regime) & bucket_code %in% c(1L, 3L))
  )]
  ag[, era5_event_days := sum(n_days[is_era5_bucket]), by = .(regime, period)]
  ag[, share_of_era5_pct := fifelse(
    era5_event_days > 0 & is_era5_bucket,
    100 * n_days / era5_event_days, NA_real_
  )]
  ag[, is_era5_bucket := NULL]
  setorder(ag, regime, period, bucket_code)
  ag
}

tab10a <- rbindlist(list(
  agg_buckets(dsum, "All 20 CHIRPS countries"),
  agg_buckets(dsum[climate_country %in% c("COL", "ECU", "CRI")], "Tropical Cordillera (COL + ECU + CRI)"),
  agg_buckets(dsum[climate_country %in% c("COL", "ECU")], "Andean countries (COL + ECU)"),
  agg_buckets(dsum[!climate_country %in% c("COL", "ECU", "CRI")], "All CHIRPS countries excl. COL, ECU & CRI")
), use.names = TRUE)
fwrite(tab10a, file.path(DIR_TAB, "tab10a_daily_confirm_buckets.csv"))

c100 <- dsum[regime == "abs_100mm" & period %in% c("2000-2025", "2020-2025")]
c100_wide <- c100[, .(
  neither_days      = sum(n_days[bucket_code == 0L]),
  era5_phantom_days = sum(n_days[bucket_code == 1L]),
  era5_mod_days     = sum(n_days[bucket_code == 2L]),
  chirps_only_days  = sum(n_days[bucket_code == 3L]),
  confirmed_days    = sum(n_days[bucket_code == 4L]),
  ep_era5_phantom   = sum(n_ep_main[bucket_code == 1L]),
  ep_era5_mod       = sum(n_ep_main[bucket_code == 2L]),
  ep_chirps_only    = sum(n_ep_main[bucket_code == 3L]),
  ep_confirmed      = sum(n_ep_main[bucket_code == 4L])
), by = .(climate_country, period)]
c100_wide[, `:=`(
  era5_total_days       = era5_phantom_days + era5_mod_days + confirmed_days,
  era5_confirm_pct      = fifelse(era5_phantom_days + era5_mod_days + confirmed_days > 0,
                                  100 * confirmed_days / (era5_phantom_days + era5_mod_days + confirmed_days), NA_real_),
  era5_phantom_pct      = fifelse(era5_phantom_days + era5_mod_days + confirmed_days > 0,
                                  100 * era5_phantom_days / (era5_phantom_days + era5_mod_days + confirmed_days), NA_real_),
  onset_era5_phan_pct   = fifelse(era5_phantom_days > 0, 100 * ep_era5_phantom / era5_phantom_days, NA_real_),
  onset_era5_mod_pct    = fifelse(era5_mod_days > 0,     100 * ep_era5_mod / era5_mod_days, NA_real_),
  onset_chirps_only_pct = fifelse(chirps_only_days > 0,  100 * ep_chirps_only / chirps_only_days, NA_real_),
  onset_confirmed_pct   = fifelse(confirmed_days > 0,    100 * ep_confirmed / confirmed_days, NA_real_)
)]
setorder(c100_wide, period, -era5_total_days)
fwrite(c100_wide, file.path(DIR_TAB, "tab10b_country_confirm_rates.csv"))

log_step("Running exact within-(unit x ym) daily fepois on cross-product buckets...")
sd_act <- open_dataset(file.path(PROC_DIR, "strata_daily")) |>
  filter(is_active_stratum == 1L & !is.na(prcp_era5) & !is.na(prcp_chirps)) |>
  select(
    climate_country, region_id, year, month, episode_main, episode_local,
    prcp_era5, prcp_era5_lag1, prcp_era5_lead1,
    prcp_chirps, prcp_chirps_lag1, prcp_chirps_lead1
  ) |>
  collect() |>
  as.data.table()

u_thr <- units[, .(
  climate_country, region_id, cluster_int,
  e_p999 = pmax(p999_mm, 20), e_rl10 = pmax(rl10_mm, 20),
  c_p999 = pmax(chirps_p999_mm, 20), c_rl10 = pmax(chirps_rl10_mm, 20)
)]
sd_act <- merge(sd_act, u_thr, by = c("climate_country", "region_id"), all.x = TRUE)
sd_act[, `:=`(
  pe_pm1 = pmax(prcp_era5_lag1, prcp_era5, prcp_era5_lead1, na.rm = TRUE),
  pc_pm1 = pmax(prcp_chirps_lag1, prcp_chirps, prcp_chirps_lead1, na.rm = TRUE)
)]
sd_act[, unit_ym := .GRP, by = .(climate_country, region_id, year, month)]
sd_act[, c("prcp_era5_lag1", "prcp_era5_lead1", "prcp_chirps_lag1", "prcp_chirps_lead1") := NULL]

make_abs_bucket <- function(pe, pc, pe_pm1, pc_pm1, T_val) {
  e_hi <- pe >= T_val
  c_hi <- pc >= T_val
  conf <- (e_hi & pc_pm1 >= T_val) | (c_hi & pe_pm1 >= T_val)
  e_on <- e_hi & !conf
  c_on <- c_hi & !conf & !e_on
  b <- integer(length(pe))
  b[e_on & pc_pm1 < 25]  <- 1L
  b[e_on & pc_pm1 >= 25] <- 2L
  b[c_on]                <- 3L
  b[conf]                <- 4L
  b
}

make_rel_bucket <- function(pe, pc, pe_pm1, pc_pm1, eth, cth) {
  e_hi <- pe > eth
  c_hi <- pc > cth
  conf <- (e_hi & pc_pm1 > cth) | (c_hi & pe_pm1 > eth)
  e_on <- e_hi & !conf
  c_on <- c_hi & !conf & !e_on
  b <- integer(length(pe))
  b[e_on] <- 1L
  b[c_on] <- 2L
  b[conf] <- 3L
  b
}

sd_act[, b80   := make_abs_bucket(prcp_era5, prcp_chirps, pe_pm1, pc_pm1, 80)]
sd_act[, b100  := make_abs_bucket(prcp_era5, prcp_chirps, pe_pm1, pc_pm1, 100)]
sd_act[!is.na(e_p999) & !is.na(c_p999), bp999 := make_rel_bucket(prcp_era5, prcp_chirps, pe_pm1, pc_pm1, e_p999, c_p999)]
sd_act[!is.na(e_rl10) & !is.na(c_rl10), brl10 := make_rel_bucket(prcp_era5, prcp_chirps, pe_pm1, pc_pm1, e_rl10, c_rl10)]

abs_b_map <- c(
  "0" = "Neither >= T (ref)",
  "1" = "ERA5-only phantom (CHIRPS +-1d < 25 mm)",
  "2" = "ERA5-only moderate (CHIRPS +-1d 25..T mm)",
  "3" = "CHIRPS-only (ERA5 +-1d < T)",
  "4" = "Confirmed by both (+-1d)"
)
rel_b_map <- c(
  "0" = "Neither > threshold (ref)",
  "1" = "ERA5-only unconfirmed",
  "2" = "CHIRPS-only unconfirmed",
  "3" = "Confirmed by both (+-1d)"
)

run_daily_bucket_pois <- function(dt, b_col, b_map, spec_label, lhs = "episode_main") {
  sub <- dt[!is.na(get(b_col))]
  m <- fepois(as.formula(paste0(lhs, " ~ i(", b_col, ", ref = 0) | unit_ym")),
              data = sub, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct <- as.data.table(coeftable(m), keep.rownames = "term")
  setnames(ct, c("term", "log_rr", "se", "tval", "pval"))
  ct[, bucket_code := as.integer(sub(paste0("^", b_col, "::"), "", term))]
  ref <- data.table(term = "ref", log_rr = 0, se = 0, tval = NA_real_, pval = NA_real_, bucket_code = 0L)
  out <- rbind(ref, ct, fill = TRUE)[order(bucket_code)]
  out[, `:=`(
    spec = spec_label, bucket = b_map[as.character(bucket_code)],
    rr = exp(log_rr), rr_lo = exp(log_rr - 1.96 * se), rr_hi = exp(log_rr + 1.96 * se),
    n_active_obs = nobs(m)
  )]
  rm(m, sub); invisible(gc())
  out
}

tab10c <- rbindlist(list(
  run_daily_bucket_pois(sd_act, "b80",   abs_b_map, "Daily >= 80 mm (All CHIRPS countries)"),
  run_daily_bucket_pois(sd_act, "b100",  abs_b_map, "Daily >= 100 mm (All CHIRPS countries)"),
  run_daily_bucket_pois(sd_act[climate_country %in% c("COL", "ECU", "CRI")], "b100", abs_b_map, "Daily >= 100 mm (COL + ECU + CRI)"),
  run_daily_bucket_pois(sd_act[!climate_country %in% c("COL", "ECU", "CRI")], "b100", abs_b_map, "Daily >= 100 mm (Excl. COL, ECU & CRI)"),
  run_daily_bucket_pois(sd_act, "bp999", rel_b_map, "Daily > local p99.9 (>=20 mm, All CHIRPS)"),
  run_daily_bucket_pois(sd_act, "brl10", rel_b_map, "Daily > local 1-in-10-yr (>=20 mm, All CHIRPS)")
), use.names = TRUE)
fwrite(tab10c, file.path(DIR_TAB, "tab10c_daily_confirm_fepois.csv"))
rm(sd_act); invisible(gc())
log_step("Block 1 complete.")

# ==============================================================================
# BLOCK 2: Monthly Flood Horse-Race Across Candidate Rainfall Specifications
# ==============================================================================
log_step("--- BLOCK 2: Monthly flood horse-race across candidate rainfall specs ---")

m_base_dt <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
  select(
    climate_country, region_id, year, month,
    episodes_main, any_episode_main,
    tmean_c, upstream_pop_p1,
    days_gt_50mm, days_gt_100mm,
    days_gt_p95_f20, days_gt_p99_f20, days_gt_p999_f20, days_gt_rl10,
    chirps_days_gt_100mm
  ) |>
  collect() |>
  as.data.table()

m_conf_dt <- open_dataset(file.path(PROC_DIR, "confirmed_monthly_by_country")) |>
  collect() |>
  as.data.table()

mon <- merge(m_base_dt, m_conf_dt, by = c("climate_country", "region_id", "year", "month"))
rm(m_base_dt, m_conf_dt); invisible(gc())

u_keep <- intersect(
  c("climate_country", "region_id", "fe_adm1", "cluster_int",
    "c_poor", "c_urban", "c_coastal", "c_riverine", "c_unaccustomed",
    "idx_additive", "idx_bundle", "idx_weakest", "idx_pca_concepts",
    "idx_3c_additive", "idx_3c_bundle",
    "grp_upc", "grp_rich_uc", "grp_upr", "grp_rural_poor"),
  names(units)
)
mon <- merge(mon, units[, ..u_keep], by = c("climate_country", "region_id"), all.x = TRUE)
mon[is.na(fe_adm1) | !nzchar(fe_adm1), fe_adm1 := climate_country]

mon[, sd_up := sd(upstream_pop_p1, na.rm = TRUE), by = .(climate_country, region_id)]
mon[!is.na(sd_up) & sd_up > 0, z_upstream := (upstream_pop_p1 - mean(upstream_pop_p1, na.rm = TRUE)) / sd_up,
    by = .(climate_country, region_id)]
mon[, era5_mod_days100 := pmax(0, era5_only_days100 - era5_phantom_days100)]

common_ok <- !is.na(mon$tmean_c) & !is.na(mon$days_gt_p99_f20) & !is.na(mon$days_gt_rl10) &
  !is.na(mon$chirps_days_gt_p99_f20) & !is.na(mon$chirps_days_gt_rl10) &
  !is.na(mon$agree_days100) & !is.na(mon$era5_poly_1) & !is.na(mon$chirps_poly_1)
mon_c <- mon[common_ok]
rm(mon); invisible(gc())

mon_c[, unit_moy := .GRP, by = .(climate_country, region_id, month)]
mon_c[, adm1_ym  := .GRP, by = .(climate_country, fe_adm1, year, month)]
mon_c[, any_ep_pct := 100 * as.numeric(any_episode_main)]

log_step("CHIRPS Global Sample monthly flood panel: ", format(nrow(mon_c), big.mark = ","),
         " unit-months across ", uniqueN(mon_c$climate_country), " countries.")

m_null <- fepois(episodes_main ~ tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
                 data = mon_c, notes = FALSE, lean = TRUE)
ll_null <- as.numeric(logLik(m_null))
rm(m_null); invisible(gc())

eval_scalar_spec <- function(dt, col, label, family_grp) {
  m_lpm <- feols(as.formula(paste0("any_ep_pct ~ ", col, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                 data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_lpm_20 <- feols(as.formula(paste0("any_ep_pct ~ ", col, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                    data = dt[year >= 2020L], cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_lpm_upc <- feols(as.formula(paste0("any_ep_pct ~ ", col, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                     data = dt[grp_upc %in% TRUE & year >= 2020L], cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_poi <- fepois(as.formula(paste0("episodes_main ~ ", col, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                  data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  ct_l <- coeftable(m_lpm); ct_l20 <- coeftable(m_lpm_20); ct_upc <- coeftable(m_lpm_upc); ct_p <- coeftable(m_poi)
  dll  <- as.numeric(logLik(m_poi)) - ll_null
  ev_yr <- 12 * mean(dt[[col]], na.rm = TRUE)
  rm(m_lpm, m_lpm_20, m_lpm_upc, m_poi); invisible(gc())

  data.table(
    spec_id = col, family = family_grp, label = label, events_per_unit_yr = ev_yr,
    lpm_pp_all = ct_l[col, 1], lpm_se_all = ct_l[col, 2],
    lpm_pp_2020_25 = ct_l20[col, 1], lpm_se_2020_25 = ct_l20[col, 2],
    lpm_pp_upc_20 = ct_upc[col, 1], lpm_se_upc_20 = ct_upc[col, 2],
    pois_log_rr = ct_p[col, 1], pois_se = ct_p[col, 2],
    pois_t = ct_p[col, 3], pois_rr = exp(ct_p[col, 1]), delta_loglik = dll
  )
}

eval_cubic_spec <- function(dt, prefix, x_mm, label, family_grp, drop_col_ecu = FALSE) {
  d <- if (drop_col_ecu) dt[!climate_country %in% c("COL", "ECU")] else dt
  pcols <- paste0(prefix, "_poly_", 1:3)
  rhs <- paste(c(pcols, "tmean_c", "I(tmean_c^2)"), collapse = " + ")
  w_x <- setNames((x_mm / 100)^(1:3), pcols)

  m_lpm <- feols(as.formula(paste0("any_ep_pct ~ ", rhs, " | unit_moy + adm1_ym")),
                 data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_lpm_20 <- feols(as.formula(paste0("any_ep_pct ~ ", rhs, " | unit_moy + adm1_ym")),
                    data = d[year >= 2020L], cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_lpm_upc <- feols(as.formula(paste0("any_ep_pct ~ ", rhs, " | unit_moy + adm1_ym")),
                     data = d[grp_upc %in% TRUE & year >= 2020L], cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_poi <- fepois(as.formula(paste0("episodes_main ~ ", rhs, " | unit_moy + adm1_ym")),
                  data = d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  lc_l <- lincomb_vec(coef(m_lpm), vcov(m_lpm), w_x, scale = 1)
  lc_l20 <- lincomb_vec(coef(m_lpm_20), vcov(m_lpm_20), w_x, scale = 1)
  lc_upc <- lincomb_vec(coef(m_lpm_upc), vcov(m_lpm_upc), w_x, scale = 1)
  lc_p <- lincomb_vec(coef(m_poi), vcov(m_poi), w_x, scale = 1)
  dll <- if (!drop_col_ecu) as.numeric(logLik(m_poi)) - ll_null else NA_real_
  rm(m_lpm, m_lpm_20, m_lpm_upc, m_poi); invisible(gc())

  data.table(
    spec_id = paste0(prefix, "_cubic_", x_mm, if (drop_col_ecu) "_nocol" else ""),
    family = family_grp, label = label, events_per_unit_yr = NA_real_,
    lpm_pp_all = lc_l$est, lpm_se_all = lc_l$se,
    lpm_pp_2020_25 = lc_l20$est, lpm_se_2020_25 = lc_l20$se,
    lpm_pp_upc_20 = lc_upc$est, lpm_se_upc_20 = lc_upc$se,
    pois_log_rr = lc_p$est, pois_se = lc_p$se,
    pois_t = lc_p$est / lc_p$se, pois_rr = exp(lc_p$est), delta_loglik = dll
  )
}

tab11a <- rbindlist(list(
  eval_scalar_spec(mon_c, "days_gt_p95_f20",         "ERA5 > p95 (>=20 mm)",                "1. Routine percentiles"),
  eval_scalar_spec(mon_c, "days_gt_p99_f20",         "ERA5 > p99 (>=20 mm, index default)", "1. Routine percentiles"),
  eval_scalar_spec(mon_c, "chirps_days_gt_p99_f20",  "CHIRPS > p99 (>=20 mm)",              "1. Routine percentiles"),
  eval_scalar_spec(mon_c, "days_gt_p999_f20",        "ERA5 > p99.9 (>=20 mm)",              "2. Local tail / return period"),
  eval_scalar_spec(mon_c, "chirps_days_gt_p999_f20", "CHIRPS > p99.9 (>=20 mm)",            "2. Local tail / return period"),
  eval_scalar_spec(mon_c, "agree_days_p999",         "Confirmed > p99.9 (both +-1d)",       "2. Local tail / return period"),
  eval_scalar_spec(mon_c, "days_gt_rl10",            "ERA5 > 1-in-10-yr (RL10)",            "2. Local tail / return period"),
  eval_scalar_spec(mon_c, "chirps_days_gt_rl10",     "CHIRPS > 1-in-10-yr (RL10)",          "2. Local tail / return period"),
  eval_scalar_spec(mon_c, "agree_days_rl10",         "Confirmed > 1-in-10-yr (both +-1d)",  "2. Local tail / return period"),
  eval_scalar_spec(mon_c, "days_gt_100mm",           "ERA5 >= 100 mm day",                  "3. Absolute deluge thresholds"),
  eval_scalar_spec(mon_c, "era5_only_days100",       "ERA5-only unconfirmed >= 100 mm",     "3. Absolute deluge thresholds"),
  eval_scalar_spec(mon_c, "chirps_days_gt_100mm",    "CHIRPS >= 100 mm day",                "3. Absolute deluge thresholds"),
  eval_scalar_spec(mon_c, "agree_days80",            "Confirmed >= 80 mm (both +-1d)",      "3. Absolute deluge thresholds"),
  eval_scalar_spec(mon_c, "agree_days100",           "Confirmed >= 100 mm (both +-1d)",     "3. Absolute deluge thresholds"),
  eval_cubic_spec(mon_c,  "era5",   100, "ERA5 cubic (one 100-mm day)",              "4. Daily cubic polynomials", FALSE),
  eval_cubic_spec(mon_c,  "era5",   150, "ERA5 cubic (one 150-mm day, full sample)", "4. Daily cubic polynomials", FALSE),
  eval_cubic_spec(mon_c,  "era5",   150, "ERA5 cubic (one 150-mm day, no COL/ECU)",  "4. Daily cubic polynomials", TRUE),
  eval_cubic_spec(mon_c,  "chirps", 100, "CHIRPS cubic (one 100-mm day)",            "4. Daily cubic polynomials", FALSE),
  eval_cubic_spec(mon_c,  "chirps", 150, "CHIRPS cubic (one 150-mm day)",            "4. Daily cubic polynomials", FALSE)
), use.names = TRUE)
fwrite(tab11a, file.path(DIR_TAB, "tab11a_monthly_rain_horserace.csv"))

run_joint_mon <- function(dt, rhs_vars, model_label) {
  rhs <- paste(c(rhs_vars, "tmean_c", "I(tmean_c^2)"), collapse = " + ")
  m_l <- feols(as.formula(paste0("any_ep_pct ~ ", rhs, " | unit_moy + adm1_ym")),
               data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_p <- fepois(as.formula(paste0("episodes_main ~ ", rhs, " | unit_moy + adm1_ym")),
                data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  cl <- coeftable(m_l); cp <- coeftable(m_p)
  rm(m_l, m_p); invisible(gc())
  data.table(
    model = model_label, term = rhs_vars,
    lpm_pp_all = cl[rhs_vars, 1], lpm_se_all = cl[rhs_vars, 2],
    pois_log_rr = cp[rhs_vars, 1], pois_se = cp[rhs_vars, 2],
    pois_t = cp[rhs_vars, 3], pois_rr = exp(cp[rhs_vars, 1])
  )
}

tab11b <- rbindlist(list(
  run_joint_mon(mon_c, c("agree_days100", "chirps_only_days100", "era5_mod_days100", "era5_phantom_days100"),
                "1. Joint >= 100 mm decomposition"),
  run_joint_mon(mon_c, c("agree_days_rl10", "chirps_only_rl10", "era5_only_rl10"),
                "2. Joint > 1-in-10-yr (RL10) decomposition"),
  run_joint_mon(mon_c[!is.na(z_upstream)], c("agree_days100", "chirps_only_days100", "era5_only_days100", "z_upstream"),
                "3. Joint >= 100 mm + Upstream Routed Flow"),
  run_joint_mon(mon_c[!is.na(z_upstream)], c("agree_days_rl10", "chirps_only_rl10", "era5_only_rl10", "z_upstream"),
                "4. Joint > RL10 + Upstream Routed Flow")
), use.names = TRUE)
fwrite(tab11b, file.path(DIR_TAB, "tab11b_monthly_confirm_joint.csv"))
log_step("Block 2 complete.")

# ==============================================================================
# BLOCK 3: Flood Conversion Across Index Concepts & Target Terrain Profiles
# ==============================================================================
log_step("--- BLOCK 3: Index concepts, composite schemes & terrain profiles -> Floods ---")

mon_idx <- mon_c[!is.na(c_poor)]
n_idx_units <- uniqueN(mon_idx[, .(climate_country, region_id)])
log_step("CHIRPS Global Sample index-estimation units: ", n_idx_units, " across ",
         uniqueN(mon_idx$climate_country), " countries (N = ", format(nrow(mon_idx), big.mark = ","), ").")
rm(mon_c); invisible(gc())

CONCEPT_COLS <- c("c_poor", "c_urban", "c_coastal", "c_riverine", "c_unaccustomed")
INDEX_COLS   <- c("idx_additive", "idx_bundle", "idx_weakest", "idx_pca_concepts",
                  "idx_3c_additive", "idx_3c_bundle")
for (cc in c(CONCEPT_COLS, INDEX_COLS)) {
  mon_idx[, (paste0("z_", cc)) := get(cc) - 0.5]
}

s1_exposures <- list(
  list(col = "days_gt_p99_f20", label = "ERA5 > p99 (>=20 mm)"),
  list(col = "days_gt_50mm",    label = "ERA5 > 50 mm (fixed mm)"),
  list(col = "agree_days100",   label = "Confirmed >= 100 mm (+-1d)"),
  list(col = "agree_days_rl10", label = "Confirmed > 1-in-10-yr (+-1d)")
)
s1_targets <- c(
  c_poor           = "Concept: Poor (-log GDPpc)",
  c_urban          = "Concept: Urban (PC1 share, density, built)",
  c_coastal        = "Concept: Coastal (pop < 10m)",
  c_riverine       = "Concept: Riverine (pop < 5m HAND)",
  c_unaccustomed   = "Concept: Unaccustomed (PC1 low rain / wettest day)",
  idx_additive     = "5-Concept Index: Additive",
  idx_bundle       = "5-Concept Index: Bundle (geo. mean)",
  idx_weakest      = "5-Concept Index: Weakest link",
  idx_pca_concepts = "5-Concept Index: PCA",
  idx_3c_additive  = "3-Concept Flood Index (Poor+Urban+LowLying): Additive",
  idx_3c_bundle    = "3-Concept Flood Index (Poor+Urban+LowLying): Bundle"
)

s1_rows <- list()
for (ex in s1_exposures) {
  ecol <- ex$col
  for (tg in names(s1_targets)) {
    ztg <- paste0("z_", tg)
    iterm <- paste0(ecol, ":", ztg)
    m_l <- feols(as.formula(paste0("any_ep_pct ~ ", ecol, " + ", iterm, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                 data = mon_idx, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
    m_p <- fepois(as.formula(paste0("episodes_main ~ ", ecol, " + ", iterm, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                  data = mon_idx, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
    cl <- coeftable(m_l); cp <- coeftable(m_p)
    rm(m_l, m_p)
    s1_rows[[length(s1_rows) + 1L]] <- data.table(
      mode = "1D marginal", exposure = ex$label, exp_col = ecol,
      target_id = tg, target_label = s1_targets[[tg]], n_units = n_idx_units,
      lpm_base_pp = cl[ecol, 1], lpm_slope_pp = cl[iterm, 1], lpm_slope_se = cl[iterm, 2], lpm_slope_p = cl[iterm, 4],
      pois_base = cp[ecol, 1], pois_slope = cp[iterm, 1], pois_slope_se = cp[iterm, 2], pois_slope_p = cp[iterm, 4]
    )
  }

  j_iterms <- paste0(ecol, ":z_", CONCEPT_COLS)
  rhs_j <- paste(c(ecol, j_iterms, "tmean_c", "I(tmean_c^2)"), collapse = " + ")
  mj_l <- feols(as.formula(paste0("any_ep_pct ~ ", rhs_j, " | unit_moy + adm1_ym")),
                data = mon_idx, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  mj_p <- fepois(as.formula(paste0("episodes_main ~ ", rhs_j, " | unit_moy + adm1_ym")),
                 data = mon_idx, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  cl_j <- coeftable(mj_l); cp_j <- coeftable(mj_p)
  rm(mj_l, mj_p); invisible(gc())
  for (tg in CONCEPT_COLS) {
    iterm <- paste0(ecol, ":z_", tg)
    s1_rows[[length(s1_rows) + 1L]] <- data.table(
      mode = "5-concept joint", exposure = ex$label, exp_col = ecol,
      target_id = tg, target_label = s1_targets[[tg]], n_units = n_idx_units,
      lpm_base_pp = cl_j[ecol, 1], lpm_slope_pp = cl_j[iterm, 1], lpm_slope_se = cl_j[iterm, 2], lpm_slope_p = cl_j[iterm, 4],
      pois_base = cp_j[ecol, 1], pois_slope = cp_j[iterm, 1], pois_slope_se = cp_j[iterm, 2], pois_slope_p = cp_j[iterm, 4]
    )
  }
}
fwrite(rbindlist(s1_rows), file.path(DIR_TAB, "tab12a_index_concepts_stage1.csv"))

prof_defs <- list(
  list(id = "grp_rich_uc",    label = "Rich Urban-Coastal (>$11k)"),
  list(id = "grp_upc",        label = "Urban-Poor-Coastal (UPC)"),
  list(id = "grp_upr",        label = "Urban-Poor-Riverine (HAND<5m)"),
  list(id = "grp_rural_poor", label = "Rural Poor")
)
p_rows <- list()
for (pr in prof_defs) {
  sub_p <- mon_idx[get(pr$id) %in% TRUE]
  n_u <- uniqueN(sub_p[, .(climate_country, region_id)])
  if (n_u < 20L) next
  for (ex in list(
    list(col = "days_gt_p99_f20",        label = "ERA5 > p99 (>=20 mm)"),
    list(col = "chirps_days_gt_p99_f20", label = "CHIRPS > p99 (>=20 mm)"),
    list(col = "agree_days100",          label = "Confirmed >= 100 mm (+-1d)"),
    list(col = "agree_days_rl10",        label = "Confirmed > 1-in-10-yr (+-1d)")
  )) {
    ecol <- ex$col
    ml <- feols(as.formula(paste0("any_ep_pct ~ ", ecol, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                data = sub_p, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
    mp <- fepois(as.formula(paste0("episodes_main ~ ", ecol, " + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym")),
                 data = sub_p, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
    cl <- coeftable(ml); cp <- coeftable(mp)
    p_rows[[length(p_rows) + 1L]] <- data.table(
      profile_id = pr$id, profile_label = pr$label, n_units = n_u,
      exposure = ex$label, exp_col = ecol,
      events_per_unit_yr = 12 * mean(sub_p[[ecol]], na.rm = TRUE),
      lpm_pp_all = cl[ecol, 1], lpm_se_all = cl[ecol, 2],
      pois_log_rr = cp[ecol, 1], pois_se = cp[ecol, 2], pois_rr = exp(cp[ecol, 1])
    )
    rm(ml, mp)
  }
}
fwrite(rbindlist(p_rows), file.path(DIR_TAB, "tab12b_index_profiles_stage1.csv"))
rm(mon_idx); invisible(gc())
log_step("All flood-validation & index-covariate regressions completed successfully!")
