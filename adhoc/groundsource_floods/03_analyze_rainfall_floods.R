#!/usr/bin/env Rscript
# ==============================================================================
# 03_analyze_rainfall_floods.R
#
# Core econometric evaluation of how daily and monthly rainfall drive reported
# floods in Google Research's Groundsource catalog (2000-2025) across the Full
# Sample (21 countries, 19,913 administrative units, 188.3M admin-days).
#
# Outputs written via adhoc/_common.R `out_dirs("groundsource_floods")`:
#   - Data   : unit_crosswalk_and_traits.parquet, analysis_headline_facts.csv
#   - Tables : tab01_country_summary.csv, tab01b_annual_flood_trends.csv,
#              tab02a_daily_mm_bins.csv, tab02b_daily_relative_thresholds.csv,
#              tab03a_distributed_lags.csv, tab03b_antecedent_moisture.csv,
#              tab05a_urban_unconditional_curves.csv,
#              tab05b_heterogeneity_fepois_interactions.csv,
#              tab06a_monthly_extreme_measures.csv,
#              tab06b_local_rain_vs_upstream_flow.csv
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

data.table::setDTthreads(N_CORES)
suppressWarnings(fixest::setFixest_nthreads(1L))

dirs <- out_dirs("groundsource_floods")
DIR_DATA <- dirs$data
DIR_TAB  <- dirs$tab

PROC_DIR <- Sys.getenv(
  "GROUNDSOURCE_PROC_DIR",
  unset = "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)
CLIMATE_ROOT <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL"
PANEL_FILE <- file.path(
  "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
  "panel_update/reg_panels/precip_het_panel.rds"
)

pct_rank <- function(x) {
  n_ok <- sum(!is.na(x))
  if (n_ok == 0L) return(rep(NA_real_, length(x)))
  (rank(x, ties.method = "average", na.last = "keep") - 0.5) / n_ok
}

mm_labels <- c("0-0.1\n(dry)", "0.1-5", "5-10", "10-25", "25-50", "50-75", "75-100", "100-150", "150+")
rel_labels <- c("<= p95\n(or <=10mm)", "p95-p99\n(>10mm)", "p99-p99.9\n(>20mm)",
                "p99.9-RL10\n(>20mm)", "> 1-in-10-yr\n(& >p99.9)")
mm_edges <- c(-Inf, 0.1, 5, 10, 25, 50, 75, 100, 150, Inf)

extract_i_coefs <- function(ct, prefix, levels_vec) {
  dt <- copy(ct)
  setnames(dt, c("term", "est", "se", "tval", "pval"))
  dt[, bin := as.integer(sub(paste0("^", prefix, "::"), "", term))]
  ref_row <- data.table(term = "ref", est = 0, se = 0, tval = NA_real_, pval = NA_real_, bin = 0L)
  out <- rbind(ref_row, dt, fill = TRUE)[order(bin)]
  out[, label := factor(levels_vec[bin + 1L], levels = levels_vec)]
  out[, `:=`(rr = exp(est), rr_lo = exp(est - 1.96 * se), rr_hi = exp(est + 1.96 * se))]
  out
}

# ==============================================================================
# 0. Build canonical unit crosswalk + vulnerability traits table
# ==============================================================================
message("Building region_id -> admin_code crosswalk and loading panel traits...")

cf <- fread(file.path(REPO_ROOT, "1_data/panel_build/country_files.csv"), colClasses = "character")[iso != "RWA"]
cf[climate_country == "BRA_STABLE", climate_country := "BRA"]

cw <- fread(file.path(CLIMATE_ROOT, "combined/era5land_to_global_panel_crosswalk.csv"), colClasses = "character")
cw <- unique(cw[
  match_status == "matched" & !panel_iso %in% c(cf$iso, "RWA"),
  .(
    climate_country,
    region_id,
    iso = panel_iso,
    admin_code = paste(panel_iso, paste(fcoalesce(panel_adm1_id, ""), fcoalesce(panel_adm2_id, ""), sep = "_"), sep = "_")
  )
])

thr_all <- open_dataset(file.path(PROC_DIR, "thresholds_by_country")) |>
  collect() |>
  as.data.table()

adm_sum_files <- list.files(file.path(PROC_DIR, "admin_summaries"), pattern = "_admin_flood_summary\\.csv$", full.names = TRUE)
adm_sum <- rbindlist(lapply(adm_sum_files, fread, colClasses = list(character = c("climate_country", "region_id"))))

new_units <- unique(adm_sum[climate_country %in% cf$climate_country, .(climate_country, region_id)])
new_units <- merge(new_units, cf[, .(climate_country, iso)], by = "climate_country")
new_units[, admin_code := paste(iso, substring(region_id, nchar(climate_country) + 2L), sep = "_")]

unit_key <- rbind(cw, new_units, use.names = TRUE)
unit_key <- unit_key[!duplicated(unit_key[, .(climate_country, region_id)])]

units <- merge(adm_sum, thr_all, by = c("climate_country", "region_id"), all.x = TRUE)
units <- merge(units, unit_key, by = c("climate_country", "region_id"), all.x = TRUE)
units[is.na(iso), iso := climate_country]

if (file.exists(PANEL_FILE)) {
  message("Reading vulnerability traits from ", PANEL_FILE)
  pan_raw <- as.data.table(readRDS(PANEL_FILE))
  trait_cols <- intersect(
    c("urban_share", "log_gdppc", "pop_density", "built_share_pop",
      "share_pop_elev_lt_10m", "hand_pop_lt_5m", "baseline_prcp_mm", "wettest_day_mm"),
    names(pan_raw)
  )
  adm1_col <- intersect(c("fe_adm1", "adm1_code"), names(pan_raw))[1]
  cgrp_col <- intersect(c("country_group", "iso"), names(pan_raw))[1]
  pan_u <- pan_raw[, c(
    list(
      fe_adm1 = if (!is.na(adm1_col)) as.character(first(na.omit(get(adm1_col)))) else NA_character_,
      country_group = if (!is.na(cgrp_col)) as.character(first(na.omit(get(cgrp_col)))) else NA_character_
    ),
    lapply(.SD, function(z) mean(as.numeric(z), na.rm = TRUE))
  ), by = admin_code, .SDcols = trait_cols]
  for (tc in trait_cols) pan_u[is.nan(get(tc)), (tc) := NA_real_]
  units <- merge(units, pan_u, by = "admin_code", all.x = TRUE)
  rm(pan_raw, pan_u); invisible(gc())
} else {
  warning("PANEL_FILE not found; skipping panel trait merge.")
  units[, `:=`(fe_adm1 = NA_character_, country_group = NA_character_)]
}

units[, country_grp := fifelse(!is.na(country_group) & nzchar(country_group), country_group, climate_country)]
units[, cluster_id := fifelse(!is.na(fe_adm1) & nzchar(fe_adm1), paste0(country_grp, "_", fe_adm1), climate_country)]
units[, cluster_int := .GRP, by = cluster_id]

for (v in intersect(c("urban_share", "hand_pop_lt_5m", "log_gdppc", "wettest_day_mm",
                      "built_share_pop", "pop_density", "share_pop_elev_lt_10m", "baseline_prcp_mm"), names(units))) {
  units[, (paste0("rk_", v)) := pct_rank(get(v)), by = country_grp]
}
if ("rk_urban_share" %in% names(units)) {
  units[, urban_group := fcase(
    is.na(rk_urban_share), NA_character_,
    rk_urban_share < 1 / 3, "Low urban (bottom 1/3)",
    rk_urban_share < 2 / 3, "Mid urban (middle 1/3)",
    default = "High urban (top 1/3)"
  )]
}

write_parquet(units, file.path(DIR_DATA, "unit_crosswalk_and_traits.parquet"))
message("Units table built: ", nrow(units), " climate regions across ", uniqueN(units$climate_country), " country maps.")

# ==============================================================================
# 1. Coverage & Temporal Media-Reporting Diagnostics
# ==============================================================================
message("\n--- [1/5] Coverage & temporal diagnostics ---")

csum_files <- list.files(file.path(PROC_DIR, "country_summaries"), pattern = "_match_summary\\.csv$", full.names = TRUE)
ctry_match <- if (length(csum_files) > 0L) {
  rbindlist(lapply(csum_files, fread), fill = TRUE)
} else {
  fread(file.path(PROC_DIR, "country_match_summary.csv"))
}

thr_by_c <- units[, .(
  median_p99_mm = round(median(p99_mm, na.rm = TRUE), 1),
  median_rl10_mm = round(median(rl10_mm, na.rm = TRUE), 1),
  matched_panel_units = sum(!is.na(urban_share))
), by = climate_country]

tab01 <- merge(ctry_match, thr_by_c, by = "climate_country", all.x = TRUE)
tab01[, episodes_per_unit_yr := round(admin_episodes_main / (n_admins * 26), 3)]
setorder(tab01, -admin_episodes_main)
fwrite(tab01, file.path(DIR_TAB, "tab01_country_summary.csv"))

yr_matched <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
  select(year, episodes_local, episodes_main, episodes_broad) |>
  group_by(year) |>
  summarise(
    Local_50km2 = sum(episodes_local, na.rm = TRUE),
    Main_1000km2 = sum(episodes_main, na.rm = TRUE),
    Broad_5000km2 = sum(episodes_broad, na.rm = TRUE)
  ) |>
  collect() |>
  as.data.table()
setorder(yr_matched, year)
fwrite(yr_matched, file.path(DIR_TAB, "tab01b_annual_flood_trends.csv"))

# ==============================================================================
# 2. Exact Daily Rainfall -> Flood Response (188.3M Admin-Days + Exact fepois)
# ==============================================================================
message("\n--- [2/5] Daily rainfall -> flood response curves (bins & local thresholds) ---")

bins_dt <- open_dataset(file.path(PROC_DIR, "bin_counts")) |>
  collect() |>
  as.data.table()

uncond_mm <- bins_dt[, .(
  n_days = sum(n_days),
  mean_prcp_mm = sum(sum_prcp_era5) / sum(n_days),
  n_ep_main = sum(n_episode_main),
  n_ep_local = sum(n_episode_local),
  n_ep_broad = sum(n_episode_broad),
  n_active_main = sum(n_active_main)
), by = era5_mm_bin][order(era5_mm_bin)]
uncond_mm[, `:=`(
  bin_label = factor(mm_labels[era5_mm_bin + 1L], levels = mm_labels),
  prob_ep_main_pct = 100 * n_ep_main / n_days,
  prob_ep_local_pct = 100 * n_ep_local / n_days,
  prob_active_pct = 100 * n_active_main / n_days,
  rr_uncond = (n_ep_main / n_days) / (n_ep_main[era5_mm_bin == 0] / n_days[era5_mm_bin == 0])
)]

uncond_mm_2020 <- bins_dt[period == "2020-2025", .(
  n_days_2020 = sum(n_days),
  prob_ep_main_2020_pct = 100 * sum(n_episode_main) / sum(n_days)
), by = era5_mm_bin]
uncond_mm <- merge(uncond_mm, uncond_mm_2020, by = "era5_mm_bin", all.x = TRUE)

uncond_rel <- bins_dt[era5_rel_bin >= 0, .(
  n_days = sum(n_days),
  mean_prcp_mm = sum(sum_prcp_era5) / sum(n_days),
  n_ep_main = sum(n_episode_main),
  n_ep_local = sum(n_episode_local)
), by = era5_rel_bin][order(era5_rel_bin)]
uncond_rel[, `:=`(
  rel_label = factor(rel_labels[era5_rel_bin + 1L], levels = rel_labels),
  prob_ep_main_pct = 100 * n_ep_main / n_days,
  rr_uncond = (n_ep_main / n_days) / (n_ep_main[era5_rel_bin == 0] / n_days[era5_rel_bin == 0])
)]

bins_urb <- merge(
  bins_dt[, .(climate_country, region_id, era5_mm_bin, n_days, n_episode_main)],
  units[!is.na(urban_group), .(climate_country, region_id, urban_group)],
  by = c("climate_country", "region_id")
)
urb_curve <- bins_urb[, .(
  n_days = sum(n_days),
  n_ep_main = sum(n_episode_main)
), by = .(urban_group, era5_mm_bin)][order(urban_group, era5_mm_bin)]
urb_curve[, `:=`(
  bin_label = factor(mm_labels[era5_mm_bin + 1L], levels = mm_labels),
  prob_pct = 100 * n_ep_main / n_days,
  urban_group = factor(urban_group, levels = c(
    "Low urban (bottom 1/3)", "Mid urban (middle 1/3)", "High urban (top 1/3)"
  ))
)]
fwrite(urb_curve, file.path(DIR_TAB, "tab05a_urban_unconditional_curves.csv"))
rm(bins_dt, bins_urb, urb_curve); invisible(gc())

# 2A. Weighted full-panel LPM check
lpm_dt <- open_dataset(file.path(PROC_DIR, "strata_daily")) |>
  select(climate_country, region_id, year, month, sample_wt, episode_main, prcp_era5) |>
  collect() |>
  as.data.table()
lpm_dt <- merge(lpm_dt, units[, .(climate_country, region_id, cluster_int)],
                by = c("climate_country", "region_id"), all.x = TRUE)
lpm_dt[, stratum_id := .GRP, by = .(climate_country, region_id, year, month)]
lpm_dt[, era5_mm_bin := as.integer(cut(prcp_era5, breaks = mm_edges, right = FALSE, labels = FALSE)) - 1L]
lpm_dt[, c("climate_country", "region_id", "year", "month", "prcp_era5") := NULL]

m_lpm_wt <- feols(
  episode_main ~ i(era5_mm_bin, ref = 0) | stratum_id,
  data = lpm_dt, weights = ~sample_wt, cluster = ~cluster_int, notes = FALSE, lean = TRUE
)
lpm_ct <- as.data.table(coeftable(m_lpm_wt), keep.rownames = "term")
setnames(lpm_ct, c("term", "lpm_dprob", "lpm_se", "t", "p"))
lpm_ct[, era5_mm_bin := as.integer(sub("^era5_mm_bin::", "", term))]
rm(lpm_dt, m_lpm_wt); invisible(gc())

# 2B. Load ONLY active strata (is_active_stratum == 1L) via Arrow C++ pushdown
act_dt <- open_dataset(file.path(PROC_DIR, "strata_daily")) |>
  filter(is_active_stratum == 1L) |>
  select(
    climate_country, region_id, year, month,
    episode_main, episode_local, episode_broad,
    prcp_era5, prcp_era5_3d, prcp_era5_prev7d,
    prcp_era5_lead10, prcp_era5_lead9, prcp_era5_lead8, prcp_era5_lead7, prcp_era5_lead6,
    prcp_era5_lead5, prcp_era5_lead4, prcp_era5_lead3, prcp_era5_lead2, prcp_era5_lead1,
    prcp_era5_lag1, prcp_era5_lag2, prcp_era5_lag3, prcp_era5_lag4, prcp_era5_lag5,
    prcp_era5_lag6, prcp_era5_lag7, prcp_era5_lag8, prcp_era5_lag9, prcp_era5_lag10,
    prcp_era5_lag11, prcp_era5_lag12, prcp_era5_lag13, prcp_era5_lag14, prcp_era5_lag15,
    prcp_era5_lag16, prcp_era5_lag17
  ) |>
  collect() |>
  as.data.table()

act_dt[, stratum_id := .GRP, by = .(climate_country, region_id, year, month)]
act_dt[, c("year", "month") := NULL]

u_keep_daily <- intersect(
  c("climate_country", "region_id", "cluster_int",
    "p95_mm", "p99_mm", "p999_mm", "rl10_mm",
    "rk_urban_share", "rk_hand_pop_lt_5m", "rk_log_gdppc", "rk_wettest_day_mm",
    "rk_built_share_pop", "rk_pop_density", "rk_share_pop_elev_lt_10m", "rk_baseline_prcp_mm"),
  names(units)
)
act_dt <- merge(act_dt, units[, ..u_keep_daily], by = c("climate_country", "region_id"), all.x = TRUE)
act_dt[, c("climate_country", "region_id") := NULL]
invisible(gc())

message("Active strata rows: ", format(nrow(act_dt), big.mark = ","),
        " across ", format(uniqueN(act_dt$stratum_id), big.mark = ","), " active unit-months.")

act_dt[, era5_mm_bin := as.integer(cut(prcp_era5, breaks = mm_edges, right = FALSE, labels = FALSE)) - 1L]
act_dt[!is.na(p99_mm) & !is.na(rl10_mm), era5_rel_bin := {
  tp95  <- pmax(p95_mm, 10)
  tp99  <- pmax(p99_mm, 20)
  tp999 <- pmax(p999_mm, 20)
  trl10 <- pmax(rl10_mm, tp999, 20)
  fcase(
    prcp_era5 > trl10, 4L,
    prcp_era5 > tp999, 3L,
    prcp_era5 > tp99,  2L,
    prcp_era5 > tp95,  1L,
    default = 0L
  )
}]
act_dt[, c("p95_mm", "p99_mm", "p999_mm", "rl10_mm") := NULL]

fit_i_fepois <- function(fml, dt) {
  mod <- fepois(fml, data = dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct <- as.data.table(coeftable(mod), keep.rownames = "term")
  rm(mod); invisible(gc())
  ct
}

ct_mm_main  <- fit_i_fepois(episode_main ~ i(era5_mm_bin, ref = 0) | stratum_id, act_dt)
ct_rel_main <- fit_i_fepois(episode_main ~ i(era5_rel_bin, ref = 0) | stratum_id, act_dt[!is.na(era5_rel_bin)])

cc_mm_main  <- extract_i_coefs(ct_mm_main, "era5_mm_bin", mm_labels)
cc_rel_main <- extract_i_coefs(ct_rel_main, "era5_rel_bin", rel_labels)

tab02 <- merge(uncond_mm, cc_mm_main[, .(era5_mm_bin = bin, fepois_log_rr = est, fepois_se = se,
                                          fepois_rr = rr, fepois_rr_lo = rr_lo, fepois_rr_hi = rr_hi)],
               by = "era5_mm_bin", all.x = TRUE)
tab02 <- merge(tab02, lpm_ct[, .(era5_mm_bin, lpm_dprob_pct = 100 * lpm_dprob, lpm_se_pct = 100 * lpm_se)],
               by = "era5_mm_bin", all.x = TRUE)
fwrite(tab02, file.path(DIR_TAB, "tab02a_daily_mm_bins.csv"))

tab02b <- merge(uncond_rel, cc_rel_main[, .(era5_rel_bin = bin, fepois_log_rr = est, fepois_se = se,
                                             fepois_rr = rr, fepois_rr_lo = rr_lo, fepois_rr_hi = rr_hi)],
                by = "era5_rel_bin", all.x = TRUE)
fwrite(tab02b, file.path(DIR_TAB, "tab02b_daily_relative_thresholds.csv"))

# ==============================================================================
# 3. Distributed-Lag & Lead Event Study (t-10 to t+17) + Antecedent Saturation
# ==============================================================================
message("\n--- [3/5] Distributed-lag & lead event study (-10 .. +17) ---")

dl_horizons <- c(-10:-1, 0:17)
dl_src_cols <- vapply(dl_horizons, function(h) {
  if (h < 0) paste0("prcp_era5_lead", abs(h)) else if (h == 0) "prcp_era5" else paste0("prcp_era5_lag", h)
}, character(1))
dl_rhs <- paste(sprintf("I(%s / 50)", dl_src_cols), collapse = " + ")

run_dl <- function(lhs, label) {
  mod <- fepois(as.formula(paste(lhs, "~", dl_rhs, "| stratum_id")),
                data = act_dt, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct <- as.data.table(coeftable(mod), keep.rownames = "term")
  rm(mod); invisible(gc())
  setnames(ct, c("term", "est", "se", "tval", "pval"))
  ct[, horizon := dl_horizons]
  ct[, `:=`(spec = label, rr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
  ct
}

dl_res <- rbind(
  run_dl("episode_local", "Hyper-local (<= 50 km2)"),
  run_dl("episode_main",  "Main (<= 1,000 km2)"),
  run_dl("episode_broad", "All footprints (<= 5,000 km2)")
)
fwrite(dl_res, file.path(DIR_TAB, "tab03a_distributed_lags.csv"))

drop_lags <- setdiff(dl_src_cols, "prcp_era5")
act_dt[, (drop_lags) := NULL]
invisible(gc())

ant_levels <- c("Dry prior week (<20 mm)", "Moderate prior week (20-75 mm)", "Saturated prior week (>=75 mm)")
act_dt[!is.na(prcp_era5_prev7d), cell_ant := paste0(
  fcase(
    prcp_era5_prev7d < 20, "Dry prior week (<20 mm)",
    prcp_era5_prev7d < 75, "Moderate prior week (20-75 mm)",
    default = "Saturated prior week (>=75 mm)"
  ),
  " | ",
  fifelse(prcp_era5 >= 50, ">=50 mm today", "<50 mm today")
)]
ref_cell <- "Dry prior week (<20 mm) | <50 mm today"

m_ant_cells <- fepois(
  episode_main ~ i(cell_ant, ref = ref_cell) | stratum_id,
  data = act_dt[!is.na(cell_ant)], cluster = ~cluster_int, notes = FALSE, lean = TRUE
)
cell_ct <- as.data.table(coeftable(m_ant_cells), keep.rownames = "term")
rm(m_ant_cells); act_dt[, c("cell_ant", "prcp_era5_prev7d") := NULL]; invisible(gc())

setnames(cell_ct, c("term", "est", "se", "t", "p"))
cell_ct[, cell := sub("^cell_ant::", "", term)]
cell_ct <- rbind(data.table(term = "ref", est = 0, se = 0, t = NA_real_, p = NA_real_, cell = ref_cell), cell_ct)
cell_ct[, c("ant_lab", "today_lab") := tstrsplit(cell, " \\| ")]
cell_ct[, ant_lab := factor(ant_lab, levels = ant_levels)]
cell_ct[, `:=`(rr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(cell_ct, file.path(DIR_TAB, "tab03b_antecedent_moisture.csv"))

# ==============================================================================
# 4. Spatial Heterogeneity (Urban, HAND, Coastal, Income, Climate Adaptation)
# ==============================================================================
message("\n--- [4/5] Spatial heterogeneity (within-country trait interactions) ---")

het_meta <- data.table(
  rk_col = c("rk_urban_share", "rk_built_share_pop", "rk_pop_density",
             "rk_hand_pop_lt_5m", "rk_share_pop_elev_lt_10m", "rk_log_gdppc",
             "rk_wettest_day_mm", "rk_baseline_prcp_mm"),
  label = c("Urban share (GHSL)", "Building cover (GHSL)", "Population density",
            "Riverine: pop <5m HAND", "Coastal: pop <10m elev", "Log GDP per capita (Kummu)",
            "Typical wettest day (mm)", "Baseline annual rain (mm)")
)
het_meta <- het_meta[rk_col %in% names(act_dt)]
act_dt[, rain3d_50 := prcp_era5_3d / 50.0]

het_rows <- lapply(seq_len(nrow(het_meta)), function(i) {
  rc <- het_meta$rk_col[i]
  act_dt[, z_c := get(rc) - 0.5]
  mod <- fepois(episode_main ~ rain3d_50 + rain3d_50:z_c | stratum_id,
                data = act_dt[!is.na(z_c) & !is.na(rain3d_50)],
                cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  ct <- coeftable(mod)
  n_used <- nobs(mod)
  rm(mod); act_dt[, z_c := NULL]; invisible(gc())
  data.table(
    trait = het_meta$label[i], rk_col = rc, n_obs = n_used,
    base_slope = ct["rain3d_50", 1], base_se = ct["rain3d_50", 2],
    inter_p100_vs_p0 = ct["rain3d_50:z_c", 1], inter_se = ct["rain3d_50:z_c", 2],
    inter_pval = ct["rain3d_50:z_c", 4]
  )
})
fwrite(rbindlist(het_rows), file.path(DIR_TAB, "tab05b_heterogeneity_fepois_interactions.csv"))
rm(act_dt); invisible(gc())

# ==============================================================================
# 5. Monthly Flood Panel: Extreme-Day Measures & Local Rain vs. Routed River Flow
# ==============================================================================
message("\n--- [5/5] Monthly extreme-day regressions & local rain vs. routed river flow ---")

mon_dt <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
  select(
    climate_country, region_id, year, month,
    episodes_main, any_episode_main,
    prcp_total_mm, tmean_c,
    days_gt_25mm, days_gt_50mm, days_gt_100mm, days_gt_150mm,
    days_gt_p95_f20, days_gt_p99_f20, days_gt_p999_f20, days_gt_rl10,
    upstream_pop_p1
  ) |>
  collect() |>
  as.data.table()

mon_dt <- merge(mon_dt, units[, .(climate_country, region_id, cluster_int)],
                by = c("climate_country", "region_id"), all.x = TRUE)
mon_dt[, unit_moy := .GRP, by = .(climate_country, region_id, month)]
mon_dt[, ctry_ym  := .GRP, by = .(climate_country, year, month)]

meas_list <- c(
  days_gt_25mm     = "Days > 25 mm",
  days_gt_50mm     = "Days > 50 mm",
  days_gt_100mm    = "Days > 100 mm",
  days_gt_150mm    = "Days > 150 mm",
  days_gt_p95_f20  = "Days > p95 (>=20 mm)",
  days_gt_p99_f20  = "Days > p99 (>=20 mm)",
  days_gt_p999_f20 = "Days > p99.9 (>=20 mm)",
  days_gt_rl10     = "Days > 1-in-10-yr"
)

mon_meas_rows <- lapply(names(meas_list), function(v) {
  sd_d <- mon_dt[!is.na(get(v)) & !is.na(tmean_c),
                 .(any_episode_main, episodes_main, x = get(v), tmean_c, unit_moy, ctry_ym, cluster_int)]
  m_lpm <- feols(any_episode_main ~ x + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
                 data = sd_d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  b_lpm <- coef(m_lpm)[["x"]]; se_lpm <- se(m_lpm)[["x"]]
  rm(m_lpm); invisible(gc())

  m_poi <- fepois(episodes_main ~ x + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
                  data = sd_d, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  b_poi <- coef(m_poi)[["x"]]; se_poi <- se(m_poi)[["x"]]
  mean_d <- 12 * mean(sd_d$x, na.rm = TRUE)
  rm(m_poi, sd_d); invisible(gc())

  data.table(
    var = v, measure = meas_list[[v]], mean_days_per_yr = mean_d,
    lpm_dprob_pct_per_day = 100 * b_lpm, lpm_se_pct = 100 * se_lpm,
    fepois_log_rr_per_day = b_poi, fepois_se = se_poi, fepois_rr_per_day = exp(b_poi)
  )
})
tab06a <- rbindlist(mon_meas_rows)
fwrite(tab06a, file.path(DIR_TAB, "tab06a_monthly_extreme_measures.csv"))

flow_sub <- mon_dt[!is.na(prcp_total_mm) & !is.na(upstream_pop_p1) & !is.na(tmean_c),
                   .(climate_country, region_id, episodes_main, prcp_total_mm, upstream_pop_p1,
                     tmean_c, unit_moy, ctry_ym, cluster_int)]
rm(mon_dt); invisible(gc())

if (nrow(flow_sub) > 1000L) {
  fl_countries <- paste(sort(unique(flow_sub$climate_country)), collapse = ",")
  flow_sub[, `:=`(
    sd_rain = sd(prcp_total_mm, na.rm = TRUE),
    sd_up   = sd(upstream_pop_p1, na.rm = TRUE)
  ), by = .(climate_country, region_id)]
  flow_sub <- flow_sub[!is.na(sd_rain) & sd_rain > 0 & !is.na(sd_up) & sd_up > 0]
  flow_sub[, `:=`(
    z_local_rain = (prcp_total_mm - mean(prcp_total_mm)) / sd_rain,
    z_upstream   = (upstream_pop_p1 - mean(upstream_pop_p1)) / sd_up
  ), by = .(climate_country, region_id)]

  m_fl_1 <- fepois(episodes_main ~ z_local_rain + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
                   data = flow_sub, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_fl_2 <- fepois(episodes_main ~ z_upstream + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
                   data = flow_sub, cluster = ~cluster_int, notes = FALSE, lean = TRUE)
  m_fl_3 <- fepois(episodes_main ~ z_local_rain + z_upstream + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
                   data = flow_sub, cluster = ~cluster_int, notes = FALSE, lean = TRUE)

  fl_tab <- data.table(
    spec = c("Local rain only (+1 SD)", "Upstream inflow only (+1 SD)",
             "Horse-race: Local rain (+1 SD)", "Horse-race: Upstream inflow (+1 SD)"),
    n_countries = uniqueN(flow_sub$climate_country),
    countries = fl_countries,
    n_obs = c(nobs(m_fl_1), nobs(m_fl_2), nobs(m_fl_3), nobs(m_fl_3)),
    est = c(coef(m_fl_1)[["z_local_rain"]], coef(m_fl_2)[["z_upstream"]],
            coef(m_fl_3)[["z_local_rain"]], coef(m_fl_3)[["z_upstream"]]),
    se  = c(se(m_fl_1)[["z_local_rain"]],   se(m_fl_2)[["z_upstream"]],
            se(m_fl_3)[["z_local_rain"]],   se(m_fl_3)[["z_upstream"]])
  )
  fwrite(fl_tab, file.path(DIR_TAB, "tab06b_local_rain_vs_upstream_flow.csv"))
  rm(m_fl_1, m_fl_2, m_fl_3, flow_sub); invisible(gc())
}

headline <- data.table(
  metric = c(
    "total_countries", "total_admin_units", "total_admin_days_2000_2025",
    "total_main_flood_episodes", "total_local_flood_episodes",
    "uncond_prob_dry_day_pct", "uncond_prob_50_75mm_pct",
    "uncond_prob_100_150mm_pct", "uncond_prob_150plus_mm_pct",
    "fepois_rr_50_75mm_vs_dry", "fepois_rr_100_150mm_vs_dry", "fepois_rr_150plus_vs_dry",
    "fepois_rr_p99_to_p999", "fepois_rr_gt_rl10",
    "monthly_lpm_pp_per_p99_day", "monthly_lpm_pp_per_100mm_day", "monthly_lpm_pp_per_rl10_day"
  ),
  value = c(
    nrow(tab01), sum(tab01$n_admins), sum(uncond_mm$n_days),
    sum(tab01$admin_episodes_main), sum(tab01$admin_episodes_local),
    tab02[era5_mm_bin == 0, prob_ep_main_pct], tab02[era5_mm_bin == 5, prob_ep_main_pct],
    tab02[era5_mm_bin == 7, prob_ep_main_pct], tab02[era5_mm_bin == 8, prob_ep_main_pct],
    tab02[era5_mm_bin == 5, fepois_rr], tab02[era5_mm_bin == 7, fepois_rr],
    tab02[era5_mm_bin == 8, fepois_rr], tab02b[era5_rel_bin == 2, fepois_rr],
    tab02b[era5_rel_bin == 4, fepois_rr],
    tab06a[var == "days_gt_p99_f20", lpm_dprob_pct_per_day],
    tab06a[var == "days_gt_100mm", lpm_dprob_pct_per_day],
    tab06a[var == "days_gt_rl10", lpm_dprob_pct_per_day]
  )
)
fwrite(headline, file.path(DIR_DATA, "analysis_headline_facts.csv"))
print(headline)
message("\nAll Groundsource core rainfall-flood tables completed successfully!")
