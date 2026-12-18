#!/usr/bin/env Rscript
# ==============================================================================
# 08b_monthly_temp_panel_floods.R
#
# 1. Collapses Groundsource daily/episode flood data to the month-admin unit
#    level `(admin_code, year, month)` across the 12 countries in
#    `03_panel_full_rainfall.parquet` (12,375 admin units, 1985-2025; 100% GS
#    overlap across 3,379,400 post-2000 unit-months), matching the exact dataset
#    and `load_monthly_panel()` specification of:
#      `adhoc/monthly_mortality_eda/temperature_response.pdf`
#    (`04_estimate_temp_response.R`: quartic daily temperature K=4 `lag 0+1`,
#     wind controls, `admin_code^month + fe_adm1^year_month` Saturated FE vs.
#     `admin_code^month + iso^year_month` Country-Time FE, ADM1-clustered SEs).
#
# 2. Runs monthly flood regressions (`any_flood_pp`, `n_episodes`, `flood_days`)
#    on the daily rainfall polynomial `sum_{d in t-l} R_{i,d}^r` (`tab15a..d`)
#    and compares 26 CHIRPS extreme-rainfall functional forms with `df`/BIC
#    penalties and incremental tests over `Poly 3` (`tab18a..c`).
#
# Modes:
#   Rscript adhoc/groundsource_floods/08b_monthly_temp_panel_floods.R --mode=all
#   Rscript adhoc/groundsource_floods/08b_monthly_temp_panel_floods.R --mode=prep_and_flood
#   Rscript adhoc/groundsource_floods/08b_monthly_temp_panel_floods.R --mode=flood_only
#   Rscript adhoc/groundsource_floods/08b_monthly_temp_panel_floods.R --mode=chirps_forms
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

N_TH <- max(1L, min(4L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))))
data.table::setDTthreads(N_TH)
suppressWarnings(fixest::setFixest_nthreads(1L))

dirs <- out_dirs("groundsource_floods")
DIR_DATA <- dirs$data
DIR_TAB  <- dirs$tab

PROC_DIR <- Sys.getenv(
  "GROUNDSOURCE_PROC_DIR",
  unset = "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)
PANEL_PARQUET    <- "/project/cil/gcp/estimation/mortality-data/panel_build/monthly/combined_panel/03_panel_full_rainfall.parquet"
MORT_GEO_PARQUET <- "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/monthly/reg_panels/mortality.parquet"
ERA5_GLOBAL_DIR  <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL"
CHIRPS_ROOT      <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/CHIRPS"
SHAPEFILES_CSV   <- file.path(REPO_ROOT, "1_data/climate_data/climate_aggregation_global/era5land_admin/shapefiles_current.csv")
CHIRPS_MAPS_CSV  <- file.path(REPO_ROOT, "1_data/climate_data/climate_aggregation_global/chirps_admin/shapefiles_chirps.csv")

JOINED_UNIT_MON_PARQUET <- file.path(DIR_DATA, "monthly_admin_floods_12iso.parquet")

MONTHLY_ISOS <- c("BRA", "MEX", "PHL", "COL", "BWA", "CRI", "CHL", "KOR", "PER", "ECU", "THA", "FRA")
CHIRPS_ISOS  <- setdiff(MONTHLY_ISOS, "FRA")
R_GRID       <- seq(0, 200, by = 5)

cli_args <- commandArgs(trailingOnly = TRUE)
get_opt <- function(flag, default) {
  hit <- grep(paste0("^", flag, "="), cli_args, value = TRUE)
  if (length(hit) > 0L) sub(paste0("^", flag, "="), "", hit[1]) else default
}
MODE <- get_opt("--mode", "all")
if (!MODE %in% c("all", "prep_and_flood", "flood_only", "chirps_forms")) {
  stop("Unsupported --mode=", MODE, " (expected 'all', 'prep_and_flood', 'flood_only', or 'chirps_forms')")
}

t0_all <- Sys.time()
log_msg <- function(...) {
  el <- round(as.numeric(difftime(Sys.time(), t0_all, units = "secs")), 1)
  message(sprintf("[%6.1fs] %s", el, paste0(...)))
}

# Helper: evaluate 1-day daily-rainfall polynomial curve g(R) - g(0 mm)
# Recall P{r}_l{ell} = sum_{d in t-ell} R_d^r / (30 * 100^r), so adding one day
# of R mm vs 0 mm shifts P{r} by W_r(R) = (R / 100)^r / 30.
eval_poly_curves <- function(b_vec, V_mat, prefix, order_r = 3L, sc_main = 1.0,
                             has_lag1 = TRUE, has_lead1 = FALSE) {
  W_base <- sapply(1:order_r, function(r) ((R_GRID / 100)^r) / 30)
  out_list <- list()

  # lag 0
  nm0 <- paste0(prefix, 1:order_r, "_l0")
  if (all(nm0 %in% names(b_vec))) {
    b0 <- b_vec[nm0]; V0 <- V_mat[nm0, nm0, drop = FALSE]
    e0 <- as.numeric(W_base %*% b0)
    s0 <- sqrt(pmax(rowSums((W_base %*% V0) * W_base), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "lag0", rain_mm = R_GRID,
      est = sc_main * e0, se = sc_main * s0
    )
  }

  # lag 1 + cumulative lag 0+1
  nm1 <- paste0(prefix, 1:order_r, "_l1")
  if (has_lag1 && all(nm1 %in% names(b_vec))) {
    b1 <- b_vec[nm1]; V1 <- V_mat[nm1, nm1, drop = FALSE]
    e1 <- as.numeric(W_base %*% b1)
    s1 <- sqrt(pmax(rowSums((W_base %*% V1) * W_base), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "lag1", rain_mm = R_GRID,
      est = sc_main * e1, se = sc_main * s1
    )

    nm01 <- c(nm0, nm1)
    W01  <- cbind(W_base, W_base)
    b01  <- b_vec[nm01]; V01 <- V_mat[nm01, nm01, drop = FALSE]
    e01  <- as.numeric(W01 %*% b01)
    s01  <- sqrt(pmax(rowSums((W01 %*% V01) * W01), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "cum_lag0_1", rain_mm = R_GRID,
      est = sc_main * e01, se = sc_main * s01
    )
  }

  # lead 1 (t+1 future-month placebo)
  nmf <- paste0(prefix, 1:order_r, "_f1")
  if (has_lead1 && all(nmf %in% names(b_vec))) {
    bf <- b_vec[nmf]; Vf <- V_mat[nmf, nmf, drop = FALSE]
    ef <- as.numeric(W_base %*% bf)
    sf <- sqrt(pmax(rowSums((W_base %*% Vf) * W_base), 0))
    out_list[[length(out_list) + 1L]] <- data.table(
      component = "lead1_placebo", rain_mm = R_GRID,
      est = sc_main * ef, se = sc_main * sf
    )
  }

  rbindlist(out_list)
}

# Joint Wald F-statistic on a vector of coefficient names using cluster Vcov
wald_f_stat <- function(b_vec, V_mat, nms) {
  nms <- intersect(nms, names(b_vec))
  if (length(nms) == 0L) return(NA_real_)
  b_s <- as.numeric(b_vec[nms])
  V_s <- V_mat[nms, nms, drop = FALSE]
  qz <- tryCatch(as.numeric(t(b_s) %*% solve(V_s, b_s)) / length(nms), error = function(e) NA_real_)
  qz
}

# Shared region -> `admin_code` normalisation & crosswalk helpers
norm_region_code <- function(iso_code, reg_id) {
  if (iso_code == "FRA") reg_id <- sub("^FRA_([1-9])(_|$)", "FRA_0\\1\\2", reg_id)
  if (iso_code == "BRA") reg_id <- sub("^BRA_STABLE_", "BRA_", reg_id)
  reg_id
}

load_panel_maps <- function() {
  list(
    xwalk = fread(file.path(ERA5_GLOBAL_DIR, "combined/era5land_to_global_panel_crosswalk.csv"),
                  colClasses = "character")[match_status == "matched" & panel_iso %in% c("CHL", "KOR"), .(
                    climate_country, region_id,
                    admin_code = paste(panel_iso, panel_adm1_id, panel_adm2_id, sep = "_")
                  )],
    smaps = fread(SHAPEFILES_CSV, colClasses = "character"),
    cmaps = fread(CHIRPS_MAPS_CSV, colClasses = "character")
  )
}

map_region_mean <- function(dt_reg, iso_code, m_units_dt, xwalk_dt) {
  valid_codes <- m_units_dt[iso == iso_code, admin_code]
  cand <- norm_region_code(iso_code, dt_reg$region_id)
  if (sum(unique(cand) %in% valid_codes) >= 0.9 * length(valid_codes)) {
    dt_reg[, admin_code := cand][, region_id := NULL]
    return(dt_reg)
  }
  xw_i <- xwalk_dt[climate_country == iso_code, .(region_id, admin_code)]
  out <- merge(dt_reg, xw_i, by = "region_id")
  num_cols <- setdiff(names(out), c("region_id", "admin_code", "year", "month"))
  out[, lapply(.SD, mean, na.rm = FALSE), by = .(admin_code, year, month), .SDcols = num_cols]
}

# ==============================================================================
# MODE = "prep_and_flood" (or "flood_only")
#   1) Collapse Groundsource floods to month-admin unit `(admin_code, year, month)`
#      & build extra climate powers (`X4_l0/l1`, `P4_l0/l1`, `P1..3_f1`, `C1..4_l0/l1`, `C1..3_f1`)
#      matching `adhoc/monthly_mortality_eda/04_estimate_temp_response.R`.
#   2) Estimate Stage-1 daily rainfall polynomial -> aggregated monthly flood curves.
# ==============================================================================
if (MODE %in% c("all", "prep_and_flood", "flood_only")) {
  if (MODE %in% c("all", "prep_and_flood")) {
  log_msg("--- STEP 1: Loading unit-month grid from 03_panel_full_rainfall.parquet ---")

  # Total unit population across agegroups 1..3 for unit-month population-weighted LPM checks
  pop_dt <- open_dataset(PANEL_PARQUET) |>
    select(iso, admin_id, year, month, agegroup, deaths, population) |>
    filter(agegroup %in% c(1L, 2L, 3L) & !is.na(deaths) & population > 0) |>
    group_by(iso, admin_id, year, month) |>
    summarise(pop_all = sum(population, na.rm = TRUE), n_ages_ok = n()) |>
    collect() |>
    as.data.table()

  m_cols <- c(
    "iso", "admin_id", "year", "month", "agegroup", "deaths", "population",
    "tavg_poly_1_ERA5LAND", "tavg_poly_2_ERA5LAND", "tavg_poly_3_ERA5LAND",
    "tavg_poly_1_ERA5LAND_lag1", "tavg_poly_2_ERA5LAND_lag1", "tavg_poly_3_ERA5LAND_lag1",
    "prcp_poly_1_ERA5LAND", "prcp_poly_2_ERA5LAND", "prcp_poly_3_ERA5LAND",
    "prcp_poly_1_ERA5LAND_lag1", "prcp_poly_2_ERA5LAND_lag1", "prcp_poly_3_ERA5LAND_lag1",
    "windmax_pop_monthly", "winddays_17p5_pop_monthly"
  )
  um <- open_dataset(PANEL_PARQUET) |>
    select(all_of(m_cols)) |>
    filter(agegroup == 1L & !is.na(deaths) & population > 0) |>
    collect() |>
    as.data.table()

  um <- merge(um, pop_dt, by = c("iso", "admin_id", "year", "month"), all.x = TRUE)
  rm(pop_dt); invisible(gc())

  um[, admin_code := paste0(iso, "_", admin_id)]
  geo_xwalk <- unique(as.data.table(read_parquet(
    MORT_GEO_PARQUET, col_select = c("iso", "admin_id", "adm1_code")
  )))
  um <- merge(um, geo_xwalk, by = c("iso", "admin_id"), all.x = TRUE, sort = FALSE)
  adm1_counts <- unique(um[, .(iso, adm1_code, admin_code)])[, .(u_n = .N), by = adm1_code]
  um <- merge(um, adm1_counts, by = "adm1_code", all.x = TRUE, sort = FALSE)
  um[, fe_adm1 := fifelse(u_n > 1L, adm1_code, iso)][, u_n := NULL]
  um[, year_month := sprintf("%04d-%02d", year, month)]

  m_units <- unique(um[, .(iso, admin_id, admin_code)])
  iso_yr_rng <- um[, .(min_yr = min(year), max_yr = max(year)), by = iso]
  pmaps <- load_panel_maps()
  xwalk <- pmaps$xwalk; smaps <- pmaps$smaps; cmaps <- pmaps$cmaps

  # 1b. Read ERA5-Land monthly (p4 temperature, p4 precip, and t+1 precip leads) & CHIRPS monthly (p1..4)
  log_msg("--- STEP 1b: Building calendar-joined ERA5 p4/lead1 & CHIRPS p1..4 polynomials ---")
  era5_list <- list()
  chirps_list <- list()

  for (ic in MONTHLY_ISOS) {
    s_key <- if (ic == "BRA" && !"BRA" %in% smaps$country) "BRA_STABLE" else ic
    c_folder <- smaps[country == s_key, climate_folder][1]
    min_y <- iso_yr_rng[iso == ic, min_yr] - 1L
    max_y <- iso_yr_rng[iso == ic, max_yr] + 1L

    m_files <- sort(list.files(file.path(c_folder, "monthly"), pattern = "_monthly_[0-9]{4}\\.csv$", full.names = TRUE))
    f_yrs <- as.integer(sub(".*_([0-9]{4})\\.csv$", "\\1", m_files))
    m_files <- m_files[f_yrs >= min_y & f_yrs <= max_y]

    hdr_e <- names(fread(m_files[1], nrows = 0))
    want_e <- intersect(c("tmean_pop_p3", "tmean_pop_p4", paste0("prcp_pop_p", 1:4)), hdr_e)
    e_raw <- rbindlist(lapply(m_files, function(f) {
      fread(f, select = c("region_id", "month", want_e),
            colClasses = list(character = c("region_id", "month"), numeric = want_e))
    }))
    e_raw[, `:=`(year = as.integer(substr(month, 1, 4)), cal_m = as.integer(substr(month, 6, 7)))]
    e_raw[, month := cal_m][, cal_m := NULL]
    if (!"prcp_pop_p4" %in% names(e_raw)) e_raw[, prcp_pop_p4 := NA_real_]
    e_map <- map_region_mean(e_raw, ic, m_units, xwalk)
    e_map[, ym_idx := year * 12L + month]

    e_l1 <- e_map[, .(admin_code, ym_idx = ym_idx + 1L,
                      tavg_p4_l1 = tmean_pop_p4, prcp_p4_l1 = prcp_pop_p4)]
    e_f1 <- e_map[, .(admin_code, ym_idx = ym_idx - 1L,
                      prcp_p1_f1 = prcp_pop_p1, prcp_p2_f1 = prcp_pop_p2,
                      prcp_p3_f1 = prcp_pop_p3, prcp_p4_f1 = prcp_pop_p4)]
    e_cur <- e_map[year >= (min_y + 1L) & year <= (max_y - 1L), .(
      admin_code, year, month, ym_idx,
      tavg_p3_chk = tmean_pop_p3, tavg_p4_l0 = tmean_pop_p4, prcp_p4_l0 = prcp_pop_p4
    )]
    e_cur <- merge(e_cur, e_l1, by = c("admin_code", "ym_idx"), all.x = TRUE)
    e_cur <- merge(e_cur, e_f1, by = c("admin_code", "ym_idx"), all.x = TRUE)
    e_cur[, ym_idx := NULL]
    era5_list[[ic]] <- e_cur

    # CHIRPS monthly polynomials if covered
    crow <- cmaps[country == s_key]
    if (nrow(crow) == 0L) crow <- cmaps[country == ic]
    if (nrow(crow) > 0L) {
      sub_f <- crow$output_subfolder[1]
      ch_dir <- if (!is.na(sub_f) && nzchar(sub_f)) file.path(CHIRPS_ROOT, crow$country[1], sub_f, "monthly") else
        file.path(CHIRPS_ROOT, crow$country[1], "monthly")
      ch_files <- sort(list.files(ch_dir, pattern = "_monthly_[0-9]{4}\\.csv$", full.names = TRUE))
      cf_yrs <- as.integer(sub(".*_([0-9]{4})\\.csv$", "\\1", ch_files))
      ch_files <- ch_files[cf_yrs >= min_y & cf_yrs <= max_y]
      if (length(ch_files) > 0L) {
        hdr_c <- names(fread(ch_files[1], nrows = 0))
        want_c <- intersect(paste0("prcp_pop_p", 1:4), hdr_c)
        c_raw <- rbindlist(lapply(ch_files, function(f) {
          fread(f, select = c("region_id", "month", want_c),
                colClasses = list(character = c("region_id", "month"), numeric = want_c))
        }))
        c_raw[, `:=`(year = as.integer(substr(month, 1, 4)), cal_m = as.integer(substr(month, 6, 7)))]
        c_raw[, month := cal_m][, cal_m := NULL]
        if (!"prcp_pop_p4" %in% names(c_raw)) c_raw[, prcp_pop_p4 := NA_real_]
        c_map <- map_region_mean(c_raw, ic, m_units, xwalk)
        c_map[, ym_idx := year * 12L + month]

        c_l1 <- c_map[, .(admin_code, ym_idx = ym_idx + 1L,
                          ch_p1_l1 = prcp_pop_p1, ch_p2_l1 = prcp_pop_p2,
                          ch_p3_l1 = prcp_pop_p3, ch_p4_l1 = prcp_pop_p4)]
        c_f1 <- c_map[, .(admin_code, ym_idx = ym_idx - 1L,
                          ch_p1_f1 = prcp_pop_p1, ch_p2_f1 = prcp_pop_p2,
                          ch_p3_f1 = prcp_pop_p3, ch_p4_f1 = prcp_pop_p4)]
        c_cur <- c_map[year >= (min_y + 1L) & year <= (max_y - 1L), .(
          admin_code, year, month, ym_idx,
          ch_p1_l0 = prcp_pop_p1, ch_p2_l0 = prcp_pop_p2,
          ch_p3_l0 = prcp_pop_p3, ch_p4_l0 = prcp_pop_p4
        )]
        c_cur <- merge(c_cur, c_l1, by = c("admin_code", "ym_idx"), all.x = TRUE)
        c_cur <- merge(c_cur, c_f1, by = c("admin_code", "ym_idx"), all.x = TRUE)
        c_cur[, ym_idx := NULL]
        chirps_list[[ic]] <- c_cur
      }
    }
    log_msg("  mapped extra climate for ", ic)
  }

  era5_ex <- rbindlist(era5_list, use.names = TRUE, fill = TRUE)
  chirps_ex <- rbindlist(chirps_list, use.names = TRUE, fill = TRUE)
  rm(era5_list, chirps_list); invisible(gc())

  um <- merge(um, era5_ex, by = c("admin_code", "year", "month"), all.x = TRUE, sort = FALSE)
  um <- merge(um, chirps_ex, by = c("admin_code", "year", "month"), all.x = TRUE, sort = FALSE)
  rm(era5_ex, chirps_ex); invisible(gc())

  max_rel_t3 <- um[!is.na(tavg_poly_3_ERA5LAND) & !is.na(tavg_p3_chk),
                   max(abs(tavg_poly_3_ERA5LAND - tavg_p3_chk) / pmax(abs(tavg_poly_3_ERA5LAND), 1))]
  log_msg(sprintf("Verified tavg_poly_3 match vs 03_panel_full_rainfall.parquet: max rel err = %.3e", max_rel_t3))
  stopifnot(max_rel_t3 < 1e-4)
  um[, tavg_p3_chk := NULL]

  # 1c. Collapse Groundsource flood information to `(admin_code, year, month)` (2000-2025)
  log_msg("--- STEP 1c: Collapsing Groundsource floods to month-admin unit level ---")
  gs_raw <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
    filter(climate_country %in% c(MONTHLY_ISOS, "BRA_STABLE")) |>
    select(
      climate_country, region_id, year, month,
      episodes_local, episodes_main, episodes_broad,
      any_episode_local, any_episode_main, any_episode_broad,
      active_days_main, prcp_total_mm, prcp_max1d_mm, upstream_pop_p1
    ) |>
    collect() |>
    as.data.table()
  gs_raw[climate_country == "BRA_STABLE", climate_country := "BRA"]

  map_gs_collapse <- function(dt_c, ic) {
    valid_codes <- m_units[iso == ic, admin_code]
    cand <- norm_region_code(ic, dt_c$region_id)
    if (sum(unique(cand) %in% valid_codes) >= 0.9 * length(valid_codes)) {
      dt_c[, admin_code := cand]
    } else {
      xw_i <- xwalk[climate_country == ic, .(region_id, admin_code)]
      dt_c <- merge(dt_c, xw_i, by = "region_id")
    }
    dt_c[, .(
      any_flood        = as.integer(max(any_episode_main, na.rm = TRUE) > 0),
      any_flood_local  = as.integer(max(any_episode_local, na.rm = TRUE) > 0),
      any_flood_broad  = as.integer(max(any_episode_broad, na.rm = TRUE) > 0),
      n_episodes       = as.numeric(sum(episodes_main, na.rm = TRUE)),
      n_episodes_local = as.numeric(sum(episodes_local, na.rm = TRUE)),
      n_episodes_broad = as.numeric(sum(episodes_broad, na.rm = TRUE)),
      flood_days       = as.numeric(max(active_days_main, na.rm = TRUE)),
      gs_prcp_total_mm = mean(prcp_total_mm, na.rm = TRUE),
      gs_prcp_max_mm   = mean(prcp_max1d_mm, na.rm = TRUE),
      upstream_pop_p1  = mean(upstream_pop_p1, na.rm = TRUE)
    ), by = .(admin_code, year, month)]
  }

  gs_adm <- rbindlist(lapply(MONTHLY_ISOS, function(ic) {
    map_gs_collapse(gs_raw[climate_country == ic], ic)
  }), use.names = TRUE)
  rm(gs_raw); invisible(gc())

  setnames(gs_adm,
           c("any_flood", "any_flood_local", "any_flood_broad", "n_episodes", "n_episodes_local", "n_episodes_broad", "flood_days"),
           c("any_flood_l0", "any_flood_local_l0", "any_flood_broad_l0", "n_episodes_l0", "n_episodes_local_l0", "n_episodes_broad_l0", "flood_days_l0"))

  um <- merge(um, gs_adm, by = c("admin_code", "year", "month"), all.x = TRUE, sort = FALSE)
  rm(gs_adm); invisible(gc())

  # Exact scaling of `04_estimate_temp_response.R`:
  for (k in 1:3) {
    set(um, j = paste0("X", k, "_l0"), value = um[[paste0("tavg_poly_", k, "_ERA5LAND")]] / (30 * 10^k))
    set(um, j = paste0("X", k, "_l1"), value = um[[paste0("tavg_poly_", k, "_ERA5LAND_lag1")]] / (30 * 10^k))
    um[, c(paste0("tavg_poly_", k, "_ERA5LAND"), paste0("tavg_poly_", k, "_ERA5LAND_lag1")) := NULL]
  }
  um[, `:=`(X4_l0 = tavg_p4_l0 / (30 * 10^4), X4_l1 = tavg_p4_l1 / (30 * 10^4))]
  um[, c("tavg_p4_l0", "tavg_p4_l1") := NULL]

  for (r in 1:3) {
    set(um, j = paste0("P", r, "_l0"), value = um[[paste0("prcp_poly_", r, "_ERA5LAND")]] / (30 * 100^r))
    set(um, j = paste0("P", r, "_l1"), value = um[[paste0("prcp_poly_", r, "_ERA5LAND_lag1")]] / (30 * 100^r))
    set(um, j = paste0("P", r, "_f1"), value = um[[paste0("prcp_p", r, "_f1")]] / (30 * 100^r))
    set(um, j = paste0("C", r, "_l0"), value = um[[paste0("ch_p", r, "_l0")]] / (30 * 100^r))
    set(um, j = paste0("C", r, "_l1"), value = um[[paste0("ch_p", r, "_l1")]] / (30 * 100^r))
    set(um, j = paste0("C", r, "_f1"), value = um[[paste0("ch_p", r, "_f1")]] / (30 * 100^r))
    um[, c(paste0("prcp_poly_", r, "_ERA5LAND"), paste0("prcp_poly_", r, "_ERA5LAND_lag1"),
           paste0("prcp_p", r, "_f1"), paste0("ch_p", r, "_l0"), paste0("ch_p", r, "_l1"),
           paste0("ch_p", r, "_f1")) := NULL]
  }
  um[, `:=`(
    P4_l0 = prcp_p4_l0 / (30 * 100^4), P4_l1 = prcp_p4_l1 / (30 * 100^4), P4_f1 = prcp_p4_f1 / (30 * 100^4),
    C4_l0 = ch_p4_l0   / (30 * 100^4), C4_l1 = ch_p4_l1   / (30 * 100^4), C4_f1 = ch_p4_f1   / (30 * 100^4)
  )]
  um[, c("prcp_p4_l0", "prcp_p4_l1", "prcp_p4_f1", "ch_p4_l0", "ch_p4_l1", "ch_p4_f1") := NULL]
  setnames(um, c("windmax_pop_monthly", "winddays_17p5_pop_monthly"), c("windmax", "winddays"))
  um[, c("agegroup", "deaths", "population") := NULL]

  req_base <- c("X1_l0", "X2_l0", "X3_l0", "X4_l0", "X1_l1", "X2_l1", "X3_l1", "X4_l1",
                "P1_l0", "P2_l0", "P3_l0", "P1_l1", "P2_l1", "P3_l1", "windmax", "winddays")
  um <- um[complete.cases(um[, ..req_base])]
  um[, any_flood_pp := 100.0 * as.numeric(any_flood_l0)]

  # Save clean collapsed & joined month-admin unit flood+climate panel
  write_parquet(um, JOINED_UNIT_MON_PARQUET)
  log_msg(sprintf("Saved collapsed 12-ISO unit-month flood+climate panel: %s unit-months across %d ISOs and %s units",
                  format(nrow(um), big.mark = ","), uniqueN(um$iso), format(uniqueN(um$admin_code), big.mark = ",")))

  # 1d. Write country-level collapse & join summary table `tab15a`
  t15a_iso <- um[, .(
    n_units          = uniqueN(admin_code),
    min_year         = min(year),
    max_year         = max(year),
    n_unit_months    = .N,
    matched_gs_pct   = 100 * mean(!is.na(any_flood_l0)),
    flood_months     = sum(any_flood_l0 == 1L, na.rm = TRUE),
    flood_month_pct  = 100 * mean(any_flood_l0 == 1L, na.rm = TRUE),
    total_episodes   = sum(n_episodes_l0, na.rm = TRUE),
    total_flood_days = sum(flood_days_l0, na.rm = TRUE),
    mean_rain_noflood_mm = mean(gs_prcp_total_mm[any_flood_l0 == 0L], na.rm = TRUE),
    mean_rain_flood_mm   = mean(gs_prcp_total_mm[any_flood_l0 == 1L], na.rm = TRUE),
    mean_maxday_noflood  = mean(gs_prcp_max_mm[any_flood_l0 == 0L], na.rm = TRUE),
    mean_maxday_flood    = mean(gs_prcp_max_mm[any_flood_l0 == 1L], na.rm = TRUE)
  ), by = iso][order(-n_unit_months)]

  t15a_all <- um[, .(
    iso              = "ALL_12",
    n_units          = uniqueN(admin_code),
    min_year         = min(year),
    max_year         = max(year),
    n_unit_months    = .N,
    matched_gs_pct   = 100 * mean(!is.na(any_flood_l0)),
    flood_months     = sum(any_flood_l0 == 1L, na.rm = TRUE),
    flood_month_pct  = 100 * mean(any_flood_l0 == 1L, na.rm = TRUE),
    total_episodes   = sum(n_episodes_l0, na.rm = TRUE),
    total_flood_days = sum(flood_days_l0, na.rm = TRUE),
    mean_rain_noflood_mm = mean(gs_prcp_total_mm[any_flood_l0 == 0L], na.rm = TRUE),
    mean_rain_flood_mm   = mean(gs_prcp_total_mm[any_flood_l0 == 1L], na.rm = TRUE),
    mean_maxday_noflood  = mean(gs_prcp_max_mm[any_flood_l0 == 0L], na.rm = TRUE),
    mean_maxday_flood    = mean(gs_prcp_max_mm[any_flood_l0 == 1L], na.rm = TRUE)
  )]
  fwrite(rbind(t15a_iso, t15a_all), file.path(DIR_TAB, "tab15a_monthly_collapse_join_summary.csv"))

  # 1e. Daily rainfall support histogram across the 12 monthly countries (from bin_counts & daily files)
  log_msg("--- STEP 1e: Computing daily rainfall 5-mm histogram & upper-tail quantiles (12 monthly ISOs) ---")
  e_bins <- numeric(51) # [0,5), [5,10), ..., [245,250), [250, inf)
  c_bins <- numeric(51)

  for (ic in MONTHLY_ISOS) {
    s_key <- if (ic == "BRA" && !"BRA" %in% smaps$country) "BRA_STABLE" else ic
    c_folder <- smaps[country == s_key, climate_folder][1]
    min_y <- iso_yr_rng[iso == ic, min_yr]
    max_y <- iso_yr_rng[iso == ic, max_yr]
    d_files <- sort(list.files(file.path(c_folder, "daily"), pattern = "_daily_[0-9]{4}\\.csv$", full.names = TRUE))
    fy <- as.integer(sub(".*_daily_([0-9]{4})\\.csv$", "\\1", d_files))
    d_files <- d_files[fy >= min_y & fy <= max_y]
    for (f in d_files) {
      pv <- fread(f, select = "prcp_pop_p1")$prcp_pop_p1
      pv <- pv[is.finite(pv) & pv >= 0]
      bi <- pmin(50L, as.integer(floor(pv / 5))) + 1L
      tb <- tabulate(bi, nbins = 51L)
      e_bins <- e_bins + tb
    }

    crow <- cmaps[country == s_key]
    if (nrow(crow) == 0L) crow <- cmaps[country == ic]
    if (nrow(crow) > 0L) {
      sub_f <- crow$output_subfolder[1]
      ch_d <- if (!is.na(sub_f) && nzchar(sub_f)) file.path(CHIRPS_ROOT, crow$country[1], sub_f, "daily") else
        file.path(CHIRPS_ROOT, crow$country[1], "daily")
      cd_files <- sort(list.files(ch_d, pattern = "_daily_[0-9]{4}\\.csv$", full.names = TRUE))
      cfy <- as.integer(sub(".*_daily_([0-9]{4})\\.csv$", "\\1", cd_files))
      cd_files <- cd_files[cfy >= min_y & cfy <= max_y]
      for (f in cd_files) {
        cv <- fread(f, select = "prcp_pop_p1")$prcp_pop_p1
        cv <- cv[is.finite(cv) & cv >= 0]
        bi <- pmin(50L, as.integer(floor(cv / 5))) + 1L
        c_bins <- c_bins + tabulate(bi, nbins = 51L)
      }
    }
  }
  sup_dt <- rbind(
    data.table(product = "ERA5-Land (12 ISOs)", bin_low_mm = seq(0, 250, by = 5), n_days = e_bins, share = e_bins / sum(e_bins)),
    data.table(product = "CHIRPS (11 ISOs)",    bin_low_mm = seq(0, 250, by = 5), n_days = c_bins, share = c_bins / sum(c_bins))
  )
  fwrite(sup_dt, file.path(DIR_TAB, "tab15d_daily_precip_support_12iso.csv"))
  log_msg("Saved daily rainfall 5-mm support histogram (ERA5 total admin-days = ",
          format(sum(e_bins), big.mark = ","), ", CHIRPS = ", format(sum(c_bins), big.mark = ","), ").")
  } else {
    log_msg("--- MODE = flood_only: Loading pre-built ", basename(JOINED_UNIT_MON_PARQUET), " ---")
    stopifnot(file.exists(JOINED_UNIT_MON_PARQUET))
    s1_cols <- c(
      "iso", "admin_code", "adm1_code", "fe_adm1", "year", "month", "year_month", "pop_all",
      "any_flood_l0", "any_flood_pp", "n_episodes_l0", "flood_days_l0",
      "X1_l0", "X2_l0", "X3_l0", "X4_l0", "X1_l1", "X2_l1", "X3_l1", "X4_l1", "windmax", "winddays",
      "P1_l0", "P2_l0", "P3_l0", "P4_l0", "P1_l1", "P2_l1", "P3_l1", "P4_l1", "P1_f1", "P2_f1", "P3_f1",
      "C1_l0", "C2_l0", "C3_l0", "C4_l0", "C1_l1", "C2_l1", "C3_l1", "C4_l1", "C1_f1", "C2_f1", "C3_f1"
    )
    um <- as.data.table(read_parquet(JOINED_UNIT_MON_PARQUET, col_select = all_of(s1_cols)))
  }

  # ----------------------------------------------------------------------------
  # STEP 2: Daily Rainfall Polynomial -> Aggregated Monthly Floods
  #         (Zero-copy sequential filtering + lean=TRUE for <4.5 GB peak RAM)
  # ----------------------------------------------------------------------------
  log_msg("--- STEP 2: Fitting Daily Rainfall Polynomial -> Monthly Flood Regressions ---")

  um_gs <- um[!is.na(any_flood_l0) & year >= 2000L]
  rm(um); invisible(gc())

  x_ctrl <- "X1_l0 + X2_l0 + X3_l0 + X4_l0 + X1_l1 + X2_l1 + X3_l1 + X4_l1 + windmax + winddays"
  FE_SAT  <- "admin_code^month + fe_adm1^year_month"
  FE_CTRY <- "admin_code^month + iso^year_month"

  s1_curves <- list()
  s1_summ   <- list()

  run_s1_poly <- function(dat, spec_id, spec_label, prefix, order_r, fe_str, fe_label,
                          lhs, model = c("ols_unwt", "ols_popwt", "fepois"),
                          add_lead1 = FALSE, extra_mask = NULL) {
    model <- match.arg(model)
    p_l0 <- paste0(prefix, 1:order_r, "_l0")
    p_l1 <- paste0(prefix, 1:order_r, "_l1")
    p_f1 <- if (add_lead1) paste0(prefix, 1:order_r, "_f1") else character(0)
    req_p <- c(lhs, p_l0, p_l1, p_f1)
    ok <- complete.cases(dat[, ..req_p])
    if (!is.null(extra_mask)) ok <- ok & extra_mask
    sub_idx <- if (all(ok)) NULL else which(ok)

    rhs <- paste(c(p_l0, p_l1, p_f1, x_ctrl), collapse = " + ")
    fml <- as.formula(paste(lhs, "~", rhs, "|", fe_str))

    fit <- if (model == "ols_unwt") {
      feols(fml, data = dat, subset = sub_idx, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    } else if (model == "ols_popwt") {
      feols(fml, data = dat, subset = sub_idx, weights = ~pop_all, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    } else {
      fepois(fml, data = dat, subset = sub_idx, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    }

    cf <- coef(fit)
    V  <- vcov(fit)
    n_o <- as.integer(fit$nobs)
    f_l0   <- wald_f_stat(cf, V, p_l0)
    f_both <- wald_f_stat(cf, V, c(p_l0, p_l1))
    rm(fit, ok, sub_idx); invisible(gc())

    sc_m <- if (model == "fepois") 100.0 else 1.0  # fepois: 100 * log-RR; OLS on any_flood_pp: pp
    cv <- eval_poly_curves(cf, V, prefix = prefix, order_r = order_r,
                           sc_main = sc_m, has_lag1 = TRUE, has_lead1 = add_lead1)
    cv[, `:=`(
      spec_id = spec_id, spec_label = spec_label, prefix = prefix, poly_order = order_r,
      fe_label = fe_label, lhs = lhs, model = model, n_obs = n_o
    )]
    s1_curves[[length(s1_curves) + 1L]] <<- cv

    pts <- cv[component == "cum_lag0_1" & rain_mm %in% c(50, 100, 150, 200)]
    get_pt <- function(mm, col) pts[rain_mm == mm][[col]][1]
    s1_summ[[length(s1_summ) + 1L]] <<- data.table(
      spec_id = spec_id, spec_label = spec_label, lhs = lhs, model = model,
      fe_label = fe_label, poly_order = order_r, n_obs = n_o,
      wald_F_lag0 = f_l0, wald_F_lag0_1 = f_both,
      est_50mm = get_pt(50, "est"),   se_50mm = get_pt(50, "se"),
      est_100mm = get_pt(100, "est"), se_100mm = get_pt(100, "se"),
      est_150mm = get_pt(150, "est"), se_150mm = get_pt(150, "se"),
      est_200mm = get_pt(200, "est"), se_200mm = get_pt(200, "se")
    )
    log_msg(sprintf("  S1 %-26s | %-9s | %-14s | N=%s | F=%.1f | 150mm=%+.2f (%.2f)",
                    spec_id, model, lhs, format(n_o, big.mark = ","), f_both,
                    get_pt(150, "est"), get_pt(150, "se")))
  }

  # A. Native ERA5-Land cubic (12 ISOs): Saturated FE vs Country-Time FE, LPM (pp) & FE Poisson, + lead1 placebo
  run_s1_poly(um_gs, "era5_12iso_sat",   "ERA5-Land K=3 (12 ISOs, Saturated FE)",    "P", 3L, FE_SAT,  "Saturated FE",    "any_flood_pp",  "ols_unwt")
  run_s1_poly(um_gs, "era5_12iso_sat",   "ERA5-Land K=3 (12 ISOs, Saturated FE)",    "P", 3L, FE_SAT,  "Saturated FE",    "any_flood_pp",  "ols_popwt")
  run_s1_poly(um_gs, "era5_12iso_sat",   "ERA5-Land K=3 (12 ISOs, Saturated FE)",    "P", 3L, FE_SAT,  "Saturated FE",    "n_episodes_l0", "fepois")
  run_s1_poly(um_gs, "era5_12iso_lead",  "ERA5-Land K=3 (+ t+1 lead placebo)",       "P", 3L, FE_SAT,  "Saturated FE",    "any_flood_pp",  "ols_unwt", add_lead1 = TRUE)
  run_s1_poly(um_gs, "era5_12iso_ctry",  "ERA5-Land K=3 (12 ISOs, Country-Time FE)", "P", 3L, FE_CTRY, "Country-Time FE", "any_flood_pp",  "ols_unwt")
  run_s1_poly(um_gs, "era5_12iso_ctry",  "ERA5-Land K=3 (12 ISOs, Country-Time FE)", "P", 3L, FE_CTRY, "Country-Time FE", "n_episodes_l0", "fepois")

  # B. Quartic K=4 check & 2020-2024 modern news era check
  if (um_gs[, sum(!is.na(P4_l0))] > 1e5) {
    run_s1_poly(um_gs, "era5_12iso_k4", "ERA5-Land K=4 (12 ISOs, Saturated FE)", "P", 4L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_unwt")
    run_s1_poly(um_gs, "era5_12iso_k4", "ERA5-Land K=4 (12 ISOs, Saturated FE)", "P", 4L, FE_SAT, "Saturated FE", "n_episodes_l0", "fepois")
  }
  run_s1_poly(um_gs, "era5_2020_24", "ERA5-Land K=3 (2020-2024 modern news)", "P", 3L, FE_SAT, "Saturated FE", "any_flood_pp", "ols_unwt",
              extra_mask = um_gs$year >= 2020L)

  # C. Matched 11-ISO CHIRPS sample (filter in-place so um_gs is freed immediately!)
  um_gs <- um_gs[iso %in% CHIRPS_ISOS & !is.na(C1_l0) & !is.na(C1_l1)]
  invisible(gc())

  run_s1_poly(um_gs, "era5_11chirps",    "ERA5-Land K=3 (11 CHIRPS ISOs)",          "P", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_unwt")
  run_s1_poly(um_gs, "era5_11chirps",    "ERA5-Land K=3 (11 CHIRPS ISOs)",          "P", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_popwt")
  run_s1_poly(um_gs, "era5_11chirps",    "ERA5-Land K=3 (11 CHIRPS ISOs)",          "P", 3L, FE_SAT, "Saturated FE", "n_episodes_l0", "fepois")

  no_andean <- !um_gs$iso %in% c("COL", "ECU")
  run_s1_poly(um_gs, "era5_ex_colecu",   "ERA5-Land K=3 (ex-COL/ECU)",              "P", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_unwt",  extra_mask = no_andean)
  run_s1_poly(um_gs, "era5_ex_colecu",   "ERA5-Land K=3 (ex-COL/ECU)",              "P", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_popwt", extra_mask = no_andean)
  run_s1_poly(um_gs, "era5_ex_colecu",   "ERA5-Land K=3 (ex-COL/ECU)",              "P", 3L, FE_SAT, "Saturated FE", "n_episodes_l0", "fepois",    extra_mask = no_andean)
  rm(no_andean)

  run_s1_poly(um_gs, "chirps_11iso",     "CHIRPS K=3 (11 CHIRPS ISOs)",             "C", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_unwt")
  run_s1_poly(um_gs, "chirps_11iso",     "CHIRPS K=3 (11 CHIRPS ISOs)",             "C", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_popwt")
  run_s1_poly(um_gs, "chirps_11iso",     "CHIRPS K=3 (11 CHIRPS ISOs)",             "C", 3L, FE_SAT, "Saturated FE", "n_episodes_l0", "fepois")
  run_s1_poly(um_gs, "chirps_11iso_lead","CHIRPS K=3 (+ t+1 lead placebo)",         "C", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_unwt", add_lead1 = TRUE)
  run_s1_poly(um_gs, "chirps_2020_24",   "CHIRPS K=3 (2020-2024 modern news)",      "C", 3L, FE_SAT, "Saturated FE", "any_flood_pp",  "ols_unwt",
              extra_mask = um_gs$year >= 2020L)

  if (um_gs[, sum(!is.na(C4_l0))] > 1e5) {
    run_s1_poly(um_gs, "chirps_11iso_k4", "CHIRPS K=4 (11 CHIRPS ISOs)", "C", 4L, FE_SAT, "Saturated FE", "any_flood_pp", "ols_unwt")
  }

  # Also check alternate flood outcomes (`n_episodes_l0`, `flood_days_l0`) in OLS
  run_s1_poly(um_gs, "era5_11_ep_ols",   "ERA5-Land K=3 -> Flood episodes", "P", 3L, FE_SAT, "Saturated FE", "n_episodes_l0", "ols_unwt")
  run_s1_poly(um_gs, "chirps_11_ep_ols", "CHIRPS K=3 -> Flood episodes",    "C", 3L, FE_SAT, "Saturated FE", "n_episodes_l0", "ols_unwt")
  run_s1_poly(um_gs, "chirps_11_fd_ols", "CHIRPS K=3 -> Active flood days", "C", 3L, FE_SAT, "Saturated FE", "flood_days_l0", "ols_unwt")

  fwrite(rbindlist(s1_curves), file.path(DIR_TAB, "tab15b_poly_to_flood_curves.csv"))
  fwrite(rbindlist(s1_summ),   file.path(DIR_TAB, "tab15c_poly_to_flood_summary.csv"))
  log_msg("Saved tab15b_poly_to_flood_curves.csv and tab15c_poly_to_flood_summary.csv.")
  rm(um_gs, s1_curves, s1_summ); invisible(gc())
}

# ==============================================================================
# STEP 3 (Section 6.2): Head-to-Head Comparison of CHIRPS Extreme-Rainfall
#                       Functional Forms on `03_panel_full_rainfall.parquet`
# ==============================================================================
if (MODE %in% c("all", "prep_and_flood", "chirps_forms")) {
  log_msg("--- STEP 3: Comparing CHIRPS Extreme-Rainfall Functional Forms (Section 6.2) ---")
  stopifnot(file.exists(JOINED_UNIT_MON_PARQUET))

  pq_names <- names(read_parquet(JOINED_UNIT_MON_PARQUET, as_data_frame = FALSE))
  base_cols <- intersect(c(
    "iso", "admin_code", "adm1_code", "fe_adm1", "year", "month", "year_month", "pop_all",
    "any_flood_l0", "any_flood_pp", "n_episodes_l0", "flood_days_l0",
    "X1_l0", "X2_l0", "X3_l0", "X4_l0", "X1_l1", "X2_l1", "X3_l1", "X4_l1", "windmax", "winddays",
    "C1_l0", "C2_l0", "C3_l0", "C4_l0", "C1_l1", "C2_l1", "C3_l1", "C4_l1",
    "C1_f1", "C2_f1", "C3_f1", "C4_f1"
  ), pq_names)
  um_ch <- as.data.table(read_parquet(JOINED_UNIT_MON_PARQUET, col_select = all_of(base_cols)))
  um_ch <- um_ch[iso %in% CHIRPS_ISOS & year >= 2000L & !is.na(any_flood_l0) & !is.na(C1_l0) & !is.na(C1_l1)]
  invisible(gc())

  m_units_ch <- unique(um_ch[, .(iso, admin_code)])
  iso_yr_ch  <- um_ch[, .(min_yr = min(year), max_yr = max(year)), by = iso]
  pmaps_ch   <- load_panel_maps()
  xwalk_ch <- pmaps_ch$xwalk; smaps_ch <- pmaps_ch$smaps; cmaps_ch <- pmaps_ch$cmaps

  raw_vnames <- c(
    "D1", "D2", "D3", "D4",
    "H25", "H50", "H75", "H125", "Hp99", "Hrl10",
    paste0("B", 1:8),
    "G50", "G80", "G100", "G150",
    "Lp95", "Lp99", "Lp999", "Lrl10",
    "M1d", "M3d"
  )

  ch_mon_list <- list()
  thr_med_list <- list()

  for (ic in CHIRPS_ISOS) {
    s_key <- if (ic == "BRA" && !"BRA" %in% smaps_ch$country) "BRA_STABLE" else ic
    crow <- cmaps_ch[country == s_key]
    if (nrow(crow) == 0L) crow <- cmaps_ch[country == ic]
    stopifnot(nrow(crow) > 0L)

    thr_path <- file.path(PROC_DIR, "chirps_thresholds_by_country", paste0(s_key, "_chirps_thresholds.parquet"))
    thr_dt <- as.data.table(read_parquet(thr_path))[, .(
      region_id = as.character(region_id),
      p95  = pmax(as.numeric(chirps_p95_mm),  20.0),
      p99  = pmax(as.numeric(chirps_p99_mm),  20.0),
      p999 = pmax(as.numeric(chirps_p999_mm), 20.0),
      rl10 = pmax(as.numeric(chirps_rl10_mm), as.numeric(chirps_p999_mm), 20.0)
    )]
    thr_med_list[[ic]] <- thr_dt[!is.na(p99) & !is.na(rl10), .(iso = ic, p99 = p99, rl10 = rl10)]

    sub_f <- crow$output_subfolder[1]
    ch_d <- if (!is.na(sub_f) && nzchar(sub_f)) file.path(CHIRPS_ROOT, crow$country[1], sub_f, "daily") else
      file.path(CHIRPS_ROOT, crow$country[1], "daily")
    min_y <- iso_yr_ch[iso == ic, min_yr] - 1L
    max_y <- iso_yr_ch[iso == ic, max_yr] + 1L

    cd_files <- sort(list.files(ch_d, pattern = "_daily_[0-9]{4}\\.csv$", full.names = TRUE))
    cfy <- as.integer(sub(".*_daily_([0-9]{4})\\.csv$", "\\1", cd_files))
    cd_files <- cd_files[cfy >= min_y & cfy <= max_y]

    d_raw <- rbindlist(lapply(cd_files, function(f) {
      fread(f, select = c("date", "region_id", "prcp_pop_p1"),
            colClasses = list(character = c("date", "region_id"), numeric = "prcp_pop_p1"))
    }))
    d_raw <- d_raw[is.finite(prcp_pop_p1) & prcp_pop_p1 >= 0]
    setorder(d_raw, region_id, date)
    d_raw[, r3d := prcp_pop_p1 + shift(prcp_pop_p1, 1L) + shift(prcp_pop_p1, 2L), by = region_id]
    d_raw <- merge(d_raw, thr_dt, by = "region_id", all.x = TRUE, sort = FALSE)
    d_raw[, `:=`(
      year  = as.integer(substr(date, 1, 4)),
      month = as.integer(substr(date, 6, 7))
    )]
    d_raw[, date := NULL]

    m_agg <- d_raw[, .(
      D1    = sum(prcp_pop_p1)     / (30 * 100),
      D2    = sum(prcp_pop_p1^2)   / (30 * 100^2),
      D3    = sum(prcp_pop_p1^3)   / (30 * 100^3),
      D4    = sum(prcp_pop_p1^4)   / (30 * 100^4),
      H25   = sum(pmax(0, prcp_pop_p1 - 25))  / (30 * 100),
      H50   = sum(pmax(0, prcp_pop_p1 - 50))  / (30 * 100),
      H75   = sum(pmax(0, prcp_pop_p1 - 75))  / (30 * 100),
      H125  = sum(pmax(0, prcp_pop_p1 - 125)) / (30 * 100),
      Hp99  = if (any(is.na(p99)))  NA_real_ else sum(pmax(0, prcp_pop_p1 - p99))  / (30 * 100),
      Hrl10 = if (any(is.na(rl10))) NA_real_ else sum(pmax(0, prcp_pop_p1 - rl10)) / (30 * 100),
      B1    = as.numeric(sum(prcp_pop_p1 >= 0.1 & prcp_pop_p1 < 5)),
      B2    = as.numeric(sum(prcp_pop_p1 >= 5   & prcp_pop_p1 < 10)),
      B3    = as.numeric(sum(prcp_pop_p1 >= 10  & prcp_pop_p1 < 25)),
      B4    = as.numeric(sum(prcp_pop_p1 >= 25  & prcp_pop_p1 < 50)),
      B5    = as.numeric(sum(prcp_pop_p1 >= 50  & prcp_pop_p1 < 75)),
      B6    = as.numeric(sum(prcp_pop_p1 >= 75  & prcp_pop_p1 < 100)),
      B7    = as.numeric(sum(prcp_pop_p1 >= 100 & prcp_pop_p1 < 150)),
      B8    = as.numeric(sum(prcp_pop_p1 >= 150)),
      G50   = as.numeric(sum(prcp_pop_p1 >= 50)),
      G80   = as.numeric(sum(prcp_pop_p1 >= 80)),
      G100  = as.numeric(sum(prcp_pop_p1 >= 100)),
      G150  = as.numeric(sum(prcp_pop_p1 >= 150)),
      Lp95  = if (any(is.na(p95)))  NA_real_ else as.numeric(sum(prcp_pop_p1 > p95)),
      Lp99  = if (any(is.na(p99)))  NA_real_ else as.numeric(sum(prcp_pop_p1 > p99)),
      Lp999 = if (any(is.na(p999))) NA_real_ else as.numeric(sum(prcp_pop_p1 > p999)),
      Lrl10 = if (any(is.na(rl10))) NA_real_ else as.numeric(sum(prcp_pop_p1 > rl10)),
      M1d   = max(prcp_pop_p1) / 100,
      M3d   = if (all(is.na(r3d))) NA_real_ else max(r3d, na.rm = TRUE) / 100
    ), by = .(region_id, year, month)]
    rm(d_raw, thr_dt); invisible(gc())

    m_adm <- map_region_mean(m_agg, ic, m_units_ch, xwalk_ch)
    rm(m_agg)
    m_adm[, ym_idx := year * 12L + month]

    m_l1 <- copy(m_adm)[, ym_idx := ym_idx + 1L][, c("year", "month") := NULL]
    setnames(m_l1, raw_vnames, paste0(raw_vnames, "_l1"))

    m_f1 <- copy(m_adm)[, ym_idx := ym_idx - 1L][, c("year", "month") := NULL]
    setnames(m_f1, raw_vnames, paste0(raw_vnames, "_f1"))

    m_cur <- m_adm[year >= (min_y + 1L) & year <= (max_y - 1L)]
    setnames(m_cur, raw_vnames, paste0(raw_vnames, "_l0"))
    m_cur <- merge(m_cur, m_l1, by = c("admin_code", "ym_idx"), all.x = TRUE)
    m_cur <- merge(m_cur, m_f1, by = c("admin_code", "ym_idx"), all.x = TRUE)
    if (!"C4_f1" %in% names(um_ch)) {
      ch_m_dir <- sub("/daily$", "/monthly", ch_d)
      cm_files <- sort(list.files(ch_m_dir, pattern = "_monthly_[0-9]{4}\\.csv$", full.names = TRUE))
      cm_yrs <- as.integer(sub(".*_([0-9]{4})\\.csv$", "\\1", cm_files))
      cm_files <- cm_files[cm_yrs >= min_y & cm_yrs <= max_y]
      c4_raw <- rbindlist(lapply(cm_files, function(f) {
        fread(f, select = c("region_id", "month", "prcp_pop_p4"),
              colClasses = list(character = c("region_id", "month"), numeric = "prcp_pop_p4"))
      }))
      c4_raw[, `:=`(year = as.integer(substr(month, 1, 4)), cal_m = as.integer(substr(month, 6, 7)))]
      c4_raw[, month := cal_m][, cal_m := NULL]
      c4_map <- map_region_mean(c4_raw, ic, m_units_ch, xwalk_ch)
      c4_f1_dt <- c4_map[, .(admin_code, ym_idx = year * 12L + month - 1L, C4_f1 = prcp_pop_p4 / (30 * 100^4))]
      m_cur <- merge(m_cur, c4_f1_dt, by = c("admin_code", "ym_idx"), all.x = TRUE)
    }
    m_cur[, ym_idx := NULL]
    ch_mon_list[[ic]] <- m_cur
    rm(m_adm, m_l1, m_f1, m_cur); invisible(gc())
    log_msg("  Built CHIRPS monthly functional forms for ", ic)
  }

  thr_all_dt <- rbindlist(thr_med_list)
  med_p99_mm  <- median(thr_all_dt$p99,  na.rm = TRUE)
  med_rl10_mm <- median(thr_all_dt$rl10, na.rm = TRUE)
  log_msg(sprintf("11-ISO CHIRPS median unit thresholds (>=20mm floor): p99 = %.1f mm | RL10 = %.1f mm",
                  med_p99_mm, med_rl10_mm))

  ch_all <- rbindlist(ch_mon_list, use.names = TRUE)
  rm(ch_mon_list, thr_med_list, thr_all_dt); invisible(gc())

  um_ch <- merge(um_ch, ch_all, by = c("admin_code", "year", "month"), all.x = TRUE, sort = FALSE)
  rm(ch_all); invisible(gc())

  # Add C4_f1 check / common non-missing sample across all lag0 + lag1 functional forms
  req_ch <- c(
    paste0("C", 1:4, "_l0"), paste0("C", 1:4, "_l1"),
    paste0(raw_vnames, "_l0"), paste0(raw_vnames, "_l1")
  )
  um_ch <- um_ch[complete.cases(um_ch[, ..req_ch])]
  invisible(gc())
  log_msg("Exact common 11-ISO CHIRPS functional-form sample: N = ", format(nrow(um_ch), big.mark = ","), " unit-months.")

  # Check exact agreement between grid-cell linear rain C1 and daily-sum linear rain D1
  c1_d1_cor <- um_ch[, cor(C1_l0, D1_l0, use = "complete.obs")]
  c1_d1_mad <- um_ch[, median(abs(C1_l0 - D1_l0), na.rm = TRUE)]
  log_msg(sprintf("Linear rain check C1_l0 vs D1_l0: cor = %.6f | median |C1 - D1| = %.3e", c1_d1_cor, c1_d1_mad))

  x_ctrl <- "X1_l0 + X2_l0 + X3_l0 + X4_l0 + X1_l1 + X2_l1 + X3_l1 + X4_l1 + windmax + winddays"
  FE_SAT <- "admin_code^month + fe_adm1^year_month"

  # Baseline null models (temperature K=4 + wind + Saturated FE only)
  m0_unwt <- feols(as.formula(paste("any_flood_pp ~", x_ctrl, "|", FE_SAT)),
                   data = um_ch, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
  wr2_0_unwt <- as.numeric(r2(m0_unwt, "wr2"))
  n_est_lpm  <- as.integer(m0_unwt$nobs)
  rm(m0_unwt); invisible(gc())

  m0_pop <- feols(as.formula(paste("any_flood_pp ~", x_ctrl, "|", FE_SAT)),
                  data = um_ch, weights = ~pop_all, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
  wr2_0_pop <- as.numeric(r2(m0_pop, "wr2"))
  rm(m0_pop); invisible(gc())

  m0_poi <- fepois(as.formula(paste("n_episodes_l0 ~", x_ctrl, "|", FE_SAT)),
                   data = um_ch, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
  ll_0_poi   <- as.numeric(logLik(m0_poi))
  n_act_poi  <- as.integer(m0_poi$nobs)
  rm(m0_poi); invisible(gc())
  log_msg(sprintf("Baseline null models fit: N=%s (active Poisson N=%s, LL0=%.1f)",
                  format(nrow(um_ch), big.mark = ","), format(n_act_poi, big.mark = ","), ll_0_poi))

  # Helper: evaluate linear combination w'b and SE
  eval_lc <- function(cf, V, w_named, sc = 1.0) {
    nms <- names(w_named)
    wv  <- as.numeric(w_named)
    est <- sc * sum(wv * cf[nms])
    se  <- sc * sqrt(max(0, as.numeric(t(wv) %*% V[nms, nms, drop = FALSE] %*% wv)))
    list(est = est, se = se)
  }

  # Curve grid (include 2.5 mm for the [0.1, 5) bin alongside 0, 5, 10, ..., 200)
  R_CURVE <- sort(unique(c(0, 2.5, seq(5, 200, by = 5))))

  # Build weight vector over (vars_l0, vars_l1) for a 1-day shock at R mm vs. 0 mm (cumulative lag 0+1)
  curve_weights_R <- function(spec_type, vars_base, R_val) {
    if (R_val == 0) {
      w1 <- rep(0.0, length(vars_base))
    } else if (spec_type == "poly") {
      K <- length(vars_base)
      w1 <- ((R_val / 100)^(1:K)) / 30
    } else if (spec_type == "hinge50") {
      w1 <- c((R_val / 100) / 30, (max(0, R_val - 50) / 100) / 30)
    } else if (spec_type == "hinge_p99") {
      w1 <- c((R_val / 100) / 30, (max(0, R_val - med_p99_mm) / 100) / 30)
    } else if (spec_type == "hinge_rl10") {
      w1 <- c((R_val / 100) / 30, (max(0, R_val - med_rl10_mm) / 100) / 30)
    } else if (spec_type == "spline3") {
      w1 <- c((R_val / 100) / 30,
              (max(0, R_val - 25) / 100) / 30,
              (max(0, R_val - 75) / 100) / 30,
              (max(0, R_val - 125) / 100) / 30)
    } else if (spec_type == "bins") {
      b_idx <- if (R_val < 0.1) 0L else if (R_val < 5) 1L else if (R_val < 10) 2L else
        if (R_val < 25) 3L else if (R_val < 50) 4L else if (R_val < 75) 5L else
          if (R_val < 100) 6L else if (R_val < 150) 7L else 8L
      w1 <- as.numeric(1:8 == b_idx)
    } else {
      stop("Unknown curve spec_type: ", spec_type)
    }
    setNames(c(w1, w1), c(paste0(vars_base, "_l0"), paste0(vars_base, "_l1")))
  }

  specs_62 <- list(
    list(id = "poly_k1",        fam = "1. Polynomials",             lab = "Linear total rain (K=1)",              vars = "C1",                         has_base = TRUE,  has_f1 = TRUE,  ctype = "poly",       unit_lab = "1 day at 150 mm"),
    list(id = "poly_k2",        fam = "1. Polynomials",             lab = "Quadratic daily rain (K=2)",           vars = c("C1", "C2"),                has_base = TRUE,  has_f1 = TRUE,  ctype = "poly",       unit_lab = "1 day at 150 mm"),
    list(id = "poly_k3_grid",   fam = "1. Polynomials",             lab = "Cubic daily rain (K=3, grid-cell)",    vars = c("C1", "C2", "C3"),          has_base = TRUE,  has_f1 = TRUE,  ctype = "poly",       unit_lab = "1 day at 150 mm"),
    list(id = "poly_k3_adm",    fam = "1. Polynomials",             lab = "Cubic daily rain (K=3, admin-day)",    vars = c("D1", "D2", "D3"),          has_base = TRUE,  has_f1 = TRUE,  ctype = "poly",       unit_lab = "1 day at 150 mm"),
    list(id = "poly_k4",        fam = "1. Polynomials",             lab = "Quartic daily rain (K=4)",             vars = c("C1", "C2", "C3", "C4"),    has_base = TRUE,  has_f1 = TRUE,  ctype = "poly",       unit_lab = "1 day at 150 mm"),
    list(id = "hinge_50mm",     fam = "2. Hinges, Spline & Bins",   lab = "Piecewise hinge (>50 mm)",             vars = c("C1", "H50"),               has_base = TRUE,  has_f1 = TRUE,  ctype = "hinge50",    unit_lab = "1 day at 150 mm"),
    list(id = "local_hinge_p99",fam = "2. Hinges, Spline & Bins",   lab = "Local-climate p99 hinge",              vars = c("C1", "Hp99"),              has_base = TRUE,  has_f1 = TRUE,  ctype = "hinge_p99",  unit_lab = "1 day at 150 mm"),
    list(id = "local_hinge_rl10",fam= "2. Hinges, Spline & Bins",   lab = "Local-climate RL10 hinge",             vars = c("C1", "Hrl10"),             has_base = TRUE,  has_f1 = TRUE,  ctype = "hinge_rl10", unit_lab = "1 day at 150 mm"),
    list(id = "spline_3knot",   fam = "2. Hinges, Spline & Bins",   lab = "3-knot linear spline (25/75/125 mm)",  vars = c("C1", "H25", "H75", "H125"),has_base = TRUE,  has_f1 = TRUE,  ctype = "spline3",    unit_lab = "1 day at 150 mm"),
    list(id = "nonparam_bins",  fam = "2. Hinges, Spline & Bins",   lab = "Non-parametric 9 daily mm bins",       vars = paste0("B", 1:8),             has_base = TRUE,  has_f1 = TRUE,  ctype = "bins",       unit_lab = "1 day >= 150 mm"),
    list(id = "k1_plus_p99",    fam = "3. Linear + Tail Indicator", lab = "K=1 + Days > local p99",               vars = c("C1", "Lp99"),              has_base = TRUE,  has_f1 = TRUE,  ctype = "k1_tail",    unit_lab = "+1 extreme day | K=1"),
    list(id = "k1_plus_p999",   fam = "3. Linear + Tail Indicator", lab = "K=1 + Days > local p99.9",             vars = c("C1", "Lp999"),             has_base = TRUE,  has_f1 = TRUE,  ctype = "k1_tail",    unit_lab = "+1 extreme day | K=1"),
    list(id = "k1_plus_rl10",   fam = "3. Linear + Tail Indicator", lab = "K=1 + Days > local 1-in-10-yr (RL10)", vars = c("C1", "Lrl10"),             has_base = TRUE,  has_f1 = TRUE,  ctype = "k1_tail",    unit_lab = "+1 extreme day | K=1"),
    list(id = "k1_plus_ge50",   fam = "3. Linear + Tail Indicator", lab = "K=1 + Days >= 50 mm",                  vars = c("C1", "G50"),               has_base = TRUE,  has_f1 = TRUE,  ctype = "k1_tail",    unit_lab = "+1 extreme day | K=1"),
    list(id = "k1_plus_ge100",  fam = "3. Linear + Tail Indicator", lab = "K=1 + Days >= 100 mm",                 vars = c("C1", "G100"),              has_base = TRUE,  has_f1 = TRUE,  ctype = "k1_tail",    unit_lab = "+1 extreme day | K=1"),
    list(id = "k1_plus_max3d",  fam = "3. Linear + Tail Indicator", lab = "K=1 + Monthly max 3-day rain",         vars = c("C1", "M3d"),               has_base = TRUE,  has_f1 = TRUE,  ctype = "k1_tail",    unit_lab = "+100 mm max 3d | K=1"),
    list(id = "days_gt_p95",    fam = "4. Standalone Tail Counts",  lab = "Days > local p95 (>=20 mm)",           vars = "Lp95",                       has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_gt_p99",    fam = "4. Standalone Tail Counts",  lab = "Days > local p99 (>=20 mm)",           vars = "Lp99",                       has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_gt_p999",   fam = "4. Standalone Tail Counts",  lab = "Days > local p99.9 (>=20 mm)",         vars = "Lp999",                      has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_gt_rl10",   fam = "4. Standalone Tail Counts",  lab = "Days > local 1-in-10-yr (RL10)",       vars = "Lrl10",                      has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_ge_50mm",   fam = "5. Standalone Abs. & Maxima",lab = "Days >= 50 mm",                        vars = "G50",                        has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_ge_80mm",   fam = "5. Standalone Abs. & Maxima",lab = "Days >= 80 mm",                        vars = "G80",                        has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_ge_100mm",  fam = "5. Standalone Abs. & Maxima",lab = "Days >= 100 mm",                       vars = "G100",                       has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "days_ge_150mm",  fam = "5. Standalone Abs. & Maxima",lab = "Days >= 150 mm",                       vars = "G150",                       has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+1 extreme day"),
    list(id = "max_1d_mm",      fam = "5. Standalone Abs. & Maxima",lab = "Monthly max 1-day rain (+100 mm)",     vars = "M1d",                        has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+100 mm max 1d"),
    list(id = "max_3d_mm",      fam = "5. Standalone Abs. & Maxima",lab = "Monthly max 3-day rain (+100 mm)",     vars = "M3d",                        has_base = FALSE, has_f1 = TRUE,  ctype = "scalar",     unit_lab = "+100 mm max 3d")
  )

  curves_18a <- list()
  rows_18b   <- list()

  for ( idx_s in seq_along(specs_62) ) {
    sp <- specs_62[[idx_s]]
    vl0 <- paste0(sp$vars, "_l0")
    vl1 <- paste0(sp$vars, "_l1")
    vall <- c(vl0, vl1)
    k_par <- length(sp$vars)
    df_tot <- 2L * k_par
    rhs_m <- paste(c(vall, x_ctrl), collapse = " + ")

    # Mean events/year for scalar or k1_tail day-count specs
    tail_v <- if (sp$ctype == "k1_tail") sp$vars[2] else if (sp$ctype == "scalar") sp$vars[1] else NA_character_
    ev_yr <- if (!is.na(tail_v) && !tail_v %in% c("M1d", "M3d")) {
      12.0 * mean(um_ch[[paste0(tail_v, "_l0")]], na.rm = TRUE)
    } else NA_real_

    # Benchmark weight vector (cum lag 0+1)
    w_bench <- if (sp$ctype == "scalar") {
      setNames(c(1.0, 1.0), c(vl0, vl1))
    } else if (sp$ctype == "k1_tail") {
      setNames(c(1.0, 1.0), c(paste0(sp$vars[2], "_l0"), paste0(sp$vars[2], "_l1")))
    } else {
      curve_weights_R(sp$ctype, sp$vars, 150.0)
    }
    w_100 <- if (sp$ctype %in% c("scalar", "k1_tail")) {
      w_bench
    } else {
      curve_weights_R(sp$ctype, sp$vars, 100.0)
    }

    # 1. Unweighted LPM
    f_un <- feols(as.formula(paste("any_flood_pp ~", rhs_m, "|", FE_SAT)),
                  data = um_ch, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    cf_un <- coef(f_un); V_un <- vcov(f_un)
    F_un  <- wald_f_stat(cf_un, V_un, vall)
    dwr2_un <- 1e4 * (as.numeric(r2(f_un, "wr2")) - wr2_0_unwt)
    b_un  <- eval_lc(cf_un, V_un, w_bench, 1.0)
    b100_un <- eval_lc(cf_un, V_un, w_100, 1.0)
    rm(f_un); invisible(gc())

    # 2. Pop-weighted LPM
    f_pw <- feols(as.formula(paste("any_flood_pp ~", rhs_m, "|", FE_SAT)),
                  data = um_ch, weights = ~pop_all, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    cf_pw <- coef(f_pw); V_pw <- vcov(f_pw)
    F_pw  <- wald_f_stat(cf_pw, V_pw, vall)
    dwr2_pw <- 1e4 * (as.numeric(r2(f_pw, "wr2")) - wr2_0_pop)
    b_pw  <- eval_lc(cf_pw, V_pw, w_bench, 1.0)
    rm(f_pw); invisible(gc())

    # 3. FE Poisson
    f_po <- fepois(as.formula(paste("n_episodes_l0 ~", rhs_m, "|", FE_SAT)),
                   data = um_ch, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    cf_po <- coef(f_po); V_po <- vcov(f_po)
    F_po  <- wald_f_stat(cf_po, V_po, vall)
    dll_po  <- as.numeric(logLik(f_po)) - ll_0_poi
    daic_po <- -2 * dll_po + 2 * df_tot
    dbic_po <- -2 * dll_po + df_tot * log(n_act_poi)
    b_po  <- eval_lc(cf_po, V_po, w_bench, 100.0)
    rm(f_po); invisible(gc())

    # 4. Future-month lead placebo (`t+1`) in Unweighted LPM
    pl_F <- NA_real_; pl_p <- NA_real_
    if (sp$has_f1) {
      vf1 <- paste0(sp$vars, "_f1")
      ok_f <- complete.cases(um_ch[, ..vf1])
      sub_f <- if (all(ok_f)) NULL else which(ok_f)
      f_pl <- feols(as.formula(paste("any_flood_pp ~", paste(c(vall, vf1, x_ctrl), collapse = " + "), "|", FE_SAT)),
                    data = um_ch, subset = sub_f, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
      cf_pl <- coef(f_pl); V_pl <- vcov(f_pl)
      pl_F <- wald_f_stat(cf_pl, V_pl, vf1)
      pl_p <- if (!is.na(pl_F)) pchisq(pl_F * length(vf1), df = length(vf1), lower.tail = FALSE) else NA_real_
      rm(f_pl, ok_f, sub_f); invisible(gc())
    }

    # Evaluate continuous / bin response curves across R_CURVE
    if (!sp$ctype %in% c("scalar", "k1_tail")) {
      for (mdl_info in list(
        list(nm = "ols_unwt",  cf = cf_un, V = V_un, sc = 1.0),
        list(nm = "ols_popwt", cf = cf_pw, V = V_pw, sc = 1.0),
        list(nm = "fepois",    cf = cf_po, V = V_po, sc = 100.0)
      )) {
        cv_rows <- lapply(R_CURVE, function(rv) {
          wv <- curve_weights_R(sp$ctype, sp$vars, rv)
          res <- eval_lc(mdl_info$cf, mdl_info$V, wv, mdl_info$sc)
          data.table(
            spec_id = sp$id, spec_label = sp$lab, family = sp$fam,
            k_params_per_lag = k_par, df_total = df_tot, model = mdl_info$nm,
            rain_mm = rv, est = res$est, se = res$se
          )
        })
        curves_18a[[length(curves_18a) + 1L]] <- rbindlist(cv_rows)
      }
    }

    rows_18b[[idx_s]] <- data.table(
      spec_order = idx_s,
      spec_id = sp$id,
      family = sp$fam,
      spec_label = sp$lab,
      k_params_per_lag = k_par,
      df_total = df_tot,
      has_base_rain = sp$has_base,
      events_per_unit_yr = ev_yr,
      benchmark_shock = sp$unit_lab,
      n_obs = n_est_lpm,
      n_active_pois = n_act_poi,
      lpm_est = b_un$est, lpm_se = b_un$se, lpm_t = b_un$est / b_un$se,
      lpm_100mm_est = b100_un$est, lpm_100mm_se = b100_un$se,
      lpm_wald_F = F_un, lpm_dwr2_x1e4 = dwr2_un,
      pop_est = b_pw$est, pop_se = b_pw$se, pop_t = b_pw$est / b_pw$se,
      pop_wald_F = F_pw, pop_dwr2_x1e4 = dwr2_pw,
      pois_est = b_po$est, pois_se = b_po$se, pois_t = b_po$est / b_po$se,
      pois_wald_F = F_po, pois_delta_ll = dll_po,
      pois_delta_aic = daic_po, pois_delta_bic = dbic_po,
      placebo_lead1_F = pl_F, placebo_lead1_p = pl_p
    )
    log_msg(sprintf("  6.2 %-36s | df=%2d | LPM=%+6.2f (F=%5.1f) | Pois dLL=%+7.1f (dBIC=%+8.1f) | pl_p=%s",
                    sp$lab, df_tot, b_un$est, F_un, dll_po, dbic_po,
                    if (is.na(pl_p)) "NA" else sprintf("%.2f", pl_p)))
  }

  dt_18b <- rbindlist(rows_18b)
  ll_k1  <- dt_18b[spec_id == "poly_k1", pois_delta_ll]
  bic_k1 <- dt_18b[spec_id == "poly_k1", pois_delta_bic]
  wr2_k1 <- dt_18b[spec_id == "poly_k1", lpm_dwr2_x1e4]
  dt_18b[, `:=`(
    pois_dll_vs_k1      = pois_delta_ll - ll_k1,
    pois_bic_gain_vs_k1 = -0.5 * (pois_delta_bic - bic_k1),
    lpm_dwr2_vs_k1      = lpm_dwr2_x1e4 - wr2_k1
  )]

  fwrite(rbindlist(curves_18a), file.path(DIR_TAB, "tab18a_temp_panel_chirps_form_curves.csv"))
  fwrite(dt_18b,                file.path(DIR_TAB, "tab18b_temp_panel_chirps_form_horserace.csv"))

  # 5. Clean df-explicit Encompassing & Incremental Tests on top of Grid-cell Poly 3 (df = 6)
  #    Every model includes common linear monthly rain C1_l0 + C1_l1 ONCE (zero C1/D1 duplicate collinearity),
  #    testing Grid-cell curvature (C2, C3; df_A = 4) vs. alternative nonlinear/local tail terms B (df_B).
  ll_k3_grid  <- dt_18b[spec_id == "poly_k3_grid", pois_delta_ll]
  bic_k3_grid <- dt_18b[spec_id == "poly_k3_grid", pois_delta_bic]
  wr2_k3_grid <- dt_18b[spec_id == "poly_k3_grid", lpm_dwr2_x1e4]

  nest_pairs <- list(
    list(id = "grid_k3_vs_adm_k3",    labA = "Grid-cell curvature (C2, C3)", labB = "Admin-day curvature (D2, D3)",      vB = c("D2", "D3")),
    list(id = "grid_k3_vs_spline3",   labA = "Grid-cell curvature (C2, C3)", labB = "3-knot spline hinges (25/75/125)",  vB = c("H25", "H75", "H125")),
    list(id = "grid_k3_vs_k4",        labA = "Grid-cell curvature (C2, C3)", labB = "Quartic term (C4)",                 vB = "C4"),
    list(id = "grid_k3_vs_hinge50",   labA = "Grid-cell curvature (C2, C3)", labB = "Fixed >50 mm hinge",                vB = "H50"),
    list(id = "grid_k3_vs_ge100",     labA = "Grid-cell curvature (C2, C3)", labB = "Fixed Days >= 100 mm",              vB = "G100"),
    list(id = "grid_k3_vs_rl10",      labA = "Grid-cell curvature (C2, C3)", labB = "Local Days > 1-in-10-yr (RL10)",    vB = "Lrl10"),
    list(id = "grid_k3_vs_loc_rl10h", labA = "Grid-cell curvature (C2, C3)", labB = "Local-climate RL10 hinge",          vB = "Hrl10"),
    list(id = "grid_k3_vs_loc_p99h",  labA = "Grid-cell curvature (C2, C3)", labB = "Local-climate p99 hinge",           vB = "Hp99"),
    list(id = "grid_k3_vs_max3d",     labA = "Grid-cell curvature (C2, C3)", labB = "Monthly max 3-day rain (+100 mm)",  vB = "M3d")
  )

  nest_rows <- lapply(nest_pairs, function(np) {
    tBase <- c("C1_l0", "C1_l1")
    tA    <- c("C2_l0", "C3_l0", "C2_l1", "C3_l1")
    tB    <- c(paste0(np$vB, "_l0"), paste0(np$vB, "_l1"))
    rhs_j <- paste(c(tBase, tA, tB, x_ctrl), collapse = " + ")

    fj_un <- feols(as.formula(paste("any_flood_pp ~", rhs_j, "|", FE_SAT)),
                   data = um_ch, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    FA_un <- wald_f_stat(coef(fj_un), vcov(fj_un), tA)
    FB_un <- wald_f_stat(coef(fj_un), vcov(fj_un), tB)
    dwr2_j <- 1e4 * (as.numeric(r2(fj_un, "wr2")) - wr2_0_unwt)
    rm(fj_un); invisible(gc())

    fj_po <- fepois(as.formula(paste("n_episodes_l0 ~", rhs_j, "|", FE_SAT)),
                    data = um_ch, cluster = ~adm1_code, notes = FALSE, lean = TRUE)
    FA_po <- wald_f_stat(coef(fj_po), vcov(fj_po), tA)
    FB_po <- wald_f_stat(coef(fj_po), vcov(fj_po), tB)
    dll_j <- as.numeric(logLik(fj_po)) - ll_0_poi
    df_j  <- length(tBase) + length(tA) + length(tB)
    dbic_j <- -2 * dll_j + df_j * log(n_act_poi)
    rm(fj_po); invisible(gc())

    data.table(
      pair_id = np$id, spec_A = np$labA, spec_B = np$labB,
      df_A = length(tA), df_B = length(tB), df_joint = df_j,
      lpm_F_A_given_B = FA_un, lpm_p_A_given_B = pchisq(FA_un * length(tA), df = length(tA), lower.tail = FALSE),
      lpm_F_B_given_A = FB_un, lpm_p_B_given_A = pchisq(FB_un * length(tB), df = length(tB), lower.tail = FALSE),
      lpm_add_dwr2_over_k3 = dwr2_j - wr2_k3_grid,
      pois_F_A_given_B = FA_po, pois_p_A_given_B = pchisq(FA_po * length(tA), df = length(tA), lower.tail = FALSE),
      pois_F_B_given_A = FB_po, pois_p_B_given_A = pchisq(FB_po * length(tB), df = length(tB), lower.tail = FALSE),
      pois_joint_delta_ll = dll_j,
      pois_add_dll_over_k3 = dll_j - ll_k3_grid,
      pois_add_bic_gain_over_k3 = -0.5 * (dbic_j - bic_k3_grid)
    )
  })
  tab18c <- rbindlist(nest_rows)
  fwrite(tab18c, file.path(DIR_TAB, "tab18c_temp_panel_chirps_nesting_tests.csv"))
  print(tab18c)
  log_msg("Saved tab18a..tab18c (Section 6.2 df-penalized CHIRPS functional forms). Done!")
}
