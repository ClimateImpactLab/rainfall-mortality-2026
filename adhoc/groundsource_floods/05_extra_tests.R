#!/usr/bin/env Rscript
# ==============================================================================
# 05_extra_tests.R
#
# Pluvial vs. Fluvial Mechanisms on Monthly Groundsource Floods (20 countries):
#   - A1: Local rainfall vs. upstream routed river flow across flood footprint
#         tiers (Hyper-local <=50 km2, Main <=1,000 km2, Regional 50-5,000 km2,
#         All <=5,000 km2) -> `tab07a_flow_by_footprint.csv`.
#   - A2: Simultaneous interactions of local rain and upstream inflow with
#         within-country ranks of `urban_share`, `hand_pop_lt_5m` (riverine
#         floodplain), `wettest_day_mm` (adaptation), and `log_gdppc`
#         -> `tab07b_flow_urban_hand_interactions.csv`.
#   - A3: Joint horse-race estimated separately across 4 Urban x Riverine-HAND
#         terrain archetypes -> `tab07c_flow_archetypes.csv`.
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

t0_all <- Sys.time()
log_step <- function(...) {
  el <- round(as.numeric(difftime(Sys.time(), t0_all, units = "secs")), 1)
  message(sprintf("[%6.1fs] %s", el, paste0(...)))
}

# Load canonical unit crosswalk + traits built in Step 03
units <- as.data.table(read_parquet(file.path(DIR_DATA, "unit_crosswalk_and_traits.parquet")))
log_step("Loaded unit crosswalk & traits: ", nrow(units), " regions.")

# ==============================================================================
# Pluvial vs. Fluvial Mechanisms (Local Rain vs. Upstream Flow x Traits)
# ==============================================================================
log_step("--- Local rainfall vs. upstream routed flow mechanisms ---")

mon_fl <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
  select(
    climate_country, region_id, year, month,
    episodes_local, episodes_main, episodes_broad,
    prcp_total_mm, upstream_pop_p1, tmean_c
  ) |>
  filter(!is.na(prcp_total_mm) & !is.na(upstream_pop_p1) & !is.na(tmean_c)) |>
  collect() |>
  as.data.table()

u_cols_a <- intersect(
  c("climate_country", "region_id", "cluster_int",
    "rk_urban_share", "rk_hand_pop_lt_5m", "rk_wettest_day_mm", "rk_log_gdppc"),
  names(units)
)
mon_fl <- merge(mon_fl, units[, ..u_cols_a], by = c("climate_country", "region_id"), all.x = TRUE)

mon_fl[, `:=`(
  sd_rain = sd(prcp_total_mm, na.rm = TRUE),
  sd_up   = sd(upstream_pop_p1, na.rm = TRUE)
), by = .(climate_country, region_id)]
mon_fl <- mon_fl[!is.na(sd_rain) & sd_rain > 0 & !is.na(sd_up) & sd_up > 0]
mon_fl[, `:=`(
  z_local_rain   = (prcp_total_mm - mean(prcp_total_mm)) / sd_rain,
  z_upstream     = (upstream_pop_p1 - mean(upstream_pop_p1)) / sd_up,
  episodes_large = pmax(0L, as.integer(episodes_broad) - as.integer(episodes_local))
), by = .(climate_country, region_id)]

mon_fl[, unit_moy := .GRP, by = .(climate_country, region_id, month)]
mon_fl[, ctry_ym  := .GRP, by = .(climate_country, year, month)]

log_step("Flow-mechanism panel ready: ", format(nrow(mon_fl), big.mark = ","),
         " unit-months across ", uniqueN(mon_fl$climate_country), " countries.")

# --- A1: Footprint-size comparison ---
fp_specs <- list(
  list(lhs = "episodes_local", label = "Hyper-local (<= 50 km2, rep-pt)"),
  list(lhs = "episodes_main",  label = "Main (<= 1,000 km2)"),
  list(lhs = "episodes_large", label = "Regional/non-local (50-5,000 km2)"),
  list(lhs = "episodes_broad", label = "All footprints (<= 5,000 km2)")
)
a1_rows <- lapply(fp_specs, function(sp) {
  mod <- fepois(
    as.formula(paste0(sp$lhs, " ~ z_local_rain + z_upstream + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym")),
    data = mon_fl, cluster = ~cluster_int, notes = FALSE, lean = TRUE
  )
  ct <- coeftable(mod)
  n_u <- nobs(mod)
  rm(mod); invisible(gc())
  b_loc <- ct["z_local_rain", 1]; b_up <- ct["z_upstream", 1]
  data.table(
    footprint = sp$label,
    lhs = sp$lhs,
    n_obs = n_u,
    beta_local_rain = b_loc,
    se_local_rain = ct["z_local_rain", 2],
    beta_upstream = b_up,
    se_upstream = ct["z_upstream", 2],
    upstream_share_pct = 100 * b_up / (b_loc + b_up)
  )
})
tab07a <- rbindlist(a1_rows)
fwrite(tab07a, file.path(DIR_TAB, "tab07a_flow_by_footprint.csv"))

# --- A2: Simultaneous Urban, HAND, Adaptation, Income interactions ---
fl_het <- mon_fl[!is.na(rk_urban_share) & !is.na(rk_hand_pop_lt_5m) & !is.na(rk_wettest_day_mm) & !is.na(rk_log_gdppc)]
fl_het[, `:=`(
  c_urb  = rk_urban_share - 0.5,
  c_hand = rk_hand_pop_lt_5m - 0.5,
  c_wet  = rk_wettest_day_mm - 0.5,
  c_gdp  = rk_log_gdppc - 0.5
)]

m_a2_uh <- fepois(
  episodes_main ~ z_local_rain + z_upstream +
    z_local_rain:c_urb + z_local_rain:c_hand +
    z_upstream:c_urb + z_upstream:c_hand +
    tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
  data = fl_het, cluster = ~cluster_int, notes = FALSE, lean = TRUE
)
m_a2_full <- fepois(
  episodes_main ~ z_local_rain + z_upstream +
    z_local_rain:c_urb + z_local_rain:c_hand + z_local_rain:c_wet + z_local_rain:c_gdp +
    z_upstream:c_urb + z_upstream:c_hand + z_upstream:c_wet + z_upstream:c_gdp +
    tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
  data = fl_het, cluster = ~cluster_int, notes = FALSE, lean = TRUE
)

tidy_ct <- function(mod, model_name) {
  ct <- as.data.table(coeftable(mod), keep.rownames = "term")
  setnames(ct, c("term", "est", "se", "tval", "pval"))
  ct[, `:=`(model = model_name, n_obs = nobs(mod))]
  ct
}
tab07b <- rbind(
  tidy_ct(m_a2_uh, "Urban + HAND joint interaction"),
  tidy_ct(m_a2_full, "Full 4-trait joint interaction (+ Adaptation & Income)")
)
fwrite(tab07b, file.path(DIR_TAB, "tab07b_flow_urban_hand_interactions.csv"))
rm(m_a2_uh, m_a2_full); invisible(gc())

# --- A3: 4 Physical Archetypes (Urban x Riverine Floodplain HAND) ---
fl_het[, archetype := fcase(
  rk_urban_share < 0.5  & rk_hand_pop_lt_5m < 0.5,  "1. Rural, upland (low HAND)",
  rk_urban_share < 0.5  & rk_hand_pop_lt_5m >= 0.5, "2. Rural, floodplain (high HAND<5m)",
  rk_urban_share >= 0.5 & rk_hand_pop_lt_5m < 0.5,  "3. Urban, upland (low HAND)",
  default                                         = "4. Urban, floodplain (high HAND<5m)"
)]

arch_levels <- sort(unique(fl_het$archetype))
a3_rows <- lapply(arch_levels, function(ar) {
  sd_a <- fl_het[archetype == ar]
  mod <- fepois(
    episodes_main ~ z_local_rain + z_upstream + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
    data = sd_a, cluster = ~cluster_int, notes = FALSE, lean = TRUE
  )
  ct <- coeftable(mod)
  n_u <- nobs(mod)
  n_reg <- uniqueN(sd_a[, .(climate_country, region_id)])
  rm(mod, sd_a); invisible(gc())
  data.table(
    archetype = ar,
    n_units = n_reg,
    n_active_obs = n_u,
    beta_local_rain = ct["z_local_rain", 1],
    se_local_rain = ct["z_local_rain", 2],
    beta_upstream = ct["z_upstream", 1],
    se_upstream = ct["z_upstream", 2],
    upstream_to_local_ratio = ct["z_upstream", 1] / ct["z_local_rain", 1]
  )
})
tab07c <- rbindlist(a3_rows)
fwrite(tab07c, file.path(DIR_TAB, "tab07c_flow_archetypes.csv"))
rm(mon_fl, fl_het); invisible(gc())
log_step("Pluvial vs. fluvial mechanism tests complete (tab07a..tab07c).")
