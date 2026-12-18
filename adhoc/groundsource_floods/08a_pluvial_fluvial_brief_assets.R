#!/usr/bin/env Rscript
# ==============================================================================
# 08a_pluvial_fluvial_brief_assets.R
#
# Builds summary diagnostics, robustness checks (ADM1 x year-month FE and
# full-panel balanced LPM), a dedicated 3-panel vector PDF figure, and LaTeX
# macros for the self-contained 4-slide coauthor deck:
#   output/slides/pluvial_vs_fluvial_groundsource.tex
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
  library(ggplot2)
  library(patchwork)
  library(fixest)
})

N_TH <- max(1L, min(4L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))))
data.table::setDTthreads(N_TH)
suppressWarnings(fixest::setFixest_nthreads(1L))

dirs <- out_dirs("groundsource_floods")
DIR_DATA <- dirs$data
DIR_FIG  <- dirs$fig
DIR_TAB  <- dirs$tab
DIR_TEX  <- file.path(DIR_TAB, "tex")
dir.create(DIR_TEX, recursive = TRUE, showWarnings = FALSE)

PROC_DIR <- Sys.getenv(
  "GROUNDSOURCE_PROC_DIR",
  unset = "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)

# Bearpark Beamer palette
INK    <- "#2B2D42"
CORAL  <- "#DE3E56"
BLUE   <- "#3B82F6"
TEAL   <- "#0D9488"
AMBER  <- "#D97706"
GREY   <- "#6B7280"

fmt_int <- function(x) formatC(round(as.numeric(x)), format = "f", digits = 0, big.mark = ",")
fmt_dec <- function(x, d = 2) formatC(as.numeric(x), format = "f", digits = d)
fmt_sgn <- function(x, d = 3) {
  v <- as.numeric(x)
  paste0(ifelse(v >= 0, "+", ""), formatC(v, format = "f", digits = d))
}

write_facts_tex <- function(path, facts_list) {
  bad_nm <- names(facts_list)[!grepl("^[A-Za-z]+$", names(facts_list))]
  if (length(bad_nm) > 0L) stop("Invalid macro names: ", paste(bad_nm, collapse = ", "))
  lines <- vapply(names(facts_list), function(nm) {
    sprintf("\\newcommand{\\%s}{%s}", nm, as.character(facts_list[[nm]]))
  }, character(1), USE.NAMES = FALSE)
  writeLines(lines, path)
  message("Wrote ", length(lines), " macros -> ", path)
}

t0 <- Sys.time()
log_msg <- function(...) {
  el <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  message(sprintf("[%5.1fs] %s", el, paste0(...)))
}

# ------------------------------------------------------------------------------
# 1. Load 20-country monthly flood + local rainfall + upstream routed inflow
# ------------------------------------------------------------------------------
log_msg("Loading 20-country monthly panel & unit traits...")
units <- as.data.table(read_parquet(file.path(DIR_DATA, "unit_crosswalk_and_traits.parquet")))

mon_fl <- open_dataset(file.path(PROC_DIR, "monthly_by_country")) |>
  select(
    climate_country, region_id, year, month,
    episodes_local, episodes_main, episodes_broad,
    any_episode_local, any_episode_main, any_episode_broad,
    prcp_total_mm, upstream_pop_p1, tmean_c
  ) |>
  filter(!is.na(prcp_total_mm) & !is.na(upstream_pop_p1) & !is.na(tmean_c)) |>
  collect() |>
  as.data.table()

u_cols <- intersect(
  c("climate_country", "region_id", "cluster_int",
    "rk_urban_share", "rk_hand_pop_lt_5m", "rk_wettest_day_mm", "rk_log_gdppc",
    "urban_share", "hand_pop_lt_5m"),
  names(units)
)
mon_fl <- merge(mon_fl, units[, ..u_cols], by = c("climate_country", "region_id"), all.x = TRUE)

mon_fl[, `:=`(
  mean_rain = mean(prcp_total_mm, na.rm = TRUE),
  sd_rain   = sd(prcp_total_mm, na.rm = TRUE),
  mean_up   = mean(upstream_pop_p1, na.rm = TRUE),
  sd_up     = sd(upstream_pop_p1, na.rm = TRUE)
), by = .(climate_country, region_id)]

mon_fl <- mon_fl[!is.na(sd_rain) & sd_rain > 0 & !is.na(sd_up) & sd_up > 0]
mon_fl[, `:=`(
  z_local_rain   = (prcp_total_mm - mean_rain) / sd_rain,
  z_upstream     = (upstream_pop_p1 - mean_up) / sd_up,
  episodes_large = pmax(0L, as.integer(episodes_broad) - as.integer(episodes_local)),
  any_main_pp    = 100.0 * as.numeric(any_episode_main)
)]

mon_fl[, unit_moy := .GRP, by = .(climate_country, region_id, month)]
mon_fl[, ctry_ym  := .GRP, by = .(climate_country, year, month)]
mon_fl[, adm1_ym  := .GRP, by = .(cluster_int, year, month)]

n_countries  <- uniqueN(mon_fl$climate_country)
n_units_all  <- uniqueN(mon_fl[, .(climate_country, region_id)])
n_obs_full   <- nrow(mon_fl)
n_clusters   <- uniqueN(mon_fl$cluster_int)
tot_ep_local <- sum(mon_fl$episodes_local, na.rm = TRUE)
tot_ep_main  <- sum(mon_fl$episodes_main, na.rm = TRUE)
tot_ep_large <- sum(mon_fl$episodes_large, na.rm = TRUE)
tot_ep_broad <- sum(mon_fl$episodes_broad, na.rm = TRUE)

# Within-unit correlations between z_local_rain and z_upstream
corr_all <- cor(mon_fl$z_local_rain, mon_fl$z_upstream, use = "complete.obs")
corr_low_hand  <- mon_fl[!is.na(rk_hand_pop_lt_5m) & rk_hand_pop_lt_5m < 0.5,
                         cor(z_local_rain, z_upstream, use = "complete.obs")]
corr_high_hand <- mon_fl[!is.na(rk_hand_pop_lt_5m) & rk_hand_pop_lt_5m >= 0.5,
                         cor(z_local_rain, z_upstream, use = "complete.obs")]

# Unit-level upstream-to-local mean ratio (connecting to rain_vs_flow_report.Rmd)
u_rat <- unique(mon_fl[, .(climate_country, region_id, mean_rain, mean_up, rk_hand_pop_lt_5m)])
u_rat <- u_rat[mean_rain > 0]
u_rat[, up_to_rain_mean := mean_up / mean_rain]
med_up_ratio_all  <- median(u_rat$up_to_rain_mean, na.rm = TRUE)
p90_up_ratio_all  <- quantile(u_rat$up_to_rain_mean, 0.90, na.rm = TRUE)

log_msg(sprintf(
  "Balanced panel: %s unit-months across %d countries, %s units, %d ADM1 clusters | Corr(z_rain, z_up) = %.3f",
  fmt_int(n_obs_full), n_countries, fmt_int(n_units_all), n_clusters, corr_all
))

# ------------------------------------------------------------------------------
# 2. Robustness checks: ADM1 x year-month FE (fepois) & Full-panel LPM (feols)
# ------------------------------------------------------------------------------
log_msg("Fitting ADM1 x year-month FE Poisson and full-panel balanced LPM checks...")

m_adm1_fe <- fepois(
  episodes_main ~ z_local_rain + z_upstream + tmean_c + I(tmean_c^2) | unit_moy + adm1_ym,
  data = mon_fl, cluster = ~cluster_int, notes = FALSE, lean = TRUE
)
ct_adm1 <- coeftable(m_adm1_fe)
n_adm1_act <- nobs(m_adm1_fe)
rm(m_adm1_fe); invisible(gc())

m_lpm_all <- feols(
  any_main_pp ~ z_local_rain + z_upstream + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
  data = mon_fl, cluster = ~cluster_int, notes = FALSE, lean = TRUE
)
ct_lpm_all <- coeftable(m_lpm_all)
rm(m_lpm_all); invisible(gc())

m_lpm_ufp <- feols(
  any_main_pp ~ z_local_rain + z_upstream + tmean_c + I(tmean_c^2) | unit_moy + ctry_ym,
  data = mon_fl[!is.na(rk_urban_share) & !is.na(rk_hand_pop_lt_5m) &
                  rk_urban_share >= 0.5 & rk_hand_pop_lt_5m >= 0.5],
  cluster = ~cluster_int, notes = FALSE, lean = TRUE
)
ct_lpm_ufp <- coeftable(m_lpm_ufp)
n_lpm_ufp  <- nobs(m_lpm_ufp)
rm(m_lpm_ufp, mon_fl); invisible(gc())

rob_dt <- data.table(
  spec = c(
    "FE Poisson: ADM1 x year-month + unit x month FE (Main <=1,000 km2)",
    sprintf("Full-panel LPM (pp): All 20 countries (%.2fM unit-months)", n_obs_full / 1e6),
    "Full-panel LPM (pp): Urban floodplains (high Urban, high HAND<5m)"
  ),
  n_obs = c(n_adm1_act, n_obs_full, n_lpm_ufp),
  beta_local = c(ct_adm1["z_local_rain", 1], ct_lpm_all["z_local_rain", 1], ct_lpm_ufp["z_local_rain", 1]),
  se_local   = c(ct_adm1["z_local_rain", 2], ct_lpm_all["z_local_rain", 2], ct_lpm_ufp["z_local_rain", 2]),
  beta_up    = c(ct_adm1["z_upstream", 1],   ct_lpm_all["z_upstream", 1],   ct_lpm_ufp["z_upstream", 1]),
  se_up      = c(ct_adm1["z_upstream", 2],   ct_lpm_all["z_upstream", 2],   ct_lpm_ufp["z_upstream", 2])
)
rob_dt[, up_share_pct := 100 * beta_up / (beta_local + beta_up)]
rob_dt[, up_to_local  := beta_up / beta_local]
fwrite(rob_dt, file.path(DIR_TAB, "tab14_pluvial_fluvial_robustness.csv"))

# ------------------------------------------------------------------------------
# 3. Load existing Extra Test 1 tables (tab06b, tab07a, tab07b, tab07c) & draw
#    dedicated 3-panel Slide-3 vector figure `fig_coauthor_pluvial_fluvial.pdf`
# ------------------------------------------------------------------------------
tab06b <- fread(file.path(DIR_TAB, "tab06b_local_rain_vs_upstream_flow.csv"))
tab07a <- fread(file.path(DIR_TAB, "tab07a_flow_by_footprint.csv"))
tab07b <- fread(file.path(DIR_TAB, "tab07b_flow_urban_hand_interactions.csv"))
tab07c <- fread(file.path(DIR_TAB, "tab07c_flow_archetypes.csv"))

theme_brief <- function(base_size = 9.4) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(face = "bold", colour = INK, size = base_size + 0.6),
      plot.subtitle = element_text(colour = GREY, size = base_size - 1.0),
      axis.title = element_text(colour = INK, size = base_size - 0.4),
      axis.text = element_text(colour = "#374151", size = base_size - 0.6),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E5E7EB", linewidth = 0.28),
      legend.position = "top",
      legend.text = element_text(size = base_size - 0.6),
      legend.margin = margin(0, 0, -2, 0),
      plot.margin = margin(3, 8, 3, 4)
    )
}

# --- Panel A: Single vs. Joint & Footprint Tiers ---
pa_single <- data.table(
  row_lab = "Single model\n(Main <=1,000 km2)",
  driver  = c("Local rain (+1 SD)", "Upstream inflow (+1 SD)"),
  est     = c(tab06b[1, est], tab06b[2, est]),
  se      = c(tab06b[1, se],  tab06b[2, se]),
  share_txt = c("", "")
)
fp_short <- c(
  "Hyper-local (<= 50 km2, rep-pt)"    = "Joint: Hyper-local\n(<=50 km2 rep-pt)",
  "Main (<= 1,000 km2)"                = "Joint: Main tier\n(<=1,000 km2)",
  "Regional/non-local (50-5,000 km2)"  = "Joint: Non-local\n(50-5,000 km2)",
  "All footprints (<= 5,000 km2)"      = "Joint: All polygons\n(<=5,000 km2)"
)
pa_joint <- rbindlist(lapply(seq_len(nrow(tab07a)), function(i) {
  r <- tab07a[i]
  data.table(
    row_lab   = fp_short[[r$footprint]],
    driver    = c("Local rain (+1 SD)", "Upstream inflow (+1 SD)"),
    est       = c(r$beta_local_rain, r$beta_upstream),
    se        = c(r$se_local_rain,   r$se_upstream),
    share_txt = c("", sprintf("%.0f%% up.", r$upstream_share_pct))
  )
}))
pa_dt <- rbind(pa_single, pa_joint)
pa_levels <- c(
  "Single model\n(Main <=1,000 km2)",
  "Joint: Hyper-local\n(<=50 km2 rep-pt)",
  "Joint: Main tier\n(<=1,000 km2)",
  "Joint: Non-local\n(50-5,000 km2)",
  "Joint: All polygons\n(<=5,000 km2)"
)
pa_dt[, row_fac := factor(row_lab, levels = rev(pa_levels))]

p_a <- ggplot(pa_dt, aes(est, row_fac, colour = driver)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_hline(yintercept = 4.5, linetype = "dotted", colour = "#CBD5E1", linewidth = 0.45) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                  position = position_dodge(width = 0.50), size = 0.42, linewidth = 0.8) +
  geom_text(
    data = pa_dt[nzchar(share_txt)],
    aes(x = est + 1.96 * se + 0.018, label = share_txt),
    hjust = 0, vjust = 0.35, size = 2.45, fontface = "bold", colour = CORAL, show.legend = FALSE
  ) +
  scale_colour_manual(values = c("Local rain (+1 SD)" = BLUE, "Upstream inflow (+1 SD)" = CORAL), name = NULL) +
  scale_x_continuous(limits = c(0, 0.72), breaks = seq(0, 0.6, 0.2)) +
  labs(
    title = "A. Footprint horse-races",
    subtitle = "Single vs. joint models (20 countries)",
    x = "Poisson log RR per +1 SD", y = NULL
  ) +
  theme_brief()

# --- Panel B: 2 x 2 Urban x Riverine (HAND < 5m) Terrain Archetypes ---
arch_short <- c(
  "1. Rural, upland (low HAND)"          = "Rural upland\n(low HAND, 4,506 u.)",
  "3. Urban, upland (low HAND)"          = "Urban upland\n(low HAND, 3,130 u.)",
  "2. Rural, floodplain (high HAND<5m)"  = "Rural floodplain\n(high HAND<5m, 3,447 u.)",
  "4. Urban, floodplain (high HAND<5m)"  = "Urban floodplain\n(high HAND<5m, 4,540 u.)"
)
pb_dt <- rbindlist(lapply(seq_len(nrow(tab07c)), function(i) {
  r <- tab07c[i]
  data.table(
    arch_lab = arch_short[[r$archetype]],
    driver   = c("Local rain (+1 SD)", "Upstream inflow (+1 SD)"),
    est      = c(r$beta_local_rain, r$beta_upstream),
    se       = c(r$se_local_rain,   r$se_upstream),
    rat_txt  = c("", sprintf("%.2fx", r$upstream_to_local_ratio))
  )
}))
pb_levels <- unname(arch_short)
pb_dt[, arch_fac := factor(arch_lab, levels = rev(pb_levels))]

p_b <- ggplot(pb_dt, aes(est, arch_fac, colour = driver)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_hline(yintercept = 2.5, linetype = "dotted", colour = "#CBD5E1", linewidth = 0.45) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                  position = position_dodge(width = 0.50), size = 0.45, linewidth = 0.85) +
  geom_text(
    data = pb_dt[nzchar(rat_txt)],
    aes(x = est + 1.96 * se + 0.015, label = rat_txt),
    hjust = 0, vjust = 0.35, size = 2.55, fontface = "bold", colour = CORAL, show.legend = FALSE
  ) +
  scale_colour_manual(values = c("Local rain (+1 SD)" = BLUE, "Upstream inflow (+1 SD)" = CORAL), guide = "none") +
  scale_x_continuous(limits = c(0, 0.56), breaks = seq(0, 0.5, 0.2)) +
  labs(
    title = "B. Terrain archetypes (2x2)",
    subtitle = "Upstream / local slope ratio annotated",
    x = "Poisson log RR per +1 SD", y = NULL
  ) +
  theme_brief()

# --- Panel C: Simultaneous 4-Trait Interactions (p100 - p0) ---
b_full <- tab07b[grepl("^Full 4-trait", model) & grepl(":", term)]
b_full[, `:=`(
  driver = fifelse(grepl("^z_local_rain:", term), "Local rain (+1 SD)", "Upstream inflow (+1 SD)"),
  trait_raw = sub("^z_(local_rain|upstream):", "", term)
)]
tr_map <- c(
  "c_hand" = "Riverine floodplain\n(HAND < 5m rank)",
  "c_urb"  = "Urban share\n(GHSL 2000 rank)",
  "c_wet"  = "Typical wettest day\n(1981-2010 rank)",
  "c_gdp"  = "Log GDP per capita\n(PPP rank)"
)
b_full[, trait_fac := factor(tr_map[trait_raw], levels = rev(unname(tr_map)))]

p_c <- ggplot(b_full, aes(est, trait_fac, colour = driver)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                  position = position_dodge(width = 0.50), size = 0.45, linewidth = 0.85) +
  scale_colour_manual(values = c("Local rain (+1 SD)" = BLUE, "Upstream inflow (+1 SD)" = CORAL), guide = "none") +
  scale_x_continuous(limits = c(-0.30, 0.26), breaks = c(-0.2, 0, 0.2)) +
  labs(
    title = "C. Joint 4-trait interactions",
    subtitle = "Slope shift (p100 minus p0 within ISO)",
    x = "Interaction log RR (p100 - p0)", y = NULL
  ) +
  theme_brief()

fig_brief <- (p_a | p_b | p_c) +
  plot_layout(widths = c(1.05, 1.05, 0.98), guides = "collect") &
  theme(legend.position = "top")

ggsave(
  file.path(DIR_FIG, "fig_coauthor_pluvial_fluvial.pdf"),
  plot = fig_brief, width = 10.6, height = 4.35, device = "pdf"
)
log_msg("Saved fig_coauthor_pluvial_fluvial.pdf")

# ------------------------------------------------------------------------------
# 4. Write LaTeX macros for the 4-slide coauthor deck
# ------------------------------------------------------------------------------
b_full_all <- tab07b[grepl("^Full 4-trait", model)]
get_b7 <- function(tm, col = "est", d = 3, sgn = TRUE) {
  v <- b_full_all[term == tm][[col]][1]
  if (sgn) fmt_sgn(v, d) else fmt_dec(v, d)
}

pf_facts <- list(
  PFNCountries       = as.character(n_countries),
  PFNUnits           = fmt_int(n_units_all),
  PFNBalancedM       = fmt_dec(n_obs_full / 1e6, 2),
  PFNActiveObs       = fmt_int(tab06b[3, n_obs]),
  PFNClusters        = fmt_int(n_clusters),
  PFNTraitObs        = fmt_int(b_full_all$n_obs[1]),
  PFNTraitUnits      = fmt_int(sum(tab07c$n_units)),
  PFEpLocal          = fmt_int(tot_ep_local),
  PFEpMain           = fmt_int(tot_ep_main),
  PFEpLarge          = fmt_int(tot_ep_large),
  PFEpBroad          = fmt_int(tot_ep_broad),
  PFCorrAll          = fmt_dec(corr_all, 2),
  PFCorrLowHand      = fmt_dec(corr_low_hand, 2),
  PFCorrHighHand     = fmt_dec(corr_high_hand, 2),
  PFMedUpRatio       = fmt_dec(med_up_ratio_all, 2),
  PFPNinetyUpRatio   = fmt_dec(p90_up_ratio_all, 1),
  PFSingleRain       = fmt_sgn(tab06b[1, est], 3),
  PFSingleUp         = fmt_sgn(tab06b[2, est], 3),
  PFJointRain        = fmt_sgn(tab06b[3, est], 3),
  PFJointRainSE      = fmt_dec(tab06b[3, se], 3),
  PFJointRainZ       = fmt_dec(tab06b[3, est] / tab06b[3, se], 1),
  PFJointUp          = fmt_sgn(tab06b[4, est], 3),
  PFJointUpSE        = fmt_dec(tab06b[4, se], 3),
  PFJointUpZ         = fmt_dec(tab06b[4, est] / tab06b[4, se], 1),
  PFJointUpRR        = fmt_dec(exp(tab06b[4, est]), 2),
  PFJointRainRR      = fmt_dec(exp(tab06b[3, est]), 2),
  PFUpShareLocal     = fmt_dec(tab07a[lhs == "episodes_local", upstream_share_pct], 1),
  PFUpShareMain      = fmt_dec(tab07a[lhs == "episodes_main",  upstream_share_pct], 1),
  PFUpShareLarge     = fmt_dec(tab07a[lhs == "episodes_large", upstream_share_pct], 1),
  PFUpShareBroad     = fmt_dec(tab07a[lhs == "episodes_broad", upstream_share_pct], 1),
  PFRatioRurUp       = fmt_dec(tab07c[1, upstream_to_local_ratio], 2),
  PFRatioRurFl       = fmt_dec(tab07c[2, upstream_to_local_ratio], 2),
  PFRatioUrbUp       = fmt_dec(tab07c[3, upstream_to_local_ratio], 2),
  PFRatioUrbFl       = fmt_dec(tab07c[4, upstream_to_local_ratio], 2),
  PFUrbFlRain        = fmt_sgn(tab07c[4, beta_local_rain], 3),
  PFUrbFlUp          = fmt_sgn(tab07c[4, beta_upstream], 3),
  PFAdmOneRain       = fmt_sgn(ct_adm1["z_local_rain", 1], 3),
  PFAdmOneUp         = fmt_sgn(ct_adm1["z_upstream", 1], 3),
  PFAdmOneUpZ        = fmt_dec(ct_adm1["z_upstream", 1] / ct_adm1["z_upstream", 2], 1),
  PFLpmRainPP        = fmt_sgn(ct_lpm_all["z_local_rain", 1], 2),
  PFLpmUpPP          = fmt_sgn(ct_lpm_all["z_upstream", 1], 2),
  PFLpmUfpRainPP     = fmt_sgn(ct_lpm_ufp["z_local_rain", 1], 2),
  PFLpmUfpUpPP       = fmt_sgn(ct_lpm_ufp["z_upstream", 1], 2),
  PFIntRainHand      = get_b7("z_local_rain:c_hand"),
  PFIntUpHand        = get_b7("z_upstream:c_hand"),
  PFIntRainWet       = get_b7("z_local_rain:c_wet"),
  PFIntUpWet         = get_b7("z_upstream:c_wet"),
  PFIntRainGDP       = get_b7("z_local_rain:c_gdp"),
  PFIntUpGDP         = get_b7("z_upstream:c_gdp")
)

write_facts_tex(file.path(DIR_TEX, "facts_pluvial_fluvial.tex"), pf_facts)
log_msg("08a_pluvial_fluvial_brief_assets.R complete!")
