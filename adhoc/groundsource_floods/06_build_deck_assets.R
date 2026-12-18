#!/usr/bin/env Rscript
# ==============================================================================
# 06_build_deck_assets.R
#
# Build all vector PDF figures (16:9 Bearpark Beamer aspect ratio & palette),
# booktabs LaTeX tables, and `facts_groundsource.tex` macros for:
#   output/slides/groundsource_flood_validation.tex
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
})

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

# Bearpark Beamer palette (matching 0_utils/BeamerTheme.sty & _eda_common.R)
INK    <- "#2B2D42"
CORAL  <- "#DE3E56"
BLUE   <- "#3B82F6"
TEAL   <- "#0D9488"
AMBER  <- "#D97706"
GREY   <- "#6B7280"

theme_deck <- function(base_size = 10.2) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(face = "bold", colour = INK, size = base_size + 0.7),
      plot.subtitle = element_text(colour = GREY, size = base_size - 1.0),
      strip.text = element_text(face = "bold", colour = INK, size = base_size - 0.2),
      axis.title = element_text(colour = INK, size = base_size - 0.5),
      axis.text = element_text(colour = "#374151", size = base_size - 1.0),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E5E7EB", linewidth = 0.3),
      legend.position = "top",
      legend.text = element_text(size = base_size - 1.1),
      legend.title = element_text(face = "bold", colour = INK, size = base_size - 0.7),
      plot.margin = margin(4, 12, 4, 6)
    )
}

save_deck_pdf <- function(filename, plot, w = 10.4, h = 4.55) {
  out <- file.path(DIR_FIG, filename)
  ggsave(out, plot = plot, width = w, height = h, device = "pdf")
  message("  wrote vector PDF: ", filename)
}

fmt_int <- function(x) formatC(round(as.numeric(x)), format = "f", digits = 0, big.mark = ",")
fmt_dec <- function(x, d = 2) formatC(as.numeric(x), format = "f", digits = d, big.mark = ",")
fmt_sgn <- function(x, d = 2) {
  v <- as.numeric(x)
  paste0(ifelse(v >= 0, "+", ""), formatC(v, format = "f", digits = d, big.mark = ","))
}
stars_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", ""))))
}

write_deck_facts <- function(path, facts_list) {
  bad_nm <- names(facts_list)[!grepl("^[A-Za-z]+$", names(facts_list))]
  if (length(bad_nm) > 0L) {
    stop("LaTeX macro names must contain letters A-Z/a-z only: ", paste(bad_nm, collapse = ", "))
  }
  bad_val <- names(facts_list)[lengths(facts_list) != 1L | vapply(facts_list, is.na, logical(1))]
  if (length(bad_val) > 0L) {
    stop("Invalid (non-scalar or NA) macros: ", paste(bad_val, collapse = ", "))
  }
  lines <- vapply(names(facts_list), function(nm) {
    sprintf("\\newcommand{\\%s}{%s}", nm, as.character(facts_list[[nm]]))
  }, character(1), USE.NAMES = FALSE)
  writeLines(lines, path)
  message("  wrote ", length(lines), " LaTeX macros -> ", path)
}

# ------------------------------------------------------------------------------
# Load all CSV tables from Steps 03 & 05
# ------------------------------------------------------------------------------
tab01  <- fread(file.path(DIR_TAB, "tab01_country_summary.csv"))
tab01b <- fread(file.path(DIR_TAB, "tab01b_annual_flood_trends.csv"))
tab02a <- fread(file.path(DIR_TAB, "tab02a_daily_mm_bins.csv"))
tab02b <- fread(file.path(DIR_TAB, "tab02b_daily_relative_thresholds.csv"))
tab03a <- fread(file.path(DIR_TAB, "tab03a_distributed_lags.csv"))
tab05a <- fread(file.path(DIR_TAB, "tab05a_urban_unconditional_curves.csv"))
tab05b <- fread(file.path(DIR_TAB, "tab05b_heterogeneity_fepois_interactions.csv"))
tab06a <- fread(file.path(DIR_TAB, "tab06a_monthly_extreme_measures.csv"))
tab06b <- fread(file.path(DIR_TAB, "tab06b_local_rain_vs_upstream_flow.csv"))

tab07a <- fread(file.path(DIR_TAB, "tab07a_flow_by_footprint.csv"))
tab07b <- fread(file.path(DIR_TAB, "tab07b_flow_urban_hand_interactions.csv"))
tab07c <- fread(file.path(DIR_TAB, "tab07c_flow_archetypes.csv"))

tab10a <- fread(file.path(DIR_TAB, "tab10a_daily_confirm_buckets.csv"))
tab10b <- fread(file.path(DIR_TAB, "tab10b_country_confirm_rates.csv"))
tab10c <- fread(file.path(DIR_TAB, "tab10c_daily_confirm_fepois.csv"))
tab11a <- fread(file.path(DIR_TAB, "tab11a_monthly_rain_horserace.csv"))
tab11b <- fread(file.path(DIR_TAB, "tab11b_monthly_confirm_joint.csv"))
tab12a <- fread(file.path(DIR_TAB, "tab12a_index_concepts_stage1.csv"))
tab12b <- fread(file.path(DIR_TAB, "tab12b_index_profiles_stage1.csv"))

tab15a <- fread(file.path(DIR_TAB, "tab15a_monthly_collapse_join_summary.csv"))
tab15b <- fread(file.path(DIR_TAB, "tab15b_poly_to_flood_curves.csv"))
tab15c <- fread(file.path(DIR_TAB, "tab15c_poly_to_flood_summary.csv"))
tab15d <- fread(file.path(DIR_TAB, "tab15d_daily_precip_support_12iso.csv"))

tab17a <- fread(file.path(DIR_TAB, "tab17a_joint_mm_bin_matrix.csv"))
tab17b <- fread(file.path(DIR_TAB, "tab17b_unit_threshold_comparison.csv"))
tab17c <- fread(file.path(DIR_TAB, "tab17c_daily_extreme_horserace.csv"))
tab17d <- fread(file.path(DIR_TAB, "tab17d_daily_joint_mm_bins.csv"))
tab17e <- fread(file.path(DIR_TAB, "tab17e_country_daily_horserace.csv"))
tab17f <- fread(file.path(DIR_TAB, "tab17f_tail_correlation_ladder.csv"))
tab17g <- fread(file.path(DIR_TAB, "tab17g_monthly_20ctry_horserace.csv"))
tab17h <- fread(file.path(DIR_TAB, "tab17h_temp_panel_joint_poly_curves.csv"))
tab17i <- fread(file.path(DIR_TAB, "tab17i_temp_panel_joint_poly_summary.csv"))
tab17j <- fread(file.path(DIR_TAB, "tab17j_temp_panel_iso_poly_horserace.csv"))

tab18a <- fread(file.path(DIR_TAB, "tab18a_temp_panel_chirps_form_curves.csv"))
tab18b <- fread(file.path(DIR_TAB, "tab18b_temp_panel_chirps_form_horserace.csv"))
tab18c <- fread(file.path(DIR_TAB, "tab18c_temp_panel_chirps_nesting_tests.csv"))

mm_labels <- c("0-0.1\n(dry)", "0.1-5", "5-10", "10-25", "25-50", "50-75", "75-100", "100-150", "150+")
rel_labels <- c("<= p95\n(or <=10mm)", "p95-p99\n(>10mm)", "p99-p99.9\n(>20mm)", "p99.9-RL10\n(>20mm)", "> 1-in-10-yr\n(& >p99.9)")

# ==============================================================================
# Figure 1: Coverage & Temporal Media-Reporting Surge
# ==============================================================================
yr_long <- melt(tab01b, id.vars = "year", variable.name = "tier", value.name = "episodes")
yr_long[, tier_lab := factor(
  tier,
  levels = c("Broad_5000km2", "Main_1000km2", "Local_50km2"),
  labels = c("All footprints (<= 5,000 km2)", "Main (<= 1,000 km2)", "Hyper-local (<= 50 km2, rep-pt)")
)]

p1a <- ggplot(yr_long, aes(year, episodes / 1e3, colour = tier_lab)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = c(GREY, BLUE, CORAL), name = NULL) +
  labs(
    title = "A. Matched admin flood episodes by year (21 countries)",
    subtitle = "Digital news expansion drives post-2019 surge -> unit x year x month FE",
    x = NULL, y = "Admin flood episodes (thousands)"
  ) +
  theme_deck()

ctry_ord <- copy(tab01)[order(episodes_per_unit_yr)]
ctry_ord[, climate_country := factor(climate_country, levels = climate_country)]
p1b <- ggplot(ctry_ord, aes(episodes_per_unit_yr, climate_country)) +
  geom_col(fill = BLUE, width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", episodes_per_unit_yr)),
            hjust = -0.12, size = 2.6, colour = INK) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    title = "B. Episodes per admin unit-year (2000-2025)",
    subtitle = "Main tier (<= 1,000 km2, 3-day cooldown) across all 21 countries",
    x = "Mean reported flood episodes per admin unit-year", y = NULL
  ) +
  theme_deck()

save_deck_pdf("fig_deck_01_coverage_trends.pdf", p1a + p1b + plot_layout(widths = c(1.12, 1)))

# ==============================================================================
# Figure 1B (End of Section 1): Four Named Analysis Samples
# ==============================================================================
ov_dt <- merge(
  copy(tab01)[, .(iso = climate_country, n_gs_units = n_admins, n_ann_panel = matched_panel_units)],
  copy(tab15a)[iso != "ALL_12", .(iso, n_mon_units = n_units, min_year, max_year, n_unit_months)],
  by = "iso", all.x = TRUE
)
ov_dt[, `:=`(
  is_monthly = !is.na(n_mon_units),
  has_chirps = !iso %in% c("CAN", "FRA"),
  disp_units = fifelse(!is.na(n_mon_units), n_mon_units, n_gs_units)
)]
ov_dt[, panel_grp := factor(
  fifelse(is_monthly,
          "Monthly Deaths Sample\n(12 ISOs, 03_panel)",
          "9 Additional Full-Sample\nCountries (Secs. 1-5)"),
  levels = c("Monthly Deaths Sample\n(12 ISOs, 03_panel)",
             "9 Additional Full-Sample\nCountries (Secs. 1-5)")
)]
setorder(ov_dt, panel_grp, disp_units)
ov_dt[, y_lab := sprintf("%s (%s)%s", iso, fmt_int(disp_units),
                         fifelse(!has_chirps, "*", fifelse(!is_monthly & n_ann_panel == 0L, "+", "")))]
ov_dt[, y_fac := factor(y_lab, levels = y_lab)]

seg_list <- list(
  ov_dt[, .(panel_grp, y_fac, x0 = 1985, x1 = 2025, lw = 1.3,
            layer = "Monthly rain (1985-25; *ERA5 only)")],
  ov_dt[, .(panel_grp, y_fac, x0 = 2000, x1 = 2025, lw = 2.5,
            layer = "Groundsource floods (2000-25)")],
  ov_dt[is_monthly & min_year < 2000L, .(panel_grp, y_fac, x0 = min_year, x1 = 2000, lw = 3.6,
            layer = "Pre-2000 monthly panel (1985-99)")],
  ov_dt[is_monthly & !has_chirps, .(panel_grp, y_fac, x0 = pmax(min_year, 2000L), x1 = max_year, lw = 4.0,
            layer = "Monthly Deaths Sample: FRA* (ERA5+GS)")],
  ov_dt[is_monthly & has_chirps, .(panel_grp, y_fac, x0 = pmax(min_year, 2000L), x1 = max_year, lw = 4.0,
            layer = "Monthly Deaths CHIRPS Sample (11 ISOs)")]
)
seg_dt <- rbindlist(seg_list)
lay_lvls <- c(
  "Monthly Deaths CHIRPS Sample (11 ISOs)",
  "Monthly Deaths Sample: FRA* (ERA5+GS)",
  "Pre-2000 monthly panel (1985-99)",
  "Groundsource floods (2000-25)",
  "Monthly rain (1985-25; *ERA5 only)"
)
seg_dt[, lay_fac := factor(layer, levels = lay_lvls)]

p1b_ov_l <- ggplot(seg_dt, aes(y = y_fac)) +
  geom_vline(xintercept = 2000, linetype = "dotted", colour = INK, linewidth = 0.55) +
  geom_segment(data = seg_dt[layer == lay_lvls[5]], aes(x = x0, xend = x1, yend = y_fac, colour = lay_fac), linewidth = 1.3) +
  geom_segment(data = seg_dt[layer == lay_lvls[4]], aes(x = x0, xend = x1, yend = y_fac, colour = lay_fac), linewidth = 2.4) +
  geom_segment(data = seg_dt[layer == lay_lvls[3]], aes(x = x0, xend = x1, yend = y_fac, colour = lay_fac), linewidth = 3.5) +
  geom_segment(data = seg_dt[layer == lay_lvls[2]], aes(x = x0, xend = x1, yend = y_fac, colour = lay_fac), linewidth = 3.9) +
  geom_segment(data = seg_dt[layer == lay_lvls[1]], aes(x = x0, xend = x1, yend = y_fac, colour = lay_fac), linewidth = 3.9) +
  facet_grid(panel_grp ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(breaks = seq(1985, 2025, by = 5), limits = c(1984.5, 2025.8)) +
  scale_colour_manual(
    values = c(
      "Monthly Deaths CHIRPS Sample (11 ISOs)" = CORAL,
      "Monthly Deaths Sample: FRA* (ERA5+GS)"  = TEAL,
      "Pre-2000 monthly panel (1985-99)"       = AMBER,
      "Groundsource floods (2000-25)"          = "#93C5FD",
      "Monthly rain (1985-25; *ERA5 only)"     = "#CBD5E1"
    ),
    breaks = lay_lvls[c(1, 3, 4, 5)],
    name = NULL
  ) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    title = "A. Country x year coverage across the 21 countries",
    subtitle = "*FRA & CAN lack CHIRPS (>50N); +IND & CPV are flood/climate-only countries",
    x = NULL, y = NULL
  ) +
  theme_deck(8.9) +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold", size = 7.6, hjust = 0),
    legend.text  = element_text(size = 7.5)
  )

n_u_11 <- ov_dt[is_monthly & has_chirps, sum(n_mon_units)]
n_m_12_post <- 3379400
n_m_11_post <- 3349700
fun_dt <- data.table(
  ord = 4:1,
  tier = c(
    "1. Full Sample\n(Secs. 1-3, 21 countries)",
    "2. CHIRPS Global Sample\n(Secs. 4-5, 20 countries)",
    "3. Monthly Deaths Sample\n(Sec. 6.1, 12 ISOs, 2000+)",
    "4. Monthly Deaths CHIRPS Sample\n(Secs. 6.1-6.2, 11 ISOs, 2000+)"
  ),
  um_m = c(6.21, 6.03, n_m_12_post / 1e6, n_m_11_post / 1e6),
  n_units = c(sum(tab01$n_admins), tab17b[climate_country == "ALL_20", n_units],
              tab15a[iso == "ALL_12", n_units], n_u_11),
  extra = c("188.3M days", "183.6M days", "100% GS match", "CHIRPS+ERA5+GS")
)
fun_dt[, tier_fac := factor(tier, levels = fun_dt[order(ord), tier])]

p1b_ov_r <- ggplot(fun_dt, aes(um_m, tier_fac, fill = tier_fac)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_text(
    aes(label = sprintf("%.2fM unit-mo\n(%s units | %s)", um_m, fmt_int(n_units), extra)),
    hjust = -0.04, size = 2.6, colour = INK, lineheight = 0.92
  ) +
  scale_fill_manual(values = c(CORAL, TEAL, BLUE, "#64748B")) +
  scale_x_continuous(limits = c(0, 13.0), breaks = c(0, 3, 6, 9), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "B. Four named post-2000 samples used in this deck",
    subtitle = "Explicit sample names referenced at the top of each section",
    x = "Post-2000 unit-months (millions)", y = NULL
  ) +
  theme_deck(9.0)

save_deck_pdf("fig_deck_01b_sample_overlap.pdf", (p1b_ov_l | p1b_ov_r) + plot_layout(widths = c(1.25, 0.95)), h = 4.62)

# ==============================================================================
# Figure 2A: Daily Rainfall -> Flood Response Across Absolute mm Bins
# ==============================================================================
tab02a[, bin_fac := factor(mm_labels[era5_mm_bin + 1L], levels = mm_labels)]

p2a_l <- ggplot(tab02a, aes(bin_fac, prob_ep_main_pct, group = 1)) +
  geom_col(fill = BLUE, alpha = 0.85, width = 0.66) +
  geom_line(aes(y = prob_ep_main_2020_pct, colour = "2020-2025 digital-news era"), linewidth = 0.9) +
  geom_point(aes(y = prob_ep_main_2020_pct, colour = "2020-2025 digital-news era"), size = 1.9) +
  scale_colour_manual(values = c("2020-2025 digital-news era" = CORAL), name = NULL) +
  labs(
    title = "A. Unconditional flood-onset probability (188.3M admin-days)",
    subtitle = "Bars: full 2000-2025 sample; coral line: 2020-2025 peak-coverage era",
    x = "Same-day admin ERA5-Land rainfall (mm)",
    y = "Flood onset probability (% per admin-day)"
  ) +
  theme_deck()

p2a_r <- ggplot(tab02a, aes(bin_fac, fepois_rr, group = 1)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = GREY) +
  geom_ribbon(aes(ymin = fepois_rr_lo, ymax = fepois_rr_hi), fill = CORAL, alpha = 0.16) +
  geom_line(colour = CORAL, linewidth = 0.95) +
  geom_point(colour = CORAL, size = 2.0) +
  geom_text(aes(label = sprintf("%.1fx", fepois_rr)), vjust = -0.8, size = 2.7, colour = INK) +
  scale_y_log10(breaks = c(1, 2, 5, 10, 20, 40), expand = expansion(mult = c(0.05, 0.18))) +
  labs(
    title = "B. Exact within-(unit x year x month) rate ratio",
    subtitle = "Conditional Poisson (312,416 active unit-months), ADM1-clustered 95% CI",
    x = "Same-day admin ERA5-Land rainfall (mm)",
    y = "Flood onset rate ratio vs. dry day (log scale)"
  ) +
  theme_deck()

save_deck_pdf("fig_deck_02a_mm_bins.pdf", p2a_l + p2a_r)

# ==============================================================================
# Figure 2B: Local Percentile & Return-Level Thresholds
# ==============================================================================
tab02b[, rel_fac := factor(rel_labels[era5_rel_bin + 1L], levels = rel_labels)]

p2b_l <- ggplot(tab02b, aes(rel_fac, prob_ep_main_pct, group = 1)) +
  geom_col(fill = TEAL, alpha = 0.85, width = 0.58) +
  geom_text(
    aes(label = sprintf("%.2f%%/d\n(mean %.0f mm)", prob_ep_main_pct, mean_prcp_mm)),
    vjust = -0.35, size = 2.75, colour = INK
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title = "A. Unconditional flood-onset rate by local rain tier",
    subtitle = "98.3% of p99-p99.9 days have no reported flood; risk doubles above p99.9 / RL10",
    x = "Unit-specific daily rainfall tier (1981-2010 baseline)",
    y = "Flood onset probability (% per admin-day)"
  ) +
  theme_deck()

p2b_r <- ggplot(tab02b, aes(rel_fac, fepois_rr, group = 1)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(ymin = fepois_rr_lo, ymax = fepois_rr_hi), colour = BLUE, size = 0.55, linewidth = 0.9) +
  geom_line(colour = BLUE, linewidth = 0.85) +
  geom_text(aes(label = sprintf("%.2fx", fepois_rr)), vjust = -0.9, size = 2.8, colour = INK) +
  scale_y_log10(breaks = c(1, 2, 4, 8, 12), expand = expansion(mult = c(0.05, 0.22))) +
  labs(
    title = "B. Within-(unit x year x month) conditional rate ratio",
    subtitle = "Exact full-panel fepois vs. <= p95 days, SEs clustered by ADM1",
    x = "Unit-specific daily rainfall tier (1981-2010 baseline)",
    y = "Flood onset rate ratio (log scale)"
  ) +
  theme_deck()

save_deck_pdf("fig_deck_02b_rel_thresholds.pdf", p2b_l + p2b_r)

# ==============================================================================
# Figure 3: Joint Distributed Lags (t-10 .. t+17)
# ==============================================================================
dl_brks <- c(-10, -7, -5, -3, -1, 0, 1, 3, 5, 7, 10, 14, 17)
dl_labs <- c("t-10", "t-7", "t-5", "t-3", "t-1", "t", "t+1", "t+3", "t+5", "t+7", "t+10", "t+14", "t+17")

p3_dl <- ggplot(tab03a, aes(horizon, est, colour = spec, fill = spec)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = GREY) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = INK) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.14, colour = NA) +
  geom_line(linewidth = 0.92) +
  geom_point(size = 1.75) +
  scale_x_continuous(breaks = dl_brks, labels = dl_labs) +
  scale_colour_manual(values = c(GREY, CORAL, BLUE), name = NULL) +
  scale_fill_manual(values = c(GREY, CORAL, BLUE), guide = "none") +
  labs(
    title = "Joint distributed-lag response (+50 mm shock, t-10 to t+17)",
    subtitle = "Conditional Poisson within unit x year x month FE (ADM1-clustered 95% CI); near-zero pre-storm leads (t-10..t-6)",
    x = "Day relative to +50 mm rainfall shock (t-10..t-1: pre-rain leads; t+1..t+17: post-rain lags)",
    y = "Log rate ratio per +50 mm daily rain"
  ) +
  theme_deck()

save_deck_pdf("fig_deck_03_distributed_lags.pdf", p3_dl)

# ==============================================================================
# Figure 4A (Section 4): ERA5-Land vs. CHIRPS Tail-Agreement Collapse &
#                        183.6M-Day 2D Flood-Onset Surface
# ==============================================================================
lad_keep <- c(
  "total_mm"  = "Total\n(P1)",
  "max3d_mm"  = "Max\n3-day",
  "max1d_mm"  = "Max\n1-day",
  "gt_p99"    = ">p99\ndays",
  "gt_50mm"   = ">50\nmm",
  "ge_80mm"   = ">=80\nmm",
  "gt_p999"   = ">p99.9\ndays",
  "ge_100mm"  = ">=100\nmm",
  "gt_rl10"   = ">RL10\ndays",
  "poly_p3"   = "Sum\nR^3",
  "ge_150mm"  = ">=150\nmm"
)
c_lad <- copy(tab17f)[sample == "All 20 CHIRPS countries" & metric_id %in% names(lad_keep)]
c_lad[, m_fac := factor(lad_keep[metric_id], levels = unname(lad_keep))]

lad_long <- rbindlist(list(
  c_lad[, .(m_fac, series = "Raw monthly correlation (r)", val = cor_raw_monthly)],
  c_lad[, .(m_fac, series = "Within-(unit x mo + ADM1 x ym) r", val = cor_within_fe_monthly)],
  c_lad[!is.na(jaccard_pm1d_pct), .(m_fac, series = "Daily +-1d event Jaccard overlap", val = jaccard_pm1d_pct / 100)]
))
lad_lvls <- c(
  "Raw monthly correlation (r)",
  "Within-(unit x mo + ADM1 x ym) r",
  "Daily +-1d event Jaccard overlap"
)
lad_long[, s_fac := factor(series, levels = lad_lvls)]

p4a_l <- ggplot(lad_long, aes(m_fac, val, colour = s_fac, linetype = s_fac, group = s_fac)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = GREY) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.0) +
  scale_colour_manual(
    values = c(
      "Raw monthly correlation (r)"       = BLUE,
      "Within-(unit x mo + ADM1 x ym) r"  = CORAL,
      "Daily +-1d event Jaccard overlap"  = TEAL
    ),
    breaks = lad_lvls, name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Raw monthly correlation (r)"       = "dashed",
      "Within-(unit x mo + ADM1 x ym) r"  = "solid",
      "Daily +-1d event Jaccard overlap"  = "solid"
    ),
    breaks = lad_lvls, name = NULL
  ) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  scale_y_continuous(limits = c(0, 0.80), breaks = seq(0, 0.8, 0.2)) +
  labs(
    title = "A. ERA5-Land vs. CHIRPS agreement collapses in the tail",
    subtitle = "CHIRPS Global Sample (6.03M unit-mo): within-FE r drops 0.45 -> 0.023; Jaccard -> 2.4%",
    x = "Precipitation measure (ordered from monthly mean to extreme tail)",
    y = "Correlation (r) or +-1d Jaccard share"
  ) +
  theme_deck(9.0) +
  theme(axis.text.x = element_text(size = 7.4))

j2d <- copy(tab17a)[sample == "All 20 CHIRPS countries" & period == "2000-2025"]
j_phan <- j2d[chirps_mm_bin %in% c(0L, 1L) & era5_mm_bin >= 1L, .(
  onset_main_pct = 100 * sum(n_ep_main) / sum(n_days)
), by = .(bin = era5_mm_bin)][, slice := "Vary ERA5 | CHIRPS < 5 mm (phantoms)"]
j_e_c10 <- j2d[chirps_mm_bin == 3L & era5_mm_bin >= 1L, .(
  bin = era5_mm_bin, onset_main_pct, slice = "Vary ERA5 | CHIRPS 10-25 mm"
)]
j_c_e10 <- j2d[era5_mm_bin == 3L & chirps_mm_bin >= 1L, .(
  bin = chirps_mm_bin, onset_main_pct, slice = "Vary CHIRPS | ERA5 10-25 mm"
)]
j_c_e25 <- j2d[era5_mm_bin == 4L & chirps_mm_bin >= 1L, .(
  bin = chirps_mm_bin, onset_main_pct, slice = "Vary CHIRPS | ERA5 25-50 mm"
)]

sl_lvls <- c(
  "Vary CHIRPS | ERA5 25-50 mm",
  "Vary CHIRPS | ERA5 10-25 mm",
  "Vary ERA5 | CHIRPS 10-25 mm",
  "Vary ERA5 | CHIRPS < 5 mm (phantoms)"
)
sl_dt <- rbindlist(list(j_c_e25, j_c_e10, j_e_c10, j_phan), use.names = TRUE)
bin_short <- c("0.1-5", "5-10", "10-25", "25-50", "50-75", "75-100", "100-150", "150+")
sl_dt[, `:=`(
  bin_fac = factor(bin_short[bin], levels = bin_short),
  sl_fac  = factor(slice, levels = sl_lvls)
)]

p4a_r <- ggplot(sl_dt, aes(bin_fac, onset_main_pct, colour = sl_fac, linetype = sl_fac, group = sl_fac)) +
  geom_line(linewidth = 0.92) +
  geom_point(size = 1.95) +
  scale_colour_manual(
    values = c(
      "Vary CHIRPS | ERA5 25-50 mm"          = CORAL,
      "Vary CHIRPS | ERA5 10-25 mm"          = TEAL,
      "Vary ERA5 | CHIRPS 10-25 mm"          = BLUE,
      "Vary ERA5 | CHIRPS < 5 mm (phantoms)" = AMBER
    ),
    breaks = sl_lvls, name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Vary CHIRPS | ERA5 25-50 mm"          = "solid",
      "Vary CHIRPS | ERA5 10-25 mm"          = "dashed",
      "Vary ERA5 | CHIRPS 10-25 mm"          = "solid",
      "Vary ERA5 | CHIRPS < 5 mm (phantoms)" = "dotted"
    ),
    breaks = sl_lvls, name = NULL
  ) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(
    title = "B. 2D flood onset across 183.6M days: holding other product fixed",
    subtitle = "69% of CHIRPS 150+ mm days have ERA5 <50 mm yet flood; ERA5 blow-ups are flat",
    x = "Varied product's same-day rainfall bin (mm)",
    y = "Same-day flood onset (% per admin-day)"
  ) +
  theme_deck(9.0) +
  theme(axis.text.x = element_text(size = 8.0))

save_deck_pdf("fig_deck_04a_era5_chirps_tail_collapse.pdf", p4a_l + p4a_r + plot_layout(widths = c(1.08, 1.08)))

# ==============================================================================
# Figure 4B (Section 4): Monthly 20-Country Joint Flood Horse-Race (`ERA5 + CHIRPS`)
# ==============================================================================
hr20_keep <- c(
  "total_100mm" = "Monthly total (/100 mm)",
  "max3d_50mm"  = "Max 3-day rain (/50 mm)",
  "max1d_50mm"  = "Max 1-day rain (/50 mm)",
  "gt_p99"      = "Days > local p99",
  "ge_80mm"     = "Days >= 80 mm",
  "gt_p999"     = "Days > local p99.9",
  "gt_rl10"     = "Days > 1-in-10-yr (RL10)",
  "ge_100mm"    = "Days >= 100 mm",
  "ge_150mm"    = "Days >= 150 mm",
  "cubic_150mm" = "Daily cubic (150-mm day)"
)
g20 <- copy(tab17g)[spec_id %in% names(hr20_keep)]
g20[, sp_fac := factor(hr20_keep[spec_id], levels = rev(unname(hr20_keep)))]

g20_lpm <- rbind(
  g20[, .(sp_fac, product = "CHIRPS | ERA5-Land", est = lpm_chirps_joint, se = lpm_chirps_joint_se,
          f_c = wald_F_chirps_given_era5_lpm, f_e = wald_F_era5_given_chirps_lpm)],
  g20[, .(sp_fac, product = "ERA5-Land | CHIRPS", est = lpm_era5_joint,   se = lpm_era5_joint_se,
          f_c = wald_F_chirps_given_era5_lpm, f_e = wald_F_era5_given_chirps_lpm)]
)
g20_lpm[, prod_fac := factor(product, levels = c("CHIRPS | ERA5-Land", "ERA5-Land | CHIRPS"))]

p4b_l <- ggplot(g20_lpm, aes(est, sp_fac, colour = prod_fac)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(
    aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
    position = position_dodge(width = 0.50), size = 0.48, linewidth = 0.85
  ) +
  geom_text(
    data = g20_lpm[product == "CHIRPS | ERA5-Land"],
    aes(x = pmax(est + 1.96 * se, 0) + 0.15, label = sprintf("F: %.0f vs %.0f", f_c, f_e)),
    hjust = 0, size = 2.45, colour = INK, show.legend = FALSE
  ) +
  scale_colour_manual(values = c("CHIRPS | ERA5-Land" = CORAL, "ERA5-Land | CHIRPS" = BLUE), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.30))) +
  labs(
    title = "A. Joint LPM horse-race: Flood ~ ERA5 + CHIRPS",
    subtitle = "CHIRPS Global Sample (6.03M unit-mo, unit x mo + ADM1 x ym FE); F: CHIRPS vs ERA5",
    x = "Partial jump in P(any flood in month), percentage points",
    y = NULL
  ) +
  theme_deck(9.1)

g20_ll <- rbind(
  g20[, .(sp_fac, product = "Single CHIRPS",    dll = dll_chirps_single, gain_pct = 100 * (dll_chirps_single / dll_era5_single - 1))],
  g20[, .(sp_fac, product = "Single ERA5-Land", dll = dll_era5_single,   gain_pct = NA_real_)]
)
g20_ll[, prod_fac := factor(product, levels = c("Single CHIRPS", "Single ERA5-Land"))]

p4b_r <- ggplot(g20_ll, aes(dll, sp_fac, fill = prod_fac)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(
    data = g20_ll[product == "Single CHIRPS"],
    aes(label = ifelse(gain_pct >= 0, sprintf("+%.0f%% LL", gain_pct), sprintf("%.0f%%", gain_pct))),
    hjust = -0.10, vjust = -0.25, size = 2.45, colour = CORAL
  ) +
  scale_fill_manual(values = c("Single CHIRPS" = CORAL, "Single ERA5-Land" = BLUE), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title = "B. Poisson log-likelihood gain above FE + temp",
    subtitle = "CHIRPS adds +37% to +77% more LL on totals, max-day, local tails & cubics",
    x = "Delta Log-Likelihood vs. temperature + FE baseline",
    y = NULL
  ) +
  theme_deck(9.1)

save_deck_pdf("fig_deck_04b_monthly_horserace.pdf", p4b_l + p4b_r + plot_layout(widths = c(1.18, 0.98)))

# ==============================================================================
# Figure 4C (Section 4): Country-by-Country Flood Prediction & RL10 Disagreement
# ==============================================================================
ce80 <- copy(tab17e)[spec_id == "ge_80mm" & !climate_country %in% c("ARG", "FRA")]
ce80[, diff_b := chirps_joint_b - era5_joint_b]
setorder(ce80, diff_b)
ce80[, c_fac := factor(climate_country, levels = climate_country)]

ce80_long <- rbind(
  ce80[, .(c_fac, product = "CHIRPS >= 80 mm | ERA5", est = chirps_joint_b, se = chirps_joint_se)],
  ce80[, .(c_fac, product = "ERA5 >= 80 mm | CHIRPS", est = era5_joint_b,   se = era5_joint_se)]
)
ce80_long[, prod_fac := factor(product, levels = c("CHIRPS >= 80 mm | ERA5", "ERA5 >= 80 mm | CHIRPS"))]

p4c_l <- ggplot(ce80_long, aes(est, c_fac, colour = prod_fac)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(
    aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
    position = position_dodge(width = 0.50), size = 0.46, linewidth = 0.82
  ) +
  scale_colour_manual(values = c("CHIRPS >= 80 mm | ERA5" = CORAL, "ERA5 >= 80 mm | CHIRPS" = BLUE), name = NULL) +
  labs(
    title = "A. Daily >= 80 mm joint flood horse-race by country",
    subtitle = "Partial log-RR in Flood ~ ERA5_80 + CHIRPS_80 | unit x year x month FE",
    x = "Within-(unit x ym) conditional Poisson log rate-ratio",
    y = NULL
  ) +
  theme_deck(9.0)

tb_c <- copy(tab17b)[!climate_country %in% c("ALL_20", "CORDILLERA_3", "EX_CORDILLERA_17") & !is.na(cor_unit_rl10)]
setorder(tb_c, -cor_unit_rl10)
tb_c[, c_fac := factor(sprintf("%s (%s)", climate_country, fmt_int(n_units)),
                       levels = rev(sprintf("%s (%s)", climate_country, fmt_int(n_units))))]
tb_c[, low_cor := cor_unit_rl10 < 0.50]

p4c_r <- ggplot(tb_c, aes(cor_unit_rl10, c_fac, fill = low_cor)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = INK) +
  geom_col(width = 0.68) +
  geom_text(
    aes(x = ifelse(cor_unit_rl10 >= 0, cor_unit_rl10 + 0.02, cor_unit_rl10 - 0.02),
        hjust = ifelse(cor_unit_rl10 >= 0, 0, 1),
        label = sprintf("%+.2f", cor_unit_rl10)),
    size = 2.45, colour = INK
  ) +
  scale_fill_manual(values = c(`TRUE` = CORAL, `FALSE` = BLUE),
                    labels = c(`TRUE` = "Weak spatial agreement (r < 0.50)", `FALSE` = "Moderate/high (r >= 0.50)"),
                    name = NULL) +
  scale_x_continuous(limits = c(-0.32, 1.02), breaks = seq(-0.2, 1.0, 0.2)) +
  labs(
    title = "B. Cross-unit correlation of 1-in-10-yr return level (RL10)",
    subtitle = "1981-2010 ERA5 vs. CHIRPS RL10 across admin units (BRA r = -0.18, CRI +0.08)",
    x = "Cross-unit Pearson r(ERA5 RL10, CHIRPS RL10)",
    y = NULL
  ) +
  theme_deck(9.0)

save_deck_pdf("fig_deck_04c_country_era5_vs_chirps.pdf", p4c_l + p4c_r + plot_layout(widths = c(1.08, 1.08)))

# ==============================================================================
# Figure 5: Urban News Density vs. Multiplicative Sensitivity & Climate Adaptation
# ==============================================================================
tab05a[, `:=`(
  bin_fac = factor(mm_labels[era5_mm_bin + 1L], levels = mm_labels),
  urb_fac = factor(urban_group, levels = c("Low urban (bottom 1/3)", "Mid urban (middle 1/3)", "High urban (top 1/3)"))
)]

p5_l <- ggplot(tab05a, aes(bin_fac, prob_pct, colour = urb_fac, group = urb_fac)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = c(TEAL, GREY, CORAL), name = NULL) +
  labs(
    title = "A. Unconditional flood rate by urban tertile",
    subtitle = "3.5x higher urban dry-day baseline reflects media density",
    x = "Same-day admin ERA5-Land rainfall (mm)",
    y = "Flood onset probability (% per admin-day)"
  ) +
  theme_deck()

tab05b[, trait_ord := factor(trait, levels = rev(trait))]
p5_r <- ggplot(tab05b, aes(inter_p100_vs_p0, trait_ord)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(
    aes(xmin = inter_p100_vs_p0 - 1.96 * inter_se, xmax = inter_p100_vs_p0 + 1.96 * inter_se,
        colour = inter_pval < 0.01),
    size = 0.55, linewidth = 0.9
  ) +
  scale_colour_manual(values = c(`TRUE` = CORAL, `FALSE` = BLUE), guide = "none") +
  labs(
    title = "B. Multiplicative interaction: (3d rain / 50mm) x Trait rank",
    subtitle = "p100 vs. p0 within country (stratum FE absorbs media bias; coral: p < 0.01)",
    x = "Change in log flood rate-ratio slope (p100 minus p0)", y = NULL
  ) +
  theme_deck()

save_deck_pdf("fig_deck_05_urban_and_traits.pdf", p5_l + p5_r + plot_layout(widths = c(1.08, 1.08)))

# ==============================================================================
# Figure 6: Monthly Extreme-Day Measures & 20-Country Flow Horse-Race
# ==============================================================================
tab06a[, measure_ord := factor(measure, levels = rev(measure))]
p6_l <- ggplot(tab06a, aes(lpm_dprob_pct_per_day, measure_ord)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(
    aes(xmin = lpm_dprob_pct_per_day - 1.96 * lpm_se_pct,
        xmax = lpm_dprob_pct_per_day + 1.96 * lpm_se_pct),
    colour = BLUE, size = 0.55, linewidth = 0.9
  ) +
  geom_text(
    aes(label = sprintf("%.2f d/yr | RR=%.2fx", mean_days_per_yr, fepois_rr_per_day)),
    hjust = -0.08, vjust = -0.45, size = 2.65, colour = INK
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.38))) +
  labs(
    title = "A. Monthly flood probability added per extreme day",
    subtitle = "Full Sample (21 countries, 6.21M unit-mo), unit x month + country x ym FE",
    x = "Change in P(any flood episode in month), percentage points", y = NULL
  ) +
  theme_deck()

tab06b[, spec_ord := factor(spec, levels = rev(spec))]
p6_r <- ggplot(tab06b, aes(est, spec_ord)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                  colour = TEAL, size = 0.6, linewidth = 0.95) +
  geom_text(aes(label = sprintf("+%.3f", est)), vjust = -0.85, size = 2.8, colour = INK) +
  scale_x_continuous(limits = c(0, 0.66)) +
  labs(
    title = "B. Local rain vs. upstream flow",
    subtitle = "Full Sample D8-Flow Subset (20 countries, active N = 1.07M); +1 SD",
    x = "Monthly Poisson log rate-ratio per +1 within-unit SD", y = NULL
  ) +
  theme_deck()

save_deck_pdf("fig_deck_06_monthly_and_flow.pdf", p6_l + p6_r + plot_layout(widths = c(1.22, 0.98)))

# ==============================================================================
# Figure 7 (Extra Test 1): Pluvial vs. Fluvial Mechanisms (Footprint & Archetypes)
# ==============================================================================
fp_long <- melt(
  tab07a,
  id.vars = c("footprint", "upstream_share_pct"),
  measure.vars = c("beta_local_rain", "beta_upstream"),
  variable.name = "driver", value.name = "est"
)
fp_se <- melt(
  tab07a,
  id.vars = "footprint",
  measure.vars = c("se_local_rain", "se_upstream"),
  variable.name = "driver_se", value.name = "se"
)
fp_long[, se := fp_se$se]
fp_long[, driver_lab := fifelse(driver == "beta_local_rain", "Local rain (+1 SD)", "Upstream inflow (+1 SD)")]
fp_long[, fp_ord := factor(footprint, levels = rev(tab07a$footprint))]

p7_l <- ggplot(fp_long, aes(est, fp_ord, colour = driver_lab)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                  position = position_dodge(width = 0.45), size = 0.55, linewidth = 0.9) +
  scale_colour_manual(values = c("Local rain (+1 SD)" = BLUE, "Upstream inflow (+1 SD)" = TEAL), name = NULL) +
  labs(
    title = "A. Horse-race by flood footprint tier",
    subtitle = "Both local rain & upstream flow drive every tier",
    x = "Log rate-ratio per +1 within-unit SD (joint model)", y = NULL
  ) +
  theme_deck()

arch_long <- melt(
  tab07c,
  id.vars = c("archetype", "n_units"),
  measure.vars = c("beta_local_rain", "beta_upstream"),
  variable.name = "driver", value.name = "est"
)
arch_se <- melt(
  tab07c,
  id.vars = "archetype",
  measure.vars = c("se_local_rain", "se_upstream"),
  variable.name = "driver_se", value.name = "se"
)
arch_long[, se := arch_se$se]
arch_long[, driver_lab := fifelse(driver == "beta_local_rain", "Local rain (+1 SD)", "Upstream inflow (+1 SD)")]
arch_long[, arch_ord := factor(archetype, levels = rev(tab07c$archetype))]

p7_r <- ggplot(arch_long, aes(est, arch_ord, colour = driver_lab)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                  position = position_dodge(width = 0.45), size = 0.55, linewidth = 0.9) +
  scale_colour_manual(values = c("Local rain (+1 SD)" = BLUE, "Upstream inflow (+1 SD)" = TEAL), name = NULL) +
  labs(
    title = "B. Urban x Riverine (HAND < 5m)",
    subtitle = "Joint model estimated within each terrain group",
    x = "Log rate-ratio per +1 within-unit SD (joint model)", y = NULL
  ) +
  theme_deck()

save_deck_pdf("fig_deck_07_flow_mechanisms.pdf", p7_l + p7_r + plot_layout(widths = c(1.05, 1.1)))

# ==============================================================================
# Figure 10: ERA5-Land Tail Noise vs. CHIRPS Confirmation (+-1d) & Flood Signal
# ==============================================================================
c_sub <- copy(tab10b)[period == "2000-2025" & era5_total_days >= 100][order(era5_confirm_pct)]
c_sub[, `:=`(
  mod_pct = pmax(0, 100 - era5_confirm_pct - era5_phantom_pct),
  ctry_fac = factor(sprintf("%s (%s d)", climate_country, fmt_int(era5_total_days)),
                    levels = sprintf("%s (%s d)", climate_country, fmt_int(era5_total_days)))
)]
c_long <- melt(
  c_sub,
  id.vars = "ctry_fac",
  measure.vars = c("era5_confirm_pct", "mod_pct", "era5_phantom_pct"),
  variable.name = "part", value.name = "pct"
)
c_long[, part_lab := factor(
  part,
  levels = c("era5_phantom_pct", "mod_pct", "era5_confirm_pct"),
  labels = c("Phantom (CHIRPS <25 mm)", "Moderate CHIRPS (25-100 mm)", "Confirmed >=100 mm (+-1d)")
)]

p10_l <- ggplot(c_long, aes(pct, ctry_fac, fill = part_lab)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c(
    "Phantom (CHIRPS <25 mm)"     = AMBER,
    "Moderate CHIRPS (25-100 mm)" = BLUE,
    "Confirmed >=100 mm (+-1d)"   = CORAL
  ), name = NULL) +
  labs(
    title = "A. Partition of ERA5 >= 100 mm days by CHIRPS (+-1d)",
    subtitle = "66% of COL & 53% of ECU ERA5 >=100 mm days have CHIRPS <25 mm",
    x = "% of ERA5-Land >= 100 mm admin-days (2000-2025)", y = NULL
  ) +
  theme_deck()

d10_r <- copy(tab10c)[spec %in% c(
  "Daily >= 100 mm (All CHIRPS countries)",
  "Daily >= 100 mm (COL + ECU + CRI)",
  "Daily >= 100 mm (Excl. COL, ECU & CRI)"
) & bucket_code > 0]
d10_r[, `:=`(
  samp_short = fcase(
    grepl("All CHIRPS", spec), "All 20 countries",
    grepl("COL \\+ ECU", spec), "COL+ECU+CRI",
    default = "Excl. COL/ECU/CRI"
  ),
  b_short = factor(bucket_code, levels = c(1, 2, 3, 4), labels = c(
    "ERA5-only phantom\n(CHIRPS <25 mm)",
    "ERA5-only mod.\n(CHIRPS 25-100 mm)",
    "CHIRPS-only\n(ERA5 <100 mm)",
    "Confirmed >=100 mm\n(both +-1d)"
  ))
)]
d10_r[, samp_fac := factor(samp_short, levels = c("COL+ECU+CRI", "All 20 countries", "Excl. COL/ECU/CRI"))]

p10_r <- ggplot(d10_r, aes(rr, b_short, colour = samp_fac)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = rr_lo, xmax = rr_hi),
                  position = position_dodge(width = 0.55), size = 0.52, linewidth = 0.85) +
  scale_x_log10(breaks = c(1, 2, 4, 8, 12)) +
  scale_colour_manual(values = c(AMBER, BLUE, CORAL), name = NULL) +
  labs(
    title = "B. Exact within-(unit x ym) flood rate ratio",
    subtitle = "Cordillera ERA5 phantoms have null flood signal (1.45x, p = 0.21)",
    x = "Daily flood onset rate ratio vs. <100 mm day (log scale)", y = NULL
  ) +
  theme_deck()

save_deck_pdf("fig_deck_10_era5_chirps_confirmation.pdf", p10_l + p10_r + plot_layout(widths = c(1.08, 1.08)))

# ==============================================================================
# Figure 11: How Candidate Extreme-Rainfall Functional Forms Cause Floods
# ==============================================================================
keep_specs_11 <- c(
  "days_gt_p99_f20", "chirps_days_gt_p99_f20",
  "days_gt_p999_f20", "chirps_days_gt_p999_f20", "agree_days_p999",
  "days_gt_rl10", "chirps_days_gt_rl10", "agree_days_rl10",
  "era5_only_days100", "days_gt_100mm", "chirps_days_gt_100mm", "agree_days80", "agree_days100",
  "era5_cubic_150", "era5_cubic_150_nocol", "chirps_cubic_150"
)
h11 <- copy(tab11a)[spec_id %in% keep_specs_11]
h11[, ord := match(spec_id, rev(keep_specs_11))]
setorder(h11, ord)
h11[, lab_fac := factor(label, levels = label)]
fam11_map <- c(
  "1. Routine percentiles"        = "Routine p99",
  "2. Local tail / return period" = "Local p99.9 / RL10",
  "3. Absolute deluge thresholds" = "Absolute >=80/100 mm",
  "4. Daily cubic polynomials"    = "Daily cubic (150 mm)"
)
h11[, fam_short := factor(fam11_map[family], levels = unname(fam11_map))]

p11_l <- ggplot(h11, aes(lpm_pp_all, lab_fac, colour = fam_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = lpm_pp_all - 1.96 * lpm_se_all, xmax = lpm_pp_all + 1.96 * lpm_se_all),
                  size = 0.48, linewidth = 0.85) +
  scale_colour_manual(values = c(
    "Routine p99"          = GREY,
    "Local p99.9 / RL10"   = TEAL,
    "Absolute >=80/100 mm" = CORAL,
    "Daily cubic (150 mm)" = BLUE
  ), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    title = "A. Full-window monthly flood conversion (2000-25)",
    subtitle = "CHIRPS Global Sample (20 countries, N = 6.03M, unit x mo + ADM1 x ym FE)",
    x = "Jump in P(any flood episode in month), percentage points", y = NULL
  ) +
  theme_deck(9.4)

j11 <- copy(tab11b)[model %in% c("1. Joint >= 100 mm decomposition", "3. Joint >= 100 mm + Upstream Routed Flow")]
j_pretty <- c(
  "agree_days100"        = "Confirmed >= 100 mm (both +-1d)",
  "chirps_only_days100"  = "CHIRPS-only >= 100 mm",
  "era5_only_days100"    = "ERA5-only >= 100 mm (all)",
  "era5_mod_days100"     = "ERA5-only >= 100 mm (CHIRPS 25-99)",
  "era5_phantom_days100" = "ERA5 phantom >= 100 mm (CHIRPS <25)",
  "z_upstream"           = "Upstream routed river flow (+1 SD)"
)
j11[, `:=`(
  term_lab = factor(j_pretty[term], levels = rev(unname(j_pretty))),
  mod_short = fifelse(grepl("Flow", model), "+ Upstream Flow", "Pluvial >=100 mm")
)]

p11_r <- ggplot(j11, aes(pois_log_rr, term_lab, colour = mod_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = pois_log_rr - 1.96 * pois_se, xmax = pois_log_rr + 1.96 * pois_se),
                  position = position_dodge(width = 0.45), size = 0.52, linewidth = 0.85) +
  scale_colour_manual(values = c("Pluvial >=100 mm" = BLUE,
                                 "+ Upstream Flow" = TEAL), name = NULL) +
  labs(
    title = "B. Joint monthly flood horse-race",
    subtitle = "With upstream flow, ERA5-only >=100 mm is 0.000 (t = -0.01)",
    x = "Monthly FE Poisson log rate-ratio", y = NULL
  ) +
  theme_deck(9.5)

save_deck_pdf("fig_deck_11_rain_specs_horserace.pdf", p11_l + p11_r + plot_layout(widths = c(1.22, 0.98)))

# Appendix companion to Figure 11: Modern digital news (2020-25) vs. Full sample (2000-25) & UPC cities
h11_app_l <- rbind(
  h11[, .(lab_fac, series = "Full sample (2000-25)", pp = lpm_pp_all, se = lpm_se_all)],
  h11[, .(lab_fac, series = "Modern digital news (2020-25)", pp = lpm_pp_2020_25, se = lpm_se_2020_25)]
)
p11_app_a <- ggplot(h11_app_l, aes(pp, lab_fac, colour = series)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = pp - 1.96 * se, xmax = pp + 1.96 * se),
                  position = position_dodge(width = 0.50), size = 0.44, linewidth = 0.82) +
  scale_colour_manual(values = c("Full sample (2000-25)" = BLUE, "Modern digital news (2020-25)" = CORAL), name = NULL) +
  labs(
    title = "A. Full sample (2000-25) vs. modern digital news (2020-25)",
    subtitle = "Higher 2020-25 media baseline scales +pp slopes 1.3-1.8x while preserving tail-vs.-p99 separation",
    x = "Jump in P(any flood episode in month), percentage points", y = NULL
  ) +
  theme_deck(9.3)

h11_app_r <- rbind(
  h11[, .(lab_fac, series = "All units (2020-25)", pp = lpm_pp_2020_25, se = lpm_se_2020_25)],
  h11[, .(lab_fac, series = "UPC cities (2020-25)", pp = lpm_pp_upc_20, se = lpm_se_upc_20)]
)
p11_app_b <- ggplot(h11_app_r, aes(pp, lab_fac, colour = series)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = pp - 1.96 * se, xmax = pp + 1.96 * se),
                  position = position_dodge(width = 0.50), size = 0.44, linewidth = 0.82) +
  scale_colour_manual(values = c("All units (2020-25)" = CORAL, "UPC cities (2020-25)" = TEAL), name = NULL) +
  labs(
    title = "B. Modern digital-news era: pooled vs. UPC cities",
    subtitle = "Within ADM1 x ym FE, CHIRPS cubics & confirmed RL10 lead in UPC cities",
    x = "Jump in P(any flood in month), pp", y = NULL
  ) +
  theme_deck(9.3)

save_deck_pdf("fig_deck_app_11_modern_news.pdf", p11_app_a + p11_app_b + plot_layout(widths = c(1.08, 1.02)))

# ==============================================================================
# Figure 12: How Vulnerability-Index Covariates & Terrain Profiles Shape
#            Flood Conversion (CHIRPS Global Sample, 2000-2025)
# ==============================================================================
c5_map <- c(
  c_coastal      = "Coastal (pop < 10m)",
  c_riverine     = "Riverine (HAND < 5m)",
  c_urban        = "Urban (PC1 share/dens/built)",
  c_unaccustomed = "Unaccustomed (low wettest day)",
  c_poor         = "Poor (-log GDPpc)"
)
s1_joint <- copy(tab12a)[mode == "5-concept joint" & exp_col %in% c("days_gt_50mm", "agree_days100", "agree_days_rl10")]
s1_joint[, `:=`(
  c_fac = factor(c5_map[target_id], levels = rev(unname(c5_map))),
  ex_short = factor(exp_col,
                    levels = c("days_gt_50mm", "agree_days100", "agree_days_rl10"),
                    labels = c("Fixed >50 mm (ERA5)", "Confirmed >=100 mm", "Confirmed >1-in-10-yr (RL10)"))
)]

p12_l <- ggplot(s1_joint, aes(lpm_slope_pp, c_fac, colour = ex_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = lpm_slope_pp - 1.96 * lpm_slope_se, xmax = lpm_slope_pp + 1.96 * lpm_slope_se),
                  position = position_dodge(width = 0.54), size = 0.48, linewidth = 0.85) +
  scale_colour_manual(values = c(AMBER, CORAL, TEAL), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    title = "A. Joint 5-concept flood slopes: fixed mm vs. local RL10",
    subtitle = "Coastal (<10m) raises flooding; Unaccustomed shifts fixed mm but vanishes under RL10",
    x = "Change in P(any flood in month) slope (p100 - p0 global rank, pp)", y = NULL
  ) +
  theme_deck(9.2)

prof_order <- c(
  "Rich Urban-Coastal (>$11k)",
  "Urban-Poor-Coastal (UPC)",
  "Urban-Poor-Riverine (HAND<5m)",
  "Rural Poor"
)
p12_dt <- copy(tab12b)[profile_label %in% prof_order]
p12_dt[, ord := match(profile_label, rev(prof_order))]
setorder(p12_dt, ord)
prof_disp <- unique(p12_dt[, .(ord, disp = sprintf("%s\n(%s units)", profile_label, fmt_int(n_units)))])
setorder(prof_disp, ord)
p12_dt[, prof_fac := factor(sprintf("%s\n(%s units)", profile_label, fmt_int(n_units)), levels = prof_disp$disp)]
p12_ex_lvls <- c(
  "ERA5 > p99 (>=20 mm)",
  "CHIRPS > p99 (>=20 mm)",
  "Confirmed >= 100 mm (+-1d)",
  "Confirmed > 1-in-10-yr (+-1d)"
)
p12_ex_short <- c(
  "ERA5 > p99 (>=20 mm)"          = "ERA5 > p99",
  "CHIRPS > p99 (>=20 mm)"        = "CHIRPS > p99",
  "Confirmed >= 100 mm (+-1d)"    = "Confirmed >= 100 mm",
  "Confirmed > 1-in-10-yr (+-1d)" = "Confirmed > RL10"
)
p12_dt[, ex_fac := factor(p12_ex_short[exposure], levels = unname(p12_ex_short[p12_ex_lvls]))]

p12_r <- ggplot(p12_dt, aes(lpm_pp_all, prof_fac, colour = ex_fac)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = GREY) +
  geom_pointrange(aes(xmin = lpm_pp_all - 1.96 * lpm_se_all, xmax = lpm_pp_all + 1.96 * lpm_se_all),
                  position = position_dodge(width = 0.56), size = 0.48, linewidth = 0.85) +
  scale_colour_manual(values = c(
    "ERA5 > p99"          = GREY,
    "CHIRPS > p99"        = BLUE,
    "Confirmed >= 100 mm" = CORAL,
    "Confirmed > RL10"    = TEAL
  ), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    title = "B. Flood conversion across urban & terrain profiles (2000-25)",
    subtitle = "Both Rich & Poor low-lying cities flood physically; confirmed deluges multiply >p99",
    x = "Jump in P(any flood in month) per extreme day, pp", y = NULL
  ) +
  theme_deck(9.2)

save_deck_pdf("fig_deck_12_index_flood_heterogeneity.pdf", p12_l + p12_r + plot_layout(widths = c(1.08, 1.08)))

# ==============================================================================
# Figure 14 (Section 6): Daily Rainfall Polynomial -> Aggregated Monthly Floods
#                        on Joined `temperature_response.pdf` Panel
# ==============================================================================
lag_dt14 <- copy(tab15b)[spec_id == "chirps_11iso_lead" & model == "ols_unwt" & lhs == "any_flood_pp"]
lag_map14 <- c(
  "cum_lag0_1"    = "Cumulative (lag 0+1)",
  "lag0"          = "Same month (lag 0)",
  "lag1"          = "Prior month (lag 1)",
  "lead1_placebo" = "Next month (t+1 placebo)"
)
lag_lvls14 <- unname(lag_map14)
lag_cols14 <- c(
  "Cumulative (lag 0+1)"     = CORAL,
  "Same month (lag 0)"       = BLUE,
  "Prior month (lag 1)"      = TEAL,
  "Next month (t+1 placebo)" = GREY
)
lag_ltys14 <- c(
  "Cumulative (lag 0+1)"     = "solid",
  "Same month (lag 0)"       = "dashed",
  "Prior month (lag 1)"      = "dotdash",
  "Next month (t+1 placebo)" = "dotted"
)
lag_dt14 <- lag_dt14[component %in% names(lag_map14)]
lag_dt14[, comp_fac := factor(lag_map14[component], levels = lag_lvls14)]

p14_top <- ggplot(lag_dt14, aes(rain_mm, est, colour = comp_fac, linetype = comp_fac)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_ribbon(
    data = lag_dt14[component == "cum_lag0_1"],
    aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se),
    fill = CORAL, alpha = 0.14, colour = NA, inherit.aes = TRUE, show.legend = FALSE
  ) +
  geom_ribbon(
    data = lag_dt14[component == "lead1_placebo"],
    aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se),
    fill = GREY, alpha = 0.14, colour = NA, inherit.aes = TRUE, show.legend = FALSE
  ) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = lag_cols14, breaks = lag_lvls14, name = NULL) +
  scale_linetype_manual(values = lag_ltys14, breaks = lag_lvls14, name = NULL) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(
    title = "A. Lag & placebo anatomy: daily rain cubic -> monthly flood",
    subtitle = "1 day at R mm vs. 0 mm (CHIRPS K=3, Saturated FE + K=4 temp lags)",
    x = NULL,
    y = "Delta P(any flood in month), pp"
  ) +
  theme_deck(9.0) +
  theme(axis.text.x = element_blank())

sup14 <- copy(tab15d)[bin_low_mm <= 195]
sup14[, log10_days := log10(pmax(1, n_days))]
p14_bot <- ggplot(sup14, aes(bin_low_mm + 2.5, log10_days, colour = product)) +
  geom_step(linewidth = 0.7) +
  scale_colour_manual(values = c("ERA5-Land (12 ISOs)" = BLUE, "CHIRPS (11 ISOs)" = CORAL), name = NULL) +
  scale_x_continuous(limits = c(0, 200), breaks = seq(0, 200, 50)) +
  scale_y_continuous(breaks = c(3, 5, 7), labels = c("1k", "100k", "10M")) +
  labs(x = "Daily rainfall R (mm), 1 day vs. 0 mm", y = "Days (log)") +
  theme_deck(8.6) +
  theme(legend.position = "none", plot.margin = margin(0, 12, 4, 6))

cmp14 <- rbind(
  tab15b[spec_id %in% c("era5_12iso_sat", "era5_ex_colecu", "chirps_11iso") &
           component == "cum_lag0_1" & model == "ols_unwt" & lhs == "any_flood_pp"][, panel := "LPM: Delta P(any flood), pp"],
  tab15b[spec_id %in% c("era5_12iso_sat", "era5_ex_colecu", "chirps_11iso") &
           component == "cum_lag0_1" & model == "fepois" & lhs == "n_episodes_l0"][, panel := "FE Poisson: 100 x log RR (episodes)"]
)
sp_map14 <- c(
  "era5_12iso_sat" = "ERA5-Land K=3 (12 ISOs)",
  "era5_ex_colecu" = "ERA5-Land K=3 (ex-COL/ECU)",
  "chirps_11iso"   = "CHIRPS K=3 (11 ISOs)"
)
cmp14[, sp_fac := factor(sp_map14[spec_id], levels = unname(sp_map14))]
cmp14[, panel_fac := factor(panel, levels = c("LPM: Delta P(any flood), pp", "FE Poisson: 100 x log RR (episodes)"))]

p14_r <- ggplot(cmp14, aes(rain_mm, est, colour = sp_fac, fill = sp_fac, linetype = sp_fac)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ panel_fac, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c(
    "ERA5-Land K=3 (12 ISOs)"    = BLUE,
    "ERA5-Land K=3 (ex-COL/ECU)" = AMBER,
    "CHIRPS K=3 (11 ISOs)"       = CORAL
  ), name = NULL) +
  scale_fill_manual(values = c(
    "ERA5-Land K=3 (12 ISOs)"    = BLUE,
    "ERA5-Land K=3 (ex-COL/ECU)" = AMBER,
    "CHIRPS K=3 (11 ISOs)"       = CORAL
  ), guide = "none") +
  scale_linetype_manual(values = c(
    "ERA5-Land K=3 (12 ISOs)"    = "solid",
    "ERA5-Land K=3 (ex-COL/ECU)" = "dashed",
    "CHIRPS K=3 (11 ISOs)"       = "solid"
  ), name = NULL) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(
    title = "B. ERA5-Land vs. CHIRPS polynomial flood curves (cum. lag 0+1)",
    subtitle = "COL/ECU phantoms bend native ERA5 K=3 down in tail; CHIRPS rises monotonically",
    x = "Daily rainfall R (mm), 1 day vs. 0 mm",
    y = NULL
  ) +
  theme_deck(9.1)

p14_left <- p14_top / p14_bot + plot_layout(heights = c(3.2, 1.0))
save_deck_pdf("fig_deck_14_poly_to_flood_curves.pdf", (p14_left | p14_r) + plot_layout(widths = c(1.05, 1.10)))

# ==============================================================================
# Figure 15 (Section 6): Joint ERA5 + CHIRPS Daily Polynomial Horse-Race on
#                        `03_panel_full_rainfall.parquet`
# ==============================================================================
jc15 <- rbindlist(list(
  copy(tab17h)[spec_id == "joint_11iso_k3" & model == "ols_unwt"  & component == "cum_lag0_1"][, panel := "Unweighted LPM\n(+pp flood prob.)"],
  copy(tab17h)[spec_id == "joint_11iso_k3" & model == "ols_popwt" & component == "cum_lag0_1"][, panel := "Pop.-weighted LPM\n(+pp flood prob.)"],
  copy(tab17h)[spec_id == "joint_11iso_k3" & model == "fepois"    & component == "cum_lag0_1"][, panel := "FE Poisson\n(100 x log RR)"]
))
jc_lvls <- c("CHIRPS | ERA5-Land", "ERA5-Land | CHIRPS")
jc15[, `:=`(
  prod_fac  = factor(product, levels = jc_lvls),
  panel_fac = factor(panel, levels = c("Unweighted LPM\n(+pp flood prob.)", "Pop.-weighted LPM\n(+pp flood prob.)", "FE Poisson\n(100 x log RR)"))
)]

p15_l <- ggplot(jc15, aes(rain_mm, est, colour = prod_fac, fill = prod_fac, linetype = prod_fac)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.14, colour = NA, show.legend = FALSE) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ panel_fac, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c("CHIRPS | ERA5-Land" = CORAL, "ERA5-Land | CHIRPS" = BLUE),
                      breaks = jc_lvls, name = NULL) +
  scale_fill_manual(values = c("CHIRPS | ERA5-Land" = CORAL, "ERA5-Land | CHIRPS" = BLUE), guide = "none") +
  scale_linetype_manual(values = c("CHIRPS | ERA5-Land" = "solid", "ERA5-Land | CHIRPS" = "dashed"),
                        breaks = jc_lvls, name = NULL) +
  labs(
    title = "A. Joint polynomial curves: Flood ~ ERA5 K=3 + CHIRPS K=3",
    subtitle = "Monthly Deaths CHIRPS Sample (11 ISOs, N = 3.35M, Sat. FE + K=4 temp lags + wind)",
    x = "Daily rainfall R (mm), 1 day vs. 0 mm (cum. lag 0+1)",
    y = "Partial monthly flood response"
  ) +
  theme_deck(8.8) +
  theme(strip.text = element_text(face = "bold", colour = INK, size = 8.0))

f_pool <- data.table(
  grp  = "Pooled specifications (N = 0.68M - 3.35M)",
  item = c(
    "LPM: All CHIRPS ISOs (K=3)",
    "LPM: Pop.-weighted (K=3)",
    "FE Poisson: Flood episodes",
    "LPM: Excl. COL & ECU (9 ISOs)",
    "LPM: 2020-24 modern news",
    "LPM: Quartic rain (K=4)"
  ),
  f_chirps = c(
    tab17i[spec_id == "joint_11iso_k3"     & model == "ols_unwt",  wald_F_chirps_lag0_1],
    tab17i[spec_id == "joint_11iso_k3"     & model == "ols_popwt", wald_F_chirps_lag0_1],
    tab17i[spec_id == "joint_11iso_k3"     & model == "fepois",    wald_F_chirps_lag0_1],
    tab17i[spec_id == "joint_ex_colecu_k3" & model == "ols_unwt",  wald_F_chirps_lag0_1],
    tab17i[spec_id == "joint_2020_24_k3"   & model == "ols_unwt",  wald_F_chirps_lag0_1],
    tab17i[spec_id == "joint_11iso_k4"     & model == "ols_unwt",  wald_F_chirps_lag0_1]
  ),
  f_era5 = c(
    tab17i[spec_id == "joint_11iso_k3"     & model == "ols_unwt",  wald_F_era5_lag0_1],
    tab17i[spec_id == "joint_11iso_k3"     & model == "ols_popwt", wald_F_era5_lag0_1],
    tab17i[spec_id == "joint_11iso_k3"     & model == "fepois",    wald_F_era5_lag0_1],
    tab17i[spec_id == "joint_ex_colecu_k3" & model == "ols_unwt",  wald_F_era5_lag0_1],
    tab17i[spec_id == "joint_2020_24_k3"   & model == "ols_unwt",  wald_F_era5_lag0_1],
    tab17i[spec_id == "joint_11iso_k4"     & model == "ols_unwt",  wald_F_era5_lag0_1]
  )
)

iso_keep15 <- c("MEX", "PHL", "BRA", "THA", "KOR", "COL", "CRI", "PER")
f_iso <- copy(tab17j)[iso %in% iso_keep15]
f_iso[, ord := match(iso, iso_keep15)]
setorder(f_iso, ord)
f_ctry <- f_iso[, .(
  grp      = "Country panels (LPM K=3)",
  item     = iso,
  f_chirps = wald_F_chirps_given_era5,
  f_era5   = wald_F_era5_given_chirps
)]

f_all15 <- rbind(f_pool, f_ctry)
item_lvls15 <- rev(f_all15$item)
f_long15 <- rbind(
  f_all15[, .(grp, item, product = "F(CHIRPS | ERA5)", fval = f_chirps)],
  f_all15[, .(grp, item, product = "F(ERA5 | CHIRPS)", fval = f_era5)]
)
f_long15[, `:=`(
  item_fac = factor(item, levels = item_lvls15),
  prod_fac = factor(product, levels = c("F(CHIRPS | ERA5)", "F(ERA5 | CHIRPS)")),
  grp_fac  = factor(grp, levels = c("Pooled specifications (N = 0.68M - 3.35M)", "Country panels (LPM K=3)"))
)]

p15_r <- ggplot(f_long15, aes(fval, item_fac, fill = prod_fac)) +
  geom_col(position = position_dodge(width = 0.74), width = 0.66) +
  facet_grid(grp_fac ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("F(CHIRPS | ERA5)" = CORAL, "F(ERA5 | CHIRPS)" = BLUE), name = NULL) +
  labs(
    title = "B. Partial Wald F-stats in joint regression",
    subtitle = "CHIRPS dominates ERA5 4x-8x even excluding COL & ECU",
    x = "Joint Wald F-statistic on lag 0+1 polynomial terms",
    y = NULL
  ) +
  theme_deck(8.8) +
  theme(strip.text.y = element_blank())

save_deck_pdf("fig_deck_15_temp_panel_joint_poly_horserace.pdf", (p15_l | p15_r) + plot_layout(widths = c(1.24, 0.96)))

# ==============================================================================
# Figures 16A & 16B (Section 6.2): Comparing CHIRPS Extreme-Rainfall Functional
#                                  Forms on `03_panel_full_rainfall.parquet`
# ==============================================================================
cv_keep <- c(
  "nonparam_bins" = "Non-parametric 9 bins",
  "poly_k1"       = "Linear total (K=1)",
  "poly_k2"       = "Quadratic (K=2)",
  "poly_k3_grid"  = "Cubic (K=3, Poly 3)",
  "poly_k4"       = "Quartic (K=4)",
  "spline_3knot"  = "3-knot spline (25/75/125)"
)
c16 <- copy(tab18a)[spec_id %in% names(cv_keep) & model %in% c("ols_unwt", "fepois")]
c16[, `:=`(
  sp_fac = factor(cv_keep[spec_id], levels = unname(cv_keep)),
  mdl_fac = factor(model,
                   levels = c("ols_unwt", "fepois"),
                   labels = c("A. Unweighted LPM: Delta P(any flood in month), pp",
                              "B. FE Poisson: 100 x log RR (flood episodes)"))
)]

bins16 <- c16[spec_id == "nonparam_bins"]
para16 <- c16[spec_id != "nonparam_bins" & rain_mm != 2.5]

p16a <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = GREY, linewidth = 0.35) +
  geom_ribbon(
    data = bins16,
    aes(x = rain_mm, ymin = est - 1.96 * se, ymax = est + 1.96 * se),
    fill = "#94A3B8", alpha = 0.23
  ) +
  geom_step(
    data = bins16,
    aes(x = rain_mm, y = est, colour = sp_fac, linetype = sp_fac),
    linewidth = 0.95
  ) +
  geom_line(
    data = para16,
    aes(x = rain_mm, y = est, colour = sp_fac, linetype = sp_fac),
    linewidth = 0.92
  ) +
  facet_wrap(~ mdl_fac, nrow = 1, scales = "free_y") +
  scale_colour_manual(
    values = c(
      "Non-parametric 9 bins"     = INK,
      "Linear total (K=1)"        = GREY,
      "Quadratic (K=2)"           = AMBER,
      "Cubic (K=3, Poly 3)"       = CORAL,
      "Quartic (K=4)"             = BLUE,
      "3-knot spline (25/75/125)" = TEAL
    ),
    breaks = unname(cv_keep), name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Non-parametric 9 bins"     = "solid",
      "Linear total (K=1)"        = "dotted",
      "Quadratic (K=2)"           = "dashed",
      "Cubic (K=3, Poly 3)"       = "solid",
      "Quartic (K=4)"             = "dotdash",
      "3-knot spline (25/75/125)" = "longdash"
    ),
    breaks = unname(cv_keep), name = NULL
  ) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(
    title = "CHIRPS functional-form shapes vs. non-parametric daily mm bins (cum. lag 0+1)",
    subtitle = "Monthly Deaths CHIRPS Sample (11 ISOs, N = 3.35M, Saturated FE + K=4 temp + wind; grey ribbon = 9-bin 95% CI)",
    x = "Daily CHIRPS rainfall R (mm), 1 day vs. 0 mm",
    y = NULL
  ) +
  theme_deck(9.2)

save_deck_pdf("fig_deck_16a_chirps_functional_shapes.pdf", p16a, h = 4.55)

# Figure 16B: Degree-of-freedom penalized nonlinear fit (vs. Linear K=1) &
#             Clean incremental encompassing tests on top of Grid-cell Poly 3
b16_map <- c(
  "k1_plus_max3d"   = "K=1 + Max 3-day rain (df=4)",
  "hinge_50mm"      = "Piecewise hinge >50 mm (df=4)",
  "poly_k2"         = "Quadratic daily rain K=2 (df=4)",
  "poly_k3_grid"    = "Cubic Poly 3, grid-cell (df=6)",
  "poly_k3_adm"     = "Cubic Poly 3, admin-day (df=6)",
  "k1_plus_ge100"   = "K=1 + Days >= 100 mm (df=4)",
  "poly_k4"         = "Quartic daily rain K=4 (df=8)",
  "k1_plus_p99"     = "K=1 + Days > local p99 (df=4)",
  "k1_plus_p999"    = "K=1 + Days > local p99.9 (df=4)",
  "spline_3knot"    = "3-knot spline 25/75/125 (df=8)",
  "k1_plus_rl10"    = "K=1 + Days > local RL10 (df=4)",
  "local_hinge_rl10"= "Local-climate RL10 hinge (df=4)",
  "local_hinge_p99" = "Local-climate p99 hinge (df=4)",
  "nonparam_bins"   = "9 daily mm step bins (df=16)"
)
b16 <- copy(tab18b)[spec_id %in% names(b16_map)]
b16[, ord := match(spec_id, rev(names(b16_map)))]
setorder(b16, ord)
b16[, `:=`(
  lab_fac  = factor(b16_map[spec_id], levels = b16_map[rev(names(b16_map))]),
  beats_bic = fifelse(pois_bic_gain_vs_k1 > 0, "Beats K=1 on BIC", "Penalized below K=1 by BIC")
)]
b16[, bic_fac := factor(beats_bic, levels = c("Beats K=1 on BIC", "Penalized below K=1 by BIC"))]

p16b_l <- ggplot(b16, aes(y = lab_fac)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = INK, linewidth = 0.45) +
  geom_col(aes(x = pois_bic_gain_vs_k1, fill = bic_fac), width = 0.62) +
  geom_segment(
    aes(x = pois_bic_gain_vs_k1, xend = pois_dll_vs_k1, yend = lab_fac),
    colour = INK, linewidth = 0.45, linetype = "dotted"
  ) +
  geom_point(
    aes(x = pois_dll_vs_k1, shape = "Raw Delta LL (unpenalized)"),
    colour = INK, fill = "white", size = 2.0, stroke = 0.8
  ) +
  geom_text(
    aes(
      x = fifelse(pmax(pois_dll_vs_k1, pois_bic_gain_vs_k1) >= 0,
                  pmax(pois_dll_vs_k1, pois_bic_gain_vs_k1) + 7.5,
                  pmin(pois_dll_vs_k1, pois_bic_gain_vs_k1) - 6.0),
      hjust = fifelse(pmax(pois_dll_vs_k1, pois_bic_gain_vs_k1) >= 0, 0, 1),
      label = sprintf("%+.0f (%+.0f)", pois_bic_gain_vs_k1, pois_dll_vs_k1)
    ),
    size = 2.35, colour = INK
  ) +
  scale_fill_manual(
    values = c("Beats K=1 on BIC" = CORAL, "Penalized below K=1 by BIC" = "#94A3B8"),
    name = NULL
  ) +
  scale_shape_manual(values = c("Raw Delta LL (unpenalized)" = 21), name = NULL) +
  guides(fill = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 2)) +
  scale_x_continuous(limits = c(-235, 160), breaks = c(-150, -75, 0, 50, 100)) +
  labs(
    title = "A. Nonlinear fit gain over Linear K=1 (df=2, dLL=+1,254)",
    subtitle = "Bars: BIC-penalized gain (-0.5 dBIC); dots: raw dLL (gap = df penalty)",
    x = "Poisson log-likelihood gain vs. Linear K=1 (BIC-penalized & raw)", y = NULL
  ) +
  theme_deck(8.7) +
  theme(legend.box = "vertical", legend.spacing.y = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0))

n16 <- copy(tab18c)
pair_map16 <- c(
  "grid_k3_vs_max3d"     = "+ Max 3-day rain (+2 df)",
  "grid_k3_vs_loc_p99h"  = "+ Local p99 hinge (+2 df)",
  "grid_k3_vs_rl10"      = "+ Local Days > RL10 (+2 df)",
  "grid_k3_vs_k4"        = "+ Quartic term C4 (+2 df)",
  "grid_k3_vs_loc_rl10h" = "+ Local RL10 hinge (+2 df)",
  "grid_k3_vs_ge100"     = "+ Fixed Days >= 100 mm (+2 df)",
  "grid_k3_vs_hinge50"   = "+ Fixed >50 mm hinge (+2 df)",
  "grid_k3_vs_adm_k3"    = "+ Admin-day D2, D3 (+4 df)",
  "grid_k3_vs_spline3"   = "+ 3-knot spline (+6 df)"
)
n16 <- n16[pair_id %in% names(pair_map16)]
setorder(n16, pois_add_bic_gain_over_k3)
n16[, `:=`(
  add_lab = factor(pair_map16[pair_id], levels = pair_map16[pair_id]),
  bic_win = factor(fifelse(pois_add_bic_gain_over_k3 > 0, "Improves BIC over Poly 3", "Fails BIC (+df penalty)"),
                   levels = c("Improves BIC over Poly 3", "Fails BIC (+df penalty)"))
)]

p16b_r <- ggplot(n16, aes(y = add_lab)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = INK, linewidth = 0.45) +
  geom_col(aes(x = pois_add_bic_gain_over_k3, fill = bic_win), width = 0.58) +
  geom_segment(
    aes(x = pois_add_bic_gain_over_k3, xend = pois_add_dll_over_k3, yend = add_lab),
    colour = INK, linewidth = 0.45, linetype = "dotted"
  ) +
  geom_point(
    aes(x = pois_add_dll_over_k3, shape = "Raw +dLL over Poly 3"),
    colour = INK, fill = "white", size = 2.1, stroke = 0.8
  ) +
  geom_text(
    aes(
      x = pmax(pois_add_dll_over_k3, 0) + 2.2,
      label = sprintf("+%.1f LL%s (BIC %+.1f)", pois_add_dll_over_k3, stars_p(pois_p_B_given_A), pois_add_bic_gain_over_k3)
    ),
    hjust = 0, size = 2.35, colour = INK
  ) +
  scale_fill_manual(
    values = c("Improves BIC over Poly 3" = TEAL, "Fails BIC (+df penalty)" = "#94A3B8"),
    name = NULL
  ) +
  scale_shape_manual(values = c("Raw +dLL over Poly 3" = 21), name = NULL) +
  guides(fill = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 2)) +
  scale_x_continuous(limits = c(-48, 375), breaks = c(0, 100, 200)) +
  labs(
    title = "B. Incremental signal added on top of Poly 3 (df=6)",
    subtitle = "Tests Flood ~ Grid Poly 3 + Added Terms (stars = Poisson Wald p)",
    x = "Incremental log-likelihood over Poly 3 (BIC-penalized & raw)", y = NULL
  ) +
  theme_deck(8.7) +
  theme(legend.box = "vertical", legend.spacing.y = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0))

save_deck_pdf("fig_deck_16b_chirps_functional_fit_and_placebo.pdf", (p16b_l | p16b_r) + plot_layout(widths = c(1.16, 1.04)), h = 4.60)

# ==============================================================================
# Build booktabs LaTeX tables in output/tables/groundsource_floods/tex/
# ==============================================================================

# 1. Full 21-country table (Backup A1)
write_country_tex <- function(dt_sub, out_file) {
  lines <- c(
    "\\begin{tabular}{llrrr}",
    "\\toprule",
    "Country & Level & Units & Episodes & Ep./unit-yr \\\\",
    "\\midrule"
  )
  for (i in seq_len(nrow(dt_sub))) {
    r <- dt_sub[i]
    lines <- c(lines, sprintf(
      "\\texttt{%s} & \\texttt{%s} & %s & %s & %s \\\\",
      r$climate_country, r$admin_level, fmt_int(r$n_admins),
      fmt_int(r$admin_episodes_main), fmt_dec(r$episodes_per_unit_yr, 2)
    ))
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}")
  writeLines(lines, file.path(DIR_TEX, out_file))
}

top_c <- rbind(head(tab01, 10), tab01[climate_country %in% c("BWA", "CPV")])
write_country_tex(top_c, "tab_top_countries.tex")
write_country_tex(tab01, "tab_all_countries.tex")

# 2. Daily mm-bin summary table (Backup A3)
mm_clean_labs <- c("$0$--$0.1$ (dry)", "$0.1$--$5$", "$5$--$10$", "$10$--$25$", "$25$--$50$",
                   "$50$--$75$", "$75$--$100$", "$100$--$150$", "$150+$")
t2_lines <- c(
  "\\begin{tabular}{lrrrrrr}",
  "\\toprule",
  "Daily ERA5-Land bin (mm) & Admin-days & Mean mm & Onset \\% (2000--25) & Onset \\% (2020--25) & Exact \\texttt{fepois} RR (95\\% CI) & Weighted LPM ($+$pp) \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(tab02a))) {
  r <- tab02a[i]
  lpm_str <- if (is.na(r$lpm_dprob_pct)) "0.00 (ref)" else sprintf("%s (%s)", fmt_sgn(r$lpm_dprob_pct, 2), fmt_dec(r$lpm_se_pct, 2))
  rr_str  <- if (r$era5_mm_bin == 0) "1.00$\\times$ (ref)" else sprintf("%s$\\times$ (%s--%s)", fmt_dec(r$fepois_rr, 2), fmt_dec(r$fepois_rr_lo, 2), fmt_dec(r$fepois_rr_hi, 2))
  t2_lines <- c(t2_lines, sprintf(
    "%s & %s & %s & %s\\%% & %s\\%% & %s & %s \\\\",
    mm_clean_labs[i], fmt_int(r$n_days), fmt_dec(r$mean_prcp_mm, 1),
    fmt_dec(r$prob_ep_main_pct, 2), fmt_dec(r$prob_ep_main_2020_pct, 2), rr_str, lpm_str
  ))
}
t2_lines <- c(t2_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t2_lines, file.path(DIR_TEX, "tab_daily_mm_bins.tex"))

# 3. Flow x Trait Joint Interactions (Appendix A3)
b7_full <- tab07b[model == "Full 4-trait joint interaction (+ Adaptation & Income)"]
term_pretty <- c(
  "z_local_rain"        = "Local monthly rainfall ($+1$ within-unit SD)",
  "z_upstream"          = "Upstream routed inflow ($+1$ within-unit SD)",
  "z_local_rain:c_urb"  = "Local rain $\\times$ Urban share rank ($p_{100}-p_0$)",
  "z_local_rain:c_hand" = "Local rain $\\times$ Riverine HAND $<5$m rank ($p_{100}-p_0$)",
  "z_local_rain:c_wet"  = "Local rain $\\times$ Typical wettest day rank ($p_{100}-p_0$)",
  "z_local_rain:c_gdp"  = "Local rain $\\times$ Log GDPpc rank ($p_{100}-p_0$)",
  "z_upstream:c_urb"    = "Upstream inflow $\\times$ Urban share rank ($p_{100}-p_0$)",
  "z_upstream:c_hand"   = "Upstream inflow $\\times$ Riverine HAND $<5$m rank ($p_{100}-p_0$)",
  "z_upstream:c_wet"    = "Upstream inflow $\\times$ Typical wettest day rank ($p_{100}-p_0$)",
  "z_upstream:c_gdp"    = "Upstream inflow $\\times$ Log GDPpc rank ($p_{100}-p_0$)"
)
b7_sub <- b7_full[term %in% names(term_pretty)]
b7_sub[, ord := match(term, names(term_pretty))][order(ord)]
t7_lines <- c(
  "\\begin{tabular}{lrrrr}",
  "\\toprule",
  "Regressor (19 countries with flow \\& panel traits, active $N = ", fmt_int(b7_sub$n_obs[1]), "$) & Log RR & SE & $z$-stat & $p$-value \\\\",
  "\\midrule"
)
t7_lines[3] <- paste0(t7_lines[3], t7_lines[4], t7_lines[5])
t7_lines <- t7_lines[-c(4, 5)]
for (i in seq_len(nrow(b7_sub))) {
  r <- b7_sub[i]
  t7_lines <- c(t7_lines, sprintf(
    "%s & $%s^{%s}$ & (%s) & $%s$ & %s \\\\",
    term_pretty[[r$term]], fmt_sgn(r$est, 3), stars_p(r$pval),
    fmt_dec(r$se, 3), fmt_sgn(r$tval, 2),
    ifelse(r$pval < 0.0001, "$<0.0001$", fmt_dec(r$pval, 4))
  ))
}
t7_lines <- c(t7_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t7_lines, file.path(DIR_TEX, "tab_flow_interactions.tex"))

# 4. Country-level ERA5 >= 100 mm confirmation & flood-onset table (Backup A6)
c10_sub <- copy(tab10b)[period == "2000-2025" & era5_total_days >= 1][order(-era5_total_days)]
t10_lines <- c(
  "\\begin{tabular}{lrrrrrrr}",
  "\\toprule",
  "Country & ERA5 $\\ge 100$\\,mm (d) & Confirmed (\\%) & Phantom $<25$\\,mm (\\%) & CHIRPS-only (d) & Onset: Phantom & Onset: CHIRPS-only & Onset: Confirmed \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(c10_sub))) {
  r <- c10_sub[i]
  fmt_on <- function(v) ifelse(is.na(v), "---", paste0(fmt_dec(v, 2), "\\%"))
  t10_lines <- c(t10_lines, sprintf(
    "\\texttt{%s} & %s & %s\\%% & %s\\%% & %s & %s & %s & %s \\\\",
    r$climate_country, fmt_int(r$era5_total_days),
    fmt_dec(r$era5_confirm_pct, 1), fmt_dec(r$era5_phantom_pct, 1),
    fmt_int(r$chirps_only_days),
    fmt_on(r$onset_era5_phan_pct), fmt_on(r$onset_chirps_only_pct), fmt_on(r$onset_confirmed_pct)
  ))
}
t10_lines <- c(t10_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t10_lines, file.path(DIR_TEX, "tab_confirm_countries.tex"))

# 5. 20-Country ERA5 vs. CHIRPS Extreme Thresholds & Daily Flood-Prediction Horse-Race (Appendix A5)
tb20 <- copy(tab17b)[!climate_country %in% c("ALL_20", "CORDILLERA_3", "EX_CORDILLERA_17")]
hr80 <- copy(tab17e)[spec_id == "ge_80mm", .(
  climate_country, n_episodes,
  era5_joint_b, era5_joint_se, era5_joint_t,
  chirps_joint_b, chirps_joint_se, chirps_joint_t,
  dll_era5_single, dll_chirps_single
)]
hrp999 <- copy(tab17e)[spec_id == "gt_p999", .(
  climate_country,
  p999_e_j = era5_joint_b, p999_c_j = chirps_joint_b,
  dll_p999_e = dll_era5_single, dll_p999_c = dll_chirps_single
)]
c20_m <- merge(tb20, hr80, by = "climate_country", all.x = TRUE)
c20_m <- merge(c20_m, hrp999, by = "climate_country", all.x = TRUE)
setorder(c20_m, -n_units)

t17e_lines <- c(
  "\\begin{tabular}{lrrrrrrrr}",
  "\\toprule",
  " & & \\multicolumn{3}{c}{\\textbf{1981--2010 1-in-10-yr Return Level (RL$_{10}$)}} & \\multicolumn{4}{c}{\\textbf{Daily $\\ge 80$\\,mm Flood Horse-Race (\\texttt{unit $\\times$ ym} FE)}} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-9}",
  "Country & Units & Med.\\ ERA5 & Med.\\ CHIRPS & Unit $r$ & ERA5 $|$ CHIRPS & CHIRPS $|$ ERA5 & $\\Delta$LL ERA5 & $\\Delta$LL CHIRPS \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(c20_m))) {
  r <- c20_m[i]
  has80 <- !is.na(r$chirps_joint_b) && !r$climate_country %in% c("ARG")
  pe_80 <- if (has80) 2 * pnorm(-abs(r$era5_joint_t)) else NA_real_
  pc_80 <- if (has80) 2 * pnorm(-abs(r$chirps_joint_t)) else NA_real_
  e80_s <- if (has80) sprintf("$%s^{%s}$ (%s)", fmt_sgn(r$era5_joint_b, 2), stars_p(pe_80), fmt_dec(r$era5_joint_se, 2)) else "---"
  c80_s <- if (has80) sprintf("$%s^{%s}$ (%s)", fmt_sgn(r$chirps_joint_b, 2), stars_p(pc_80), fmt_dec(r$chirps_joint_se, 2)) else "---"
  dle_s <- if (has80) fmt_dec(r$dll_era5_single, 1) else "---"
  dlc_s <- if (has80) fmt_dec(r$dll_chirps_single, 1) else "---"
  t17e_lines <- c(t17e_lines, sprintf(
    "\\texttt{%s} & %s & %s\\,mm & %s\\,mm & $%s$ & %s & %s & %s & %s \\\\",
    r$climate_country, fmt_int(r$n_units),
    fmt_dec(r$med_era5_rl10_mm, 1), fmt_dec(r$med_chirps_rl10_mm, 1),
    fmt_sgn(r$cor_unit_rl10, 2),
    e80_s, c80_s, dle_s, dlc_s
  ))
}
t17e_lines <- c(t17e_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t17e_lines, file.path(DIR_TEX, "tab_country_era5_vs_chirps.tex"))

# 6. 12-Country `03_panel_full_rainfall` Unit-Month Collapse Summary (Appendix A7)
t15_lines <- c(
  "\\begin{tabular}{lrrrrrrrr}",
  "\\toprule",
  "ISO & Units & Years & Unit-months & GS match & Flooded mo.\\ (\\%) & Episodes & Mean rain: No-flood & Mean rain: Flood \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(tab15a))) {
  r <- tab15a[i]
  iso_lbl <- if (r$iso == "ALL_12") "\\textbf{All 12 ISOs}" else sprintf("\\texttt{%s}", r$iso)
  if (r$iso == "ALL_12") t15_lines <- c(t15_lines, "\\midrule")
  t15_lines <- c(t15_lines, sprintf(
    "%s & %s & %d--%d & %s & %s\\%% & %s (%s\\%%) & %s & %s\\,mm & %s\\,mm \\\\",
    iso_lbl, fmt_int(r$n_units), r$min_year, r$max_year,
    fmt_int(r$n_unit_months), fmt_dec(r$matched_gs_pct, 1),
    fmt_int(r$flood_months), fmt_dec(r$flood_month_pct, 2),
    fmt_int(r$total_episodes),
    fmt_dec(r$mean_rain_noflood_mm, 0), fmt_dec(r$mean_rain_flood_mm, 0)
  ))
}
t15_lines <- c(t15_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t15_lines, file.path(DIR_TEX, "tab_temp_panel_collapse.tex"))

# 8. Single & Joint Daily Rain Polynomial -> Monthly Flood Horse-Races on `03_panel_full_rainfall` (Appendix A8)
fmt_est_se <- function(e, s) {
  if (is.na(e) || is.na(s) || s <= 0) return("---")
  pv <- 2 * pnorm(-abs(e / s))
  sprintf("$%s^{%s}$ (%s)", fmt_sgn(e, 2), stars_p(pv), fmt_dec(s, 2))
}

t17i_lines <- c(
  "\\begin{tabular}{lrrrrrrr}",
  "\\toprule",
  " & & \\multicolumn{2}{c}{\\textbf{Wald $F$ (lag 0+1)}} & \\multicolumn{2}{c}{\\textbf{150\\,mm Day Response}} & \\multicolumn{2}{c}{\\textbf{200\\,mm Day Response}} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
  "Specification on \\texttt{03\\_panel\\_full\\_rainfall} & $N$ & ERA5 & CHIRPS & ERA5 & CHIRPS & ERA5 & CHIRPS \\\\",
  "\\midrule",
  "\\multicolumn{8}{l}{\\textit{Panel A: Paired single-product cubic regressions (common CHIRPS sample, Saturated FE + K=4 temp + wind)}} \\\\"
)

s_e_unwt <- tab15c[spec_id == "era5_11chirps" & model == "ols_unwt"]
s_c_unwt <- tab15c[spec_id == "chirps_11iso"  & model == "ols_unwt"]
s_e_pop  <- tab15c[spec_id == "era5_11chirps" & model == "ols_popwt"]
s_c_pop  <- tab15c[spec_id == "chirps_11iso"  & model == "ols_popwt"]
s_e_poi  <- tab15c[spec_id == "era5_11chirps" & model == "fepois"]
s_c_poi  <- tab15c[spec_id == "chirps_11iso"  & model == "fepois"]

add_single_pair_row <- function(lbl, re, rc) {
  sprintf(
    "%s & %s & %s & %s & %s & %s & %s & %s \\\\",
    lbl, fmt_int(rc$n_obs),
    fmt_dec(re$wald_F_lag0_1, 1), fmt_dec(rc$wald_F_lag0_1, 1),
    fmt_est_se(re$est_150mm, re$se_150mm), fmt_est_se(rc$est_150mm, rc$se_150mm),
    fmt_est_se(re$est_200mm, re$se_200mm), fmt_est_se(rc$est_200mm, rc$se_200mm)
  )
}
t17i_lines <- c(
  t17i_lines,
  add_single_pair_row("Single-product: Unweighted LPM ($+$pp)", s_e_unwt, s_c_unwt),
  add_single_pair_row("Single-product: Pop.-weighted LPM ($+$pp)", s_e_pop, s_c_pop),
  add_single_pair_row("Single-product: FE Poisson ($100\\times\\log\\text{RR}$)", s_e_poi, s_c_poi),
  "\\midrule",
  "\\multicolumn{8}{l}{\\textit{Panel B: Joint horse-races (\\texttt{Flood $\\sim$ ERA5\\_poly + CHIRPS\\_poly}, 11 CHIRPS ISOs)}} \\\\"
)

j_rows_meta <- list(
  list("joint_11iso_k3",     "ols_unwt",  "Joint $K=3$: Unweighted LPM ($+$pp, all CHIRPS ISOs)"),
  list("joint_11iso_k3",     "ols_popwt", "Joint $K=3$: Pop.-weighted LPM ($+$pp, all CHIRPS ISOs)"),
  list("joint_11iso_k3",     "fepois",    "Joint $K=3$: FE Poisson ($100\\times\\log\\text{RR}$, episodes)"),
  list("joint_ex_colecu_k3", "ols_unwt",  "Joint $K=3$: Unweighted LPM (excl.\\ \\texttt{COL} \\& \\texttt{ECU})"),
  list("joint_ex_colecu_k3", "fepois",    "Joint $K=3$: FE Poisson (excl.\\ \\texttt{COL} \\& \\texttt{ECU})"),
  list("joint_2020_24_k3",   "ols_unwt",  "Joint $K=3$: Unweighted LPM (2020--2024 modern news)"),
  list("joint_11iso_k4",     "ols_unwt",  "Joint $K=4$: Quartic daily rain LPM ($+$pp)"),
  list("joint_11iso_fd_k3",  "ols_unwt",  "Joint $K=3$: Active flood days in month (LPM)")
)
for (jm in j_rows_meta) {
  rj <- tab17i[spec_id == jm[[1]] & model == jm[[2]]]
  if (nrow(rj) == 0L) next
  t17i_lines <- c(t17i_lines, sprintf(
    "%s & %s & %s & %s & %s & %s & %s & %s \\\\",
    jm[[3]], fmt_int(rj$n_obs),
    fmt_dec(rj$wald_F_era5_lag0_1, 1), fmt_dec(rj$wald_F_chirps_lag0_1, 1),
    fmt_est_se(rj$era5_est_150mm, rj$era5_se_150mm), fmt_est_se(rj$chirps_est_150mm, rj$chirps_se_150mm),
    fmt_est_se(rj$era5_est_200mm, rj$era5_se_200mm), fmt_est_se(rj$chirps_est_200mm, rj$chirps_se_200mm)
  ))
}
t17i_lines <- c(t17i_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t17i_lines, file.path(DIR_TEX, "tab_temp_panel_poly_horserace.tex"))

# 8. Section 5 Precise Specification Summary Table (`tab_sec5_specs.tex` — concise & precise)
n_chirps_u_s <- fmt_int(tab17b[climate_country == "ALL_20", n_units])
n_idx_u_s    <- fmt_int(if ("n_units" %in% names(tab12a)) tab12a$n_units[1] else 16130)
t_s5_lines <- c(
  "\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{2.5cm}>{\\raggedright\\arraybackslash}p{2.8cm}>{\\raggedright\\arraybackslash}p{2.4cm}>{\\raggedright\\arraybackslash}p{5.4cm}>{\\raggedright\\arraybackslash}p{2.7cm}@{}}",
  "\\toprule",
  "\\textbf{Block} & \\textbf{Named Sample} & \\textbf{Outcome \\& Model} & \\textbf{Exact Regressors (2000--2025)} & \\textbf{FEs, Controls \\& SEs} \\\\",
  "\\midrule",
  paste0("\\textbf{5A.\\ Candidate rain forms} (Slide~\\ref{main:rainspecs}A) & ",
         "\\textbf{CHIRPS Global Sample} ($N = 6.03$M, ", n_chirps_u_s, " units) & ",
         "$100\\cdot\\text{AnyFlood}_{i,y,m}$ (LPM); $\\text{Ep}_{i,y,m}$ (\\texttt{fepois}) & ",
         "16 single-spec regressions: days $>\\max(p_{99},20)$, $>\\max(p_{99.9},20)$, ERA5 $>\\text{RL}_{10}$, CHIRPS/Conf.\\ $>\\max(\\text{RL}_{10},20)$; days $\\ge 80/100$\\,mm (ERA5, CHIRPS, ERA5-only, $\\pm 1$d Confirmed); cubics $\\sum_d (R_{i,d}/100)^{1..3}$ at $150$\\,mm. & ",
         "$\\mu_{i,m} + \\delta_{s(i),y,m}$; $T, T^2$; ADM1 SEs. \\\\"),
  "\\addlinespace[0.22em]",
  paste0("\\textbf{5B.\\ Joint confirm.\\ + flow} (Slide~\\ref{main:rainspecs}B) & ",
         "\\textbf{CHIRPS Global Sample} (20 ISOs; 19 w/ D8 flow) & ",
         "$\\text{Episodes}_{i,y,m}$ (\\texttt{fepois} log RR) & ",
         "(i) 4-way $\\ge 100$\\,mm split: $\\text{Confirmed}_{\\pm 1\\text{d}} + \\text{CHIRPS-only} + \\text{ERA5-mod}_{[25,100)} + \\text{ERA5-phantom}_{<25}$; (ii) 3-way split $+ z_{i,y,m}^{\\text{up}}$ ($+1$\\,SD D8 inflow, excl.\\ \\texttt{CAN/FRA}). & ",
         "$\\mu_{i,m} + \\delta_{s(i),y,m}$; $T, T^2$; ADM1 SEs. \\\\"),
  "\\addlinespace[0.22em]",
  paste0("\\textbf{5C.\\ Index \\& terrain profiles} (Slide~\\ref{main:idxflood}) & ",
         "\\textbf{CHIRPS Global Sample} (", n_idx_u_s, " trait units) & ",
         "$100\\cdot\\text{AnyFlood}_{i,y,m}$ (LPM); $\\text{Ep}_{i,y,m}$ (\\texttt{fepois}) & ",
         "(i) Joint $H_{i,y,m} \\times \\tilde{\\mathbf{c}}_i$ across 5 centered global ranks (\\texttt{Coastal} $<10$\\,m, \\texttt{Riverine} HAND $<5$\\,m, \\texttt{Urban} PC1, \\texttt{Unaccustomed}, \\texttt{Poor}); (ii) Separate slopes in \\texttt{Rich UC}, \\texttt{UPC}, \\texttt{Urban-Poor-Riverine}, \\texttt{Rural Poor}. & ",
         "$\\mu_{i,m} + \\delta_{s(i),y,m}$; $T, T^2$; ADM1 SEs. \\\\"),
  "\\bottomrule",
  "\\end{tabular}"
)
writeLines(t_s5_lines, file.path(DIR_TEX, "tab_sec5_specs.tex"))

# 10. Section 6.2 Full CHIRPS Functional-Forms Reference Table (Appendix `tab_temp_panel_chirps_forms.tex`)
t18_lines <- c(
  "\\begin{tabular}{lrrrrrrrrr}",
  "\\toprule",
  sprintf("CHIRPS specification (11 ISOs, $N =$~%s) & Total df & Shock / Freq. & Unwt.\\ LPM ($+$pp) & Pop.-wt.\\ LPM ($+$pp) & FE Pois.\\ ($100\\log\\text{RR}$) & Pois.\\ $\\Delta$LL & Pois.\\ $\\Delta$BIC & BIC vs.\\ $K{=}1$ & $t+1$ $p$ \\\\",
          fmt_int(tab18b$n_obs[1])),
  "\\midrule"
)
for (i in seq_len(nrow(tab18b))) {
  r <- tab18b[i]
  if (i > 1L && r$family != tab18b$family[i - 1L]) {
    t18_lines <- c(t18_lines, "\\midrule")
  }
  lab_tex <- gsub(">=", "$\\\\ge$", r$spec_label)
  lab_tex <- gsub(">", "$>$", lab_tex)
  frq_s <- if (!is.na(r$events_per_unit_yr)) sprintf("%s/yr", fmt_dec(r$events_per_unit_yr, 2)) else gsub(">=", "$\\\\ge$", r$benchmark_shock)
  frq_s <- gsub("\\|", "$|$", frq_s)
  pl_s  <- if (is.na(r$placebo_lead1_p)) "---" else fmt_dec(r$placebo_lead1_p, 2)
  bic_k1_s <- if (!isTRUE(r$has_base_rain)) "---" else paste0("$", fmt_sgn(r$pois_bic_gain_vs_k1, 1), "$")
  t18_lines <- c(t18_lines, sprintf(
    "%s & %d & %s & %s & %s & %s & $+%s$ & $%s$ & %s & %s \\\\",
    lab_tex, r$df_total, frq_s,
    fmt_est_se(r$lpm_est, r$lpm_se),
    fmt_est_se(r$pop_est, r$pop_se),
    fmt_est_se(r$pois_est, r$pois_se),
    fmt_int(r$pois_delta_ll),
    fmt_int(r$pois_delta_bic),
    bic_k1_s,
    pl_s
  ))
}
t18_lines <- c(t18_lines, "\\bottomrule", "\\end{tabular}")
writeLines(t18_lines, file.path(DIR_TEX, "tab_temp_panel_chirps_forms.tex"))

# ==============================================================================
# LaTeX Macro Dictionary (`facts_groundsource.tex`)
# ==============================================================================
tp_all   <- tab15a[iso == "ALL_12"]
s1_e12   <- tab15c[spec_id == "era5_12iso_sat" & model == "ols_unwt" & lhs == "any_flood_pp"]
s1_eno   <- tab15c[spec_id == "era5_ex_colecu" & model == "ols_unwt" & lhs == "any_flood_pp"]
s1_c11   <- tab15c[spec_id == "chirps_11iso"   & model == "ols_unwt" & lhs == "any_flood_pp"]

j_k3_unw <- tab17i[spec_id == "joint_11iso_k3"     & model == "ols_unwt"]
j_k3_pop <- tab17i[spec_id == "joint_11iso_k3"     & model == "ols_popwt"]
j_k3_poi <- tab17i[spec_id == "joint_11iso_k3"     & model == "fepois"]
j_k3_exc <- tab17i[spec_id == "joint_ex_colecu_k3" & model == "ols_unwt"]

lad20 <- tab17f[sample == "All 20 CHIRPS countries"]
c100_all <- tab10a[sample == "All 20 CHIRPS countries" & regime == "abs_100mm" & period == "2000-2025"]
c150_all <- tab10a[sample == "All 20 CHIRPS countries" & regime == "abs_150mm" & period == "2000-2025"]
era5_miss100_pct <- 100 * c100_all[bucket_code == 3, n_days] /
  (c100_all[bucket_code == 3, n_days] + c100_all[bucket_code == 4, n_days])
era5_miss150_pct <- 100 * c150_all[bucket_code == 3, n_days] /
  (c150_all[bucket_code == 3, n_days] + c150_all[bucket_code == 4, n_days])
smooth150_lt50_pct <- tab17a[sample == "All 20 CHIRPS countries" & period == "2000-2025" &
                               chirps_mm_bin == 8 & era5_mm_bin <= 4, sum(share_given_chirps_pct)]

facts <- list(
  FactNCountries        = fmt_int(nrow(tab01)),
  FactNUnits            = fmt_int(sum(tab01$n_admins)),
  FactCHIRPSUnits       = fmt_int(tab17b[climate_country == "ALL_20", n_units]),
  FactTraitUnits        = fmt_int(sum(tab01$matched_panel_units)),
  FactTraitDaysM        = fmt_dec(sum(tab05a$n_days) / 1e6, 1),
  FactFlowTraitUnits    = fmt_int(sum(tab07c$n_units)),
  FactIdxUnits          = n_idx_u_s,
  FactNAdminDaysM       = fmt_dec(sum(tab02a$n_days) / 1e6, 1),
  FactRawRecordsM       = "2.65",
  FactMainEpisodes      = fmt_int(sum(tab01$admin_episodes_main)),
  FactLocalEpisodes     = fmt_int(sum(tab01$admin_episodes_local)),
  FactActiveStrata      = fmt_int(312416),
  FactActiveRowsM       = "9.53",
  FactDryOnsetPct       = fmt_dec(tab02a[era5_mm_bin == 0, prob_ep_main_pct], 2),
  FactFiftyRR           = fmt_dec(tab02a[era5_mm_bin == 5, fepois_rr], 1),
  FactHundredRR         = fmt_dec(tab02a[era5_mm_bin == 7, fepois_rr], 1),
  FactOneFiftyRR        = fmt_dec(tab02a[era5_mm_bin == 8, fepois_rr], 1),
  FactOneFiftyRecentPct = fmt_dec(tab02a[era5_mm_bin == 8, prob_ep_main_2020_pct], 1),
  FactPnnOnsetPct       = fmt_dec(tab02b[era5_rel_bin == 2, prob_ep_main_pct], 2),
  FactPnnMeanMM         = fmt_dec(tab02b[era5_rel_bin == 2, mean_prcp_mm], 0),
  FactPnnRR             = fmt_dec(tab02b[era5_rel_bin == 2, fepois_rr], 1),
  FactPnnnOnsetPct      = fmt_dec(tab02b[era5_rel_bin == 3, prob_ep_main_pct], 2),
  FactRLTenOnsetPct     = fmt_dec(tab02b[era5_rel_bin == 4, prob_ep_main_pct], 2),
  FactRLTenRR           = fmt_dec(tab02b[era5_rel_bin == 4, fepois_rr], 1),
  FactAdaptInter        = fmt_sgn(tab05b[rk_col == "rk_wettest_day_mm", inter_p100_vs_p0], 2),
  FactUrbInter          = fmt_sgn(tab05b[rk_col == "rk_urban_share", inter_p100_vs_p0], 2),
  FactMonPnnPP          = fmt_sgn(tab06a[var == "days_gt_p99_f20", lpm_dprob_pct_per_day], 2),
  FactMonPnnnPP         = fmt_sgn(tab06a[var == "days_gt_p999_f20", lpm_dprob_pct_per_day], 2),
  FactMonRLTenPP        = fmt_sgn(tab06a[var == "days_gt_rl10", lpm_dprob_pct_per_day], 2),
  FactFlowLocalBeta     = fmt_sgn(tab06b[3, est], 3),
  FactFlowUpBeta        = fmt_sgn(tab06b[4, est], 3),
  FactFpLocalUpShare    = fmt_dec(tab07a[lhs == "episodes_local", upstream_share_pct], 1),
  FactFpMainUpShare     = fmt_dec(tab07a[lhs == "episodes_main",  upstream_share_pct], 1),
  FactFpLargeUpShare    = fmt_dec(tab07a[lhs == "episodes_large", upstream_share_pct], 1),
  FactEraConfirmPct     = fmt_dec(c100_all[bucket_code == 4, share_of_era5_pct], 1),
  FactEraPhantomPct     = fmt_dec(c100_all[bucket_code == 1, share_of_era5_pct], 1),
  FactEraMissHunPct     = fmt_dec(era5_miss100_pct, 1),
  FactEraMissOneFiftyPct = fmt_dec(era5_miss150_pct, 1),
  FactChirpsOnlyHunDays = fmt_int(c100_all[bucket_code == 3, n_days]),
  FactSmoothLtFiftyPct  = fmt_dec(smooth150_lt50_pct, 1),
  FactCorWithinTot      = fmt_dec(lad20[metric_id == "total_mm", cor_within_fe_monthly], 2),
  FactCorWithinHun      = fmt_dec(lad20[metric_id == "ge_100mm", cor_within_fe_monthly], 3),
  FactCorWithinOneFifty = fmt_dec(lad20[metric_id == "ge_150mm", cor_within_fe_monthly], 3),
  FactJaccardHunPct     = fmt_dec(lad20[metric_id == "ge_100mm", jaccard_pm1d_pct], 1),
  FactJaccardOneFiftyPct = fmt_dec(lad20[metric_id == "ge_150mm", jaccard_pm1d_pct], 1),
  FactColConfirmPct     = fmt_dec(tab10b[climate_country == "COL" & period == "2000-2025", era5_confirm_pct], 1),
  FactColPhantomPct     = fmt_dec(tab10b[climate_country == "COL" & period == "2000-2025", era5_phantom_pct], 1),
  FactOnsetPhantomMod   = fmt_dec(tab10a[sample == "All 20 CHIRPS countries" & regime == "abs_100mm" & period == "2020-2025" & bucket_code == 1, onset_main_pct], 2),
  FactOnsetConfirmMod   = fmt_dec(tab10a[sample == "All 20 CHIRPS countries" & regime == "abs_100mm" & period == "2020-2025" & bucket_code == 4, onset_main_pct], 2),
  FactCordPhantomRR     = fmt_dec(tab10c[spec == "Daily >= 100 mm (COL + ECU + CRI)" & bucket_code == 1, rr], 2),
  FactGlobalConfirmRR   = fmt_dec(tab10c[spec == "Daily >= 100 mm (All CHIRPS countries)" & bucket_code == 4, rr], 2),
  FactMonCubicDLLChirps = fmt_int(tab17g[spec_id == "cubic_150mm", dll_chirps_single]),
  FactMonCubicDLLEra    = fmt_int(tab17g[spec_id == "cubic_150mm", dll_era5_single]),
  FactBraRLTenCor       = fmt_sgn(tab17b[climate_country == "BRA", cor_unit_rl10], 2),
  FactIdxCoastRLTenPP   = fmt_sgn(tab12a[mode == "5-concept joint" & exp_col == "agree_days_rl10" & target_id == "c_coastal", lpm_slope_pp], 1),
  FactIdxUnaccFiftyPP   = fmt_sgn(tab12a[mode == "5-concept joint" & exp_col == "days_gt_50mm" & target_id == "c_unaccustomed", lpm_slope_pp], 1),
  FactIdxUnaccRLTenPP   = fmt_sgn(tab12a[mode == "5-concept joint" & exp_col == "agree_days_rl10" & target_id == "c_unaccustomed", lpm_slope_pp], 1),
  FactRichUCRLTenPP     = fmt_sgn(tab12b[profile_id == "grp_rich_uc" & exp_col == "agree_days_rl10", lpm_pp_all], 1),
  FactUPCRLTenPP        = fmt_sgn(tab12b[profile_id == "grp_upc" & exp_col == "agree_days_rl10", lpm_pp_all], 1),
  FactUPCPnnPP          = fmt_sgn(tab12b[profile_id == "grp_upc" & exp_col == "days_gt_p99_f20", lpm_pp_all], 2),
  FactTPUnits           = fmt_int(tp_all$n_units),
  FactTPUnitMonthsM     = fmt_dec(tp_all$n_unit_months / 1e6, 2),
  FactTPMatchPct        = fmt_dec(tp_all$matched_gs_pct, 1),
  FactTPFloodMoPct      = fmt_dec(tp_all$flood_month_pct, 2),
  FactTPEpisodes        = fmt_int(tp_all$total_episodes),
  FactTPSOneEraPP       = fmt_sgn(s1_e12$est_150mm, 2),
  FactTPSOneExColPP     = fmt_sgn(s1_eno$est_150mm, 2),
  FactTPSOneChirpsPP    = fmt_sgn(s1_c11$est_150mm, 2),
  FactTPSOneChirpsTwoPP = fmt_sgn(s1_c11$est_200mm, 2),
  FactTPSOneEraTwoPP    = fmt_sgn(s1_e12$est_200mm, 2),
  FactTPSOneChirpsF     = fmt_dec(s1_c11$wald_F_lag0_1, 0),
  FactTPSOneEraF        = fmt_dec(s1_e12$wald_F_lag0_1, 0),
  FactTPJointEraF       = fmt_dec(j_k3_unw$wald_F_era5_lag0_1, 1),
  FactTPJointChirpsF    = fmt_dec(j_k3_unw$wald_F_chirps_lag0_1, 1),
  FactTPJointEraPP      = fmt_sgn(j_k3_unw$era5_est_150mm, 2),
  FactTPJointChirpsPP   = fmt_sgn(j_k3_unw$chirps_est_150mm, 2),
  FactTPJointPopEraPP   = fmt_sgn(j_k3_pop$era5_est_150mm, 2),
  FactTPJointPopChirpsPP = fmt_sgn(j_k3_pop$chirps_est_150mm, 2),
  FactTPJointPoisEra    = fmt_sgn(j_k3_poi$era5_est_150mm, 1),
  FactTPJointPoisChirps = fmt_sgn(j_k3_poi$chirps_est_150mm, 1),
  FactTPJointExColEraF        = fmt_dec(j_k3_exc$wald_F_era5_lag0_1, 1),
  FactTPJointExColChF         = fmt_dec(j_k3_exc$wald_F_chirps_lag0_1, 1),
  FactTPChirpsUnits           = fmt_int(ov_dt[is_monthly & has_chirps, sum(n_mon_units)]),
  FactTPChirpsNObs            = fmt_int(tab18b$n_obs[1]),
  FactSixMinPlaceboP          = fmt_dec(min(tab18b$placebo_lead1_p, na.rm = TRUE), 2),
  FactSixKOneDLL              = fmt_int(tab18b[spec_id == "poly_k1", pois_delta_ll]),
  FactSixKTwoDLL              = fmt_int(tab18b[spec_id == "poly_k2", pois_delta_ll]),
  FactSixKThreeDLL            = fmt_int(tab18b[spec_id == "poly_k3_grid", pois_delta_ll]),
  FactSixKThreeAdmDLL         = fmt_int(tab18b[spec_id == "poly_k3_adm", pois_delta_ll]),
  FactSixKFourDLL             = fmt_int(tab18b[spec_id == "poly_k4", pois_delta_ll]),
  FactSixSplineDLL            = fmt_int(tab18b[spec_id == "spline_3knot", pois_delta_ll]),
  FactSixBinsDLL              = fmt_int(tab18b[spec_id == "nonparam_bins", pois_delta_ll]),
  FactSixLocHingeDLL          = fmt_int(tab18b[spec_id == "local_hinge_p99", pois_delta_ll]),
  FactSixPnnPP                = fmt_sgn(tab18b[spec_id == "days_gt_p99", lpm_est], 2),
  FactSixRLTenPP              = fmt_sgn(tab18b[spec_id == "days_gt_rl10", lpm_est], 2),
  FactSixGeHunPP              = fmt_sgn(tab18b[spec_id == "days_ge_100mm", lpm_est], 2),
  FactSixSplinePP             = fmt_sgn(tab18b[spec_id == "spline_3knot", lpm_est], 2),
  FactSixBinsPP               = fmt_sgn(tab18b[spec_id == "nonparam_bins", lpm_est], 2),
  FactSixMaxThreeBIC          = fmt_sgn(tab18b[spec_id == "k1_plus_max3d", pois_bic_gain_vs_k1], 1),
  FactSixHingeFiftyBIC        = fmt_sgn(tab18b[spec_id == "hinge_50mm", pois_bic_gain_vs_k1], 1),
  FactSixPolyThreeBIC         = fmt_sgn(tab18b[spec_id == "poly_k3_grid", pois_bic_gain_vs_k1], 1),
  FactSixSplineBIC            = fmt_sgn(tab18b[spec_id == "spline_3knot", pois_bic_gain_vs_k1], 1),
  FactSixBinsBIC              = fmt_sgn(tab18b[spec_id == "nonparam_bins", pois_bic_gain_vs_k1], 0),
  FactSixAddLocHingeDLL       = fmt_sgn(tab18c[pair_id == "grid_k3_vs_loc_p99h", pois_add_dll_over_k3], 1),
  FactSixAddLocHingeBIC       = fmt_sgn(tab18c[pair_id == "grid_k3_vs_loc_p99h", pois_add_bic_gain_over_k3], 1),
  FactSixAddMaxThreeDLL       = fmt_sgn(if ("grid_k3_vs_max3d" %in% tab18c$pair_id) tab18c[pair_id == "grid_k3_vs_max3d", pois_add_dll_over_k3] else NA_real_, 1),
  FactSixAddMaxThreeBIC       = fmt_sgn(if ("grid_k3_vs_max3d" %in% tab18c$pair_id) tab18c[pair_id == "grid_k3_vs_max3d", pois_add_bic_gain_over_k3] else NA_real_, 1),
  FactSixAddRLTenDLL          = fmt_sgn(tab18c[pair_id == "grid_k3_vs_rl10", pois_add_dll_over_k3], 1)
)

write_deck_facts(file.path(DIR_TEX, "facts_groundsource.tex"), facts)
message("All Beamer deck figures, booktabs tables, and LaTeX macros built successfully!")
