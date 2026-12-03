#========================================================================================#
#' Step 1a-b: the hazard's index variables (VI_HAZARD) - maps and correlations
#'
#' Units: the reg sample (units.rds, in_sample). Maps use every unit with
#' the variable; correlations use units with all of them (complete cases). Variables: VARS (hazard config).
#' Every variable is oriented (higher rank = more vulnerable, see VARS$dir).
#'
#' Outputs (output/figures/<hazard>_vi/):
#'   map_variables.png                every variable's rank on one faceted world map
#'   cor_heatmap_all.pdf, cor_heatmap_within.pdf   Spearman (upper triangle), all units | within
#'                                    country; countries weighted equally
#'   cor_pairs.png                    scatter of ranks, the 4 most related pairs
#'   between_share.pdf                share of each variable's variance between countries (EU = 1)
#'   rainfed_vs_cropland_irr.png      (drought) does irrigated_share double-count rainfed_share_land?
#'   tables/tab_variables.tex         concept, variable, source, direction, p10/p50/p90
#'
#' Run: sbatch 2_analysis/index/slurm/1_variables_and_indices.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")

units <- readRDS(UNITS_FILE) |> filter(in_sample)
cc <- units |> filter(if_all(all_of(VARS$var), \(x) !is.na(x)))
message("reg-sample units: ", nrow(units), "; with all ", nrow(VARS), " vars: ", nrow(cc))

# ---------------------------------------------------------------------------
# Variable table
# ---------------------------------------------------------------------------
var_tab <- VARS |>
  rowwise() |>
  mutate(
    `Vulnerable if` = if (dir > 0) "higher" else "lower",
    p10 = fmt_value(var, quantile(units[[var]], 0.1, na.rm = TRUE)),
    p50 = fmt_value(var, quantile(units[[var]], 0.5, na.rm = TRUE)),
    p90 = fmt_value(var, quantile(units[[var]], 0.9, na.rm = TRUE)),
    Missing = sum(is.na(units[[var]]))
  ) |>
  ungroup() |>
  select(Concept = concept, Variable = label, Source = source, `Vulnerable if`, p10, p50, p90, Missing)
write_tex(var_tab, "tab_variables.tex")
print(var_tab, width = Inf)

# ---------------------------------------------------------------------------
# 1a. Maps: oriented percentile over the reg sample, raw values on the legend
# ---------------------------------------------------------------------------
m <- read_map(units$admin_code) |>
  left_join(units |> select(admin_code, all_of(VARS$var)), by = "admin_code")

# All variables on one figure, global map only, one shared colour scale (signed rank).
# Each panel title gives the raw value at the least (p10) and most (p90) vulnerable end.
panels <- map(seq_len(nrow(VARS)), \(k) {
  v <- VARS[k, ]
  m$fill <- pct_rank(v$dir * m[[v$var]])
  raw_q <- quantile(m[[v$var]], if (v$dir > 0) c(0.1, 0.9) else c(0.9, 0.1), na.rm = TRUE)
  map_panel(m, "fill", title = paste0(v$name, "\n", fmt_value(v$var, raw_q[1]), " -> ", fmt_value(v$var, raw_q[2])),
            breaks = c(0.1, 0.5, 0.9), labels = c("p10", "p50", "p90"),
            legend = "rank\n(darker = more\nvulnerable)")
})
p <- wrap_plots(panels, ncol = 4) + plot_layout(guides = "collect")
save_png(p, "map_variables.png", w = 12, h = 5.4)

# ---------------------------------------------------------------------------
# 1b. Correlations (oriented ranks), countries weighted equally
# ---------------------------------------------------------------------------
w <- country_weights(cc$country_group)
R_all <- cc |> transmute(across(all_of(VARS$var), \(x) pct_rank(VARS$dir[VARS$var == cur_column()] * x)))
R_within <- cc |>
  group_by(country_group) |>
  mutate(across(all_of(VARS$var), \(x) pct_rank(VARS$dir[VARS$var == cur_column()] * x))) |>
  ungroup() |>
  select(all_of(VARS$var))

C_all <- wcor(R_all, w)
C_within <- wcor(R_within, w)
dimnames(C_all) <- dimnames(C_within) <- list(VARS$name, VARS$name)

cor_long <- function(C, cut) {
  as.data.frame(as.table(C)) |>
    setNames(c("a", "b", "rho")) |>
    mutate(i = match(a, VARS$name), j = match(b, VARS$name), cut = cut) |>
    filter(i >= j) |>  # upper triangle incl. the diagonal (Tom): no repeats, every variable gets a row
    mutate(rho = ifelse(i == j, NA, rho))
}
cl <- bind_rows(cor_long(C_all, "Across all units"), cor_long(C_within, "Within country")) |>
  mutate(a = factor(a, VARS$name), b = factor(b, rev(VARS$name)), cut = factor(cut, c("Across all units", "Within country")))

p <- ggplot(cl, aes(a, b, fill = rho)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = ifelse(is.na(rho), "", sprintf("%.2f", rho)), colour = !is.na(rho) & abs(rho) > 0.55),
            size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white")) +
  scale_fill_gradientn(colours = COR_RAMP, limits = c(-1, 1), name = "Spearman", na.value = "grey92") +
  facet_wrap(~cut) +
  labs(x = NULL, y = NULL) +
  theme_deck(10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
# One file per cut (main slides: all units; appendix: within country)
for (k in levels(cl$cut)) {
  save_pdf(p %+% filter(cl, cut == k) + facet_null() + labs(title = k),
           paste0("cor_heatmap_", ifelse(grepl("^Within", k), "within", "all"), ".pdf"), w = 7, h = 5)
}

message("\nSpearman, all units:"); print(round(C_all, 2))
message("\nSpearman, within country:"); print(round(C_within, 2))

# The 4 most related pairs (all units), scatter of oriented ranks
top_pairs <- cor_long(C_all, "all") |> filter(i > j) |> arrange(desc(abs(rho))) |> slice_head(n = 4)
pair_data <- pmap(top_pairs, \(a, b, rho, i, j, ...) {
  tibble(x = R_all[[VARS$var[j]]], y = R_all[[VARS$var[i]]],
         pair = sprintf("y: %s\nx: %s\nrho = %.2f", VARS$name[i], VARS$name[j], rho))
}) |> bind_rows() |> mutate(pair = factor(pair, unique(pair)))
# Binned counts (16k points overplot); ties at 0 show as lines (urban share, irrigated share)
p <- ggplot(pair_data, aes(x, y)) +
  geom_bin_2d(bins = 40) +
  scale_fill_gradient(low = "#E6ECF7", high = INK, trans = "log10", name = "units") +
  geom_smooth(method = "loess", se = FALSE, colour = CORAL, linewidth = 0.9, span = 0.5) +
  facet_wrap(~pair, nrow = 1) +
  scale_x_continuous(labels = scales::label_percent(), breaks = c(0, .5, 1)) +
  scale_y_continuous(labels = scales::label_percent(), breaks = c(0, .5, 1)) +
  labs(x = "rank of x (higher = more vulnerable)", y = "rank of y") +
  coord_equal() +
  theme_deck(10) +
  theme(strip.text = element_text(hjust = 0, size = 9), panel.grid = element_blank())
save_png(p, "cor_pairs.png", w = 11, h = 3.9)

# Share of each variable's variance (its rank over all units) that is between countries:
# R2 of the rank on country-group dummies (EU one group)
between <- map(VARS$var, \(v) {
  tibble(var = v, share = summary(lm(R_all[[v]] ~ factor(cc$country_group)))$r.squared)
}) |> bind_rows() |>
  left_join(select(VARS, var, name), by = "var")
print(between)

p <- between |>
  mutate(name = factor(name, rev(VARS$name))) |>
  ggplot(aes(share, name)) +
  geom_col(width = 0.7, fill = BLUE) +
  geom_text(aes(label = scales::percent(share, 1)), hjust = -0.15, size = 3, colour = INK) +
  scale_x_continuous(labels = scales::label_percent(), limits = c(0, 1.05), breaks = c(0, .25, .5, .75, 1)) +
  labs(x = "share of the variance of the rank that is between countries (EU = one country)", y = NULL) +
  theme_deck(10) +
  theme(panel.grid.major.y = element_blank())
save_pdf(p, "between_share.pdf", w = 8, h = 4.5)

# Drought-only checks: does irrigated_share double-count rainfed_share_land? Is CV tied to dryness?
if (HAZARD == "drought") {
  # ---------------------------------------------------------------------------
  # Open question: does irrigated_share double-count rainfed_share_land?
  # If rainfed ~ cropland x (1 - irrigated), the farming and unirrigated concepts overlap
  # ---------------------------------------------------------------------------
  dc <- cc |> mutate(implied = cropland_share * (1 - irrigated_share))
  rho_dc <- cor(dc$implied, dc$rainfed_share_land, method = "spearman")
  r2_dc <- cor(dc$implied, dc$rainfed_share_land)^2
  message(sprintf("\nrainfed_share_land vs cropland x (1 - irrigated): Spearman %.2f, R2 (levels) %.2f", rho_dc, r2_dc))
  p <- ggplot(dc, aes(100 * implied, 100 * rainfed_share_land)) +
    geom_bin_2d(binwidth = c(2.5, 2.5)) +
    scale_fill_gradient(low = "#E6ECF7", high = INK, trans = "log10", name = "units") +
    geom_abline(colour = CORAL, linetype = 2) +
    coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
    labs(x = "cropland share x (1 - irrigated share), % of land (EarthStat, HID)",
         y = "rainfed cropland, % of land (SPAM)",
         title = sprintf("Spearman %.2f, R² %.2f", rho_dc, r2_dc)) +
    theme_deck(10)
  save_png(p, "rainfed_vs_cropland_irr.png", w = 6, h = 5)

  # The CV sign: do erratic places also tend to be dry?
  message(sprintf("Spearman(raw CV, raw rainfall): %.2f",
                  cor(cc$baseline_prcp_cv, cc$baseline_prcp_mm, method = "spearman")))
}
message("done")
