#========================================================================================#
#' Step 1a-b: the drought index variables - maps and correlations
#'
#' Units: the drought reg sample (units.rds, in_sample). Maps use every unit with
#' the variable; correlations use units with all 7 (complete cases).
#' Every variable is oriented (higher rank = more vulnerable, see VARS$dir).
#'
#' Outputs (output/figures/drought_vi/):
#'   map_<var>.png                    world + Brazil, Mexico, US zooms, by percentile
#'   cor_heatmap.pdf                  Spearman, all units | within country, countries weighted equally
#'   cor_pairs.png                    scatter of ranks, the 4 most related pairs
#'   between_share.pdf                share of each variable's variance between countries
#'   rainfed_vs_cropland_irr.png      does irrigated_share double-count rainfed_share_land?
#'   tables/tab_variables.tex         concept, variable, source, direction, p10/p50/p90
#'   tables/tab_cor_*.tex, tab_between_share.tex
#'
#' Run: sbatch 2_analysis/index/01_step1.sbatch
#========================================================================================#

source("/project/cil/home_dirs/tbearpark/rainfall/rainfall-mortality-2026/2_analysis/index/_common.R")

units <- readRDS(UNITS_FILE) |> filter(in_sample)
cc <- units |> filter(if_all(all_of(VARS$var), \(x) !is.na(x)))
message("reg-sample units: ", nrow(units), "; with all 7 vars: ", nrow(cc))

# ---------------------------------------------------------------------------
# Variable table
# ---------------------------------------------------------------------------
var_tab <- VARS |>
  rowwise() |>
  mutate(
    Direction = if (dir > 0) "higher = more vulnerable" else "lower = more vulnerable",
    p10 = fmt_value(var, quantile(units[[var]], 0.1, na.rm = TRUE)),
    p50 = fmt_value(var, quantile(units[[var]], 0.5, na.rm = TRUE)),
    p90 = fmt_value(var, quantile(units[[var]], 0.9, na.rm = TRUE)),
    Missing = sum(is.na(units[[var]]))
  ) |>
  ungroup() |>
  select(Concept = concept, Variable = label, Source = source, Direction, p10, p50, p90, Missing)
write_tex(var_tab, "tab_variables.tex")
print(var_tab, width = Inf)

# ---------------------------------------------------------------------------
# 1a. Maps: oriented percentile over the reg sample, raw values on the legend
# ---------------------------------------------------------------------------
m <- read_map(units$admin_code) |>
  left_join(units |> select(admin_code, all_of(VARS$var)), by = "admin_code")

# Legend at oriented percentiles 10, 50, 90, labelled with the raw value there
for (k in seq_len(nrow(VARS))) {
  v <- VARS[k, ]
  m$fill <- pct_rank(v$dir * m[[v$var]])
  br <- c(0.1, 0.5, 0.9)
  raw_q <- quantile(m[[v$var]], if (v$dir > 0) br else 1 - br, na.rm = TRUE)
  p <- map_with_zooms(m, "fill", breaks = br, labels = fmt_value(v$var, raw_q),
                      legend = paste0(v$label, "\n(darker = more\nvulnerable)\n"))
  save_png(p, paste0("map_", v$var, ".png"))
}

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
    filter(i > j)
}
cl <- bind_rows(cor_long(C_all, "Across all units"), cor_long(C_within, "Within country")) |>
  mutate(a = factor(a, VARS$name), b = factor(b, rev(VARS$name)), cut = factor(cut, c("Across all units", "Within country")))

p <- ggplot(cl, aes(a, b, fill = rho)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", rho), colour = abs(rho) > 0.55), size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white")) +
  scale_fill_gradientn(colours = COR_RAMP, limits = c(-1, 1), name = "Spearman") +
  facet_wrap(~cut) +
  labs(x = NULL, y = NULL) +
  theme_deck(10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
save_pdf(p, "cor_heatmap.pdf", w = 10, h = 5)

write_tex(as_tibble(C_all, rownames = " "), "tab_cor_all.tex")
write_tex(as_tibble(C_within, rownames = " "), "tab_cor_within.tex")
message("\nSpearman, all units:"); print(round(C_all, 2))
message("\nSpearman, within country:"); print(round(C_within, 2))

# The 4 most related pairs (all units), scatter of oriented ranks
top_pairs <- cor_long(C_all, "all") |> arrange(desc(abs(rho))) |> slice_head(n = 4)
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
# R2 of the rank on country dummies, by country group (EU one group) and by iso
between <- map(VARS$var, \(v) {
  r <- R_all[[v]]
  tibble(var = v,
         `Country group (EU = 1)` = summary(lm(r ~ factor(cc$country_group)))$r.squared,
         `Country (iso)` = summary(lm(r ~ factor(cc$iso)))$r.squared)
}) |> bind_rows() |>
  left_join(select(VARS, var, name), by = "var")
write_tex(select(between, Variable = name, `Country group (EU = 1)`, `Country (iso)`), "tab_between_share.tex")
print(between)

p <- between |>
  pivot_longer(c(`Country group (EU = 1)`, `Country (iso)`), names_to = "by", values_to = "share") |>
  mutate(name = factor(name, rev(VARS$name)),
         by = factor(by, c("Country group (EU = 1)", "Country (iso)"))) |>
  ggplot(aes(share, name, fill = by)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = scales::percent(share, 1)), position = position_dodge(width = 0.75),
            hjust = -0.15, size = 3, colour = INK) +
  scale_fill_manual(values = c(`Country group (EU = 1)` = BLUE, `Country (iso)` = "#9DBFF7"), name = NULL) +
  scale_x_continuous(labels = scales::label_percent(), limits = c(0, 1.05), breaks = c(0, .25, .5, .75, 1)) +
  labs(x = "share of the variance of the rank that is between countries", y = NULL) +
  theme_deck(10) +
  theme(legend.position = "top", panel.grid.major.y = element_blank())
save_pdf(p, "between_share.pdf", w = 8, h = 4.5)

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
message("done")
