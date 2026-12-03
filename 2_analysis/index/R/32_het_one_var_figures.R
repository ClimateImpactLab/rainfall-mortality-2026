#========================================================================================#
#' Step 3 figures and tables, from 31_het_by_rank.R's outputs (SCRATCH/step3/)
#' All on the avg window (average of t and t-1, % change in deaths per 1 SD drier year).
#' One file per cut: "all" (main slides) and "within" (appendix).
#'
#'   step3_slopes_<cut>.pdf        linear slope (least -> most vulnerable unit) by variable and age
#'   step3_bins_<var>_<cut>.pdf    effect by bin of the variable's rank (rows: fifths, tenths),
#'                                 each bin at its units' mean rank (tied ranks share one bin),
#'                                 with the linear fit
#'
#' Run on a login node (small): Rscript 2_analysis/index/R/32_het_one_var_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step3")
CUT_LAB <- c(all = "ranks over all units", within = "ranks within country")
CUT_COL <- c(all = CORAL, within = BLUE)
BIN_LAB <- c(bins5 = "fifths", bins10 = "tenths")

res <- list.files(IN, "\\.csv$", full.names = TRUE) |>
  map(\(f) read_csv(f, show_col_types = FALSE, col_types = cols(agegroup = "c", term = "c"))) |>
  bind_rows() |>
  filter(window == "avg") |>
  left_join(select(VARS, var, name), by = "var") |>
  mutate(age = factor(age, c("0-4", "5-64", "65+")), name = factor(name, rev(VARS$name)))
message("files: ", length(list.files(IN, "\\.csv$")))

# ---------------------------------------------------------------------------
# Linear slopes, one figure per cut
# ---------------------------------------------------------------------------
sl <- filter(res, spec == "linear", term == "slope")
for (k in names(CUT_LAB)) {
  p <- ggplot(filter(sl, cut == k), aes(est, name)) +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), colour = CUT_COL[[k]],
                    size = 0.3, linewidth = 0.7) +
    facet_wrap(~age, nrow = 1, scales = "free_x") +
    labs(title = CUT_LAB[[k]],
         x = "slope: change in the drought effect from the least to the most vulnerable unit\n(% change in deaths per 1 SD drier year, average of t and t-1, 95% CI)",
         y = NULL) +
    theme_deck(10) + theme(panel.grid.major.y = element_blank())
  save_pdf(p, paste0("step3_slopes_", k, ".pdf"), w = 10, h = 4.6)
}


# ---------------------------------------------------------------------------
# Bins, one figure per variable and cut: rows = fifths / tenths, columns = age
# ---------------------------------------------------------------------------
lin <- res |> filter(spec == "linear") |>
  select(var, cut, age, term, est) |>
  pivot_wider(names_from = term, values_from = est)
nbins <- list()
for (v in VARS$var) for (k in names(CUT_LAB)) {
  b <- res |> filter(var == v, cut == k, spec %in% names(BIN_LAB)) |>
    mutate(spec = factor(BIN_LAB[spec], BIN_LAB))
  if (!nrow(b)) next
  nbins[[length(nbins) + 1]] <- b |> distinct(var, cut, spec, term, bin_units) |> count(var, cut, spec, name = "n_bins")
  ln <- lin |> filter(var == v, cut == k) |>
    crossing(x = c(0, 1), spec = factor(BIN_LAB, BIN_LAB)) |> mutate(est = median + slope * (x - 0.5))
  p <- ggplot(b, aes(bin_r, est)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_line(data = ln, aes(x, est), colour = INK, linetype = 2, linewidth = 0.6) +
    geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = CUT_COL[[k]],
                    size = 0.25, linewidth = 0.6) +
    facet_grid(spec ~ age) +
    scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    labs(title = paste0(VARS$name[VARS$var == v], " (", CUT_LAB[[k]], ")"),
         x = "rank (higher = more vulnerable); each bin at its units' mean rank",
         y = "% change in deaths per\n1 SD drier year (95% CI)") +
    theme_deck(10)
  save_pdf(p, paste0("step3_bins_", v, "_", k, ".pdf"), w = 10, h = 5)
}
message("\nbins per figure (fewer than 5 / 10 = tied ranks merged):")
print(bind_rows(nbins) |> pivot_wider(names_from = spec, values_from = n_bins), n = Inf)
print(select(sl, name, age, cut, est, se, p) |> arrange(name, age, cut), n = Inf)
