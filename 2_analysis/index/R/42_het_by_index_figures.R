#========================================================================================#
#' Step 4 figures: does an index sort the hazard's effect better than single variables?
#' Combined window (LAG_COMBINE) and the HEADLINE summary of the treatment.
#' All ranks run 0-1, so slopes are comparable across indices and variables.
#' One file per cut: "all" (main slides) and "within" (appendix).
#'
#'   step4_slopes_<cut>.pdf          slope: 5 indices vs the variables they are built from
#'   step4_bins<5|10>_<cut>.pdf      effect by fifth / tenth of each index (rows), with the linear fit
#'
#' Run on a login node (small): Rscript 2_analysis/index/R/42_het_by_index_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
CUT_LAB <- c(all = "ranks over all units", within = "ranks within country")
CUT_COL <- c(all = CORAL, within = BLUE)

read_dir <- function(d) list.files(file.path(SCRATCH, d), "\\.csv$", full.names = TRUE) |>
  map(\(f) read_csv(f, show_col_types = FALSE, col_types = cols(agegroup = "c", term = "c"))) |> bind_rows()
idx <- read_dir("step4") |> headline() |> mutate(label = IDX_LAB[var])
one <- read_dir("step3") |> headline() |> filter(var %in% STEP4_VARS) |>
  left_join(select(VARS, var, name), by = "var") |> mutate(label = name) |> select(-name)
LEVELS <- c(IDX_LAB, VARS$name[match(STEP4_VARS, VARS$var)])
both <- bind_rows(idx, one) |>
  mutate(age = factor(age, c("0-4", "5-64", "65+")), label = factor(label, rev(LEVELS)))

# Slopes: indices vs their ingredients, one figure per cut
sl <- filter(both, spec == "linear", term == "slope") |>
  mutate(type = ifelse(grepl("^INDEX", label), "index", "single variable"))
TYPE_COL <- list(all = c(index = CORAL, `single variable` = "#F2A7B2"),
                 within = c(index = BLUE, `single variable` = "#A9C8FB"))
for (k in names(CUT_LAB)) {
  p <- ggplot(filter(sl, cut == k), aes(est, label, colour = type)) +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_hline(yintercept = length(STEP4_VARS) + 0.5, colour = "grey70", linewidth = 0.3, linetype = 3) +
    geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), size = 0.3, linewidth = 0.7) +
    scale_colour_manual(values = TYPE_COL[[k]], name = NULL) +
    facet_wrap(~age, nrow = 1, scales = "free_x") +
    labs(title = CUT_LAB[[k]],
         x = SLOPE_XLAB,
         y = NULL) +
    theme_deck(10) + theme(panel.grid.major.y = element_blank(), legend.position = "top")
  save_pdf(p, paste0("step4_slopes_", k, ".pdf"), w = 10, h = 4.6)
}


# Bins: one figure per cut and bin count; rows = index, columns = age
lin <- idx |> filter(spec == "linear") |> select(var, cut, age, term, est) |>
  pivot_wider(names_from = term, values_from = est)
for (k in names(CUT_LAB)) for (s in BIN_SPECS) {
  b <- idx |> filter(cut == k, spec == s) |>
    mutate(age = factor(age, c("0-4", "5-64", "65+")), label = factor(IDX_LAB[var], IDX_LAB))
  ln <- lin |> filter(cut == k) |> crossing(x = c(0, 1)) |>
    mutate(est = median + slope * (x - 0.5), age = factor(age, c("0-4", "5-64", "65+")),
           label = factor(IDX_LAB[var], IDX_LAB))
  p <- ggplot(b, aes(bin_r, est)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_line(data = ln, aes(x, est), colour = INK, linetype = 2, linewidth = 0.6) +
    geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = CUT_COL[[k]],
                    size = 0.25, linewidth = 0.6) +
    facet_grid(label ~ age, scales = "free_y") +
    scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    labs(title = paste0(ifelse(s == "bins5", "Fifths", "Tenths"), " of the index (", CUT_LAB[[k]], ")"),
         x = "index rank (higher = more vulnerable); each bin at its units' mean rank",
         y = paste0("% change in deaths ", EFFECT_SHORT, " (95% CI)")) +
    theme_deck(10) + theme(strip.text.y = element_text(size = 8))
  save_pdf(p, paste0("step4_", s, "_", k, ".pdf"), w = 10, h = 7)
  message(k, " ", s, ": bins per index ", paste(table(distinct(b, var, term)$var), collapse = ", "))
}
print(select(sl, label, age, cut, est, se, p) |> arrange(age, cut, label), n = Inf)
