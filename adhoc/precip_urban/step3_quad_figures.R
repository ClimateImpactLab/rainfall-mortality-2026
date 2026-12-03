#========================================================================================#
#' Ad hoc: step 3 figures with the cubic (pipeline, SCRATCH/step3/) and quadratic
#' (step3_quad.R, SCRATCH/step3_quad/) rain polynomial overlaid. Same layout as
#' 2_analysis/index/R/32_het_one_var_figures.R; HEADLINE summary (one 50-mm day), t + t-1.
#'
#'   step3_slopes_<cut>_quad.pdf       linear slope by variable and age, cubic vs quadratic
#'   step3_bins_<var>_<cut>_quad.pdf   effect by fifth of the rank, cubic vs quadratic, with the
#'                                     linear fits (dashed)
#' Run on a login node: VI_HAZARD=precip Rscript adhoc/precip_urban/step3_quad_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
FORMS <- c(step3 = "cubic", step3_quad = "quadratic")
FCOL <- c(cubic = CORAL, quadratic = BLUE)
CUT_LAB <- c(all = "ranks over all units", within = "ranks within country")

res <- map(names(FORMS), \(d) {
  list.files(file.path(SCRATCH, d), "\\.csv$", full.names = TRUE) |>
    map(\(f) read_csv(f, show_col_types = FALSE, col_types = cols(agegroup = "c", term = "c"))) |>
    bind_rows() |> mutate(form = FORMS[[d]])
}) |>
  bind_rows() |>
  headline() |>
  left_join(select(VARS, var, name), by = "var") |>
  mutate(age = factor(age, AGES), name = factor(name, rev(VARS$name)), form = factor(form, FORMS))
message("rows by form: ", paste(names(table(res$form)), table(res$form), collapse = ", "))

# --- linear slopes
sl <- filter(res, spec == "linear", term == "slope")
for (k in names(CUT_LAB)) {
  p <- ggplot(filter(sl, cut == k), aes(est, name, colour = form)) +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se),
                    position = position_dodge(width = -0.55), size = 0.25, linewidth = 0.6) +
    facet_wrap(~age, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = FCOL, name = "rain polynomial:") +
    labs(title = CUT_LAB[[k]], x = SLOPE_XLAB, y = NULL) +
    theme_deck(10) + theme(panel.grid.major.y = element_blank(), legend.position = "top")
  save_pdf(p, paste0("step3_slopes_", k, "_quad.pdf"), w = 10, h = 4.8)
}

# --- fifths, with the linear fits
lin <- res |> filter(spec == "linear") |> select(var, cut, age, form, term, est) |>
  pivot_wider(names_from = term, values_from = est)
for (v in VARS$var) for (k in names(CUT_LAB)) {
  b <- res |> filter(var == v, cut == k, spec == "bins5") |>
    mutate(x = bin_r + ifelse(form == "cubic", -0.015, 0.015))
  if (!nrow(b)) next
  ln <- lin |> filter(var == v, cut == k) |> crossing(x = c(0, 1)) |> mutate(est = median + slope * (x - 0.5))
  p <- ggplot(b, aes(x, est, colour = form)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_line(data = ln, aes(x, est, colour = form), linetype = 2, linewidth = 0.5) +
    geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), size = 0.25, linewidth = 0.6) +
    facet_wrap(~age, nrow = 1) +
    scale_colour_manual(values = FCOL, name = "rain polynomial:") +
    scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1), limits = c(-0.03, 1.03)) +
    labs(title = paste0(VARS$name[VARS$var == v], " (", CUT_LAB[[k]], "), fifths"),
         x = "rank (higher = more vulnerable); each bin at its units' mean rank",
         y = paste0("% change in deaths\n", EFFECT_SHORT, " (95% CI)")) +
    theme_deck(10) + theme(legend.position = "top")
  save_pdf(p, paste0("step3_bins_", v, "_", k, "_quad.pdf"), w = 10, h = 3.8)
}

sl |> mutate(e = sprintf("%.2f (%.2f)%s", est, se, ifelse(p < 0.05, "*", ""))) |>
  select(cut, name, age, form, e) |> pivot_wider(names_from = form, values_from = e) |>
  arrange(cut, age, desc(name)) |> print(n = Inf)
