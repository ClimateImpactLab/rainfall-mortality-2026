#========================================================================================#
#' Step 5, Model L figures, from 57_lasso.R (SCRATCH/step5/lasso/)
#'
#'   lasso_cv.pdf               CV error vs penalty, relative to no interaction (% change), by age and
#'                              spec; dots at lambda.min and lambda.1se, labelled with # terms kept
#'   lasso_terms_pairwise.pdf   post-LASSO coefficients of the terms kept at lambda.1se (lambda.min
#'                              if 1se keeps none), % per 1 SD drier year, naive 95% CI, by age
#'   map_lasso_pairwise.png     learned index S_ai by age (quintiles within age)
#'   tables/tab_lasso_fit.tex   terms kept and within R2 by spec, age, rule
#'
#' Run on a login node: Rscript 2_analysis/index/R/58_lasso_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step5", "lasso")
AGE_LV <- c("0-4", "5-64", "65+")
SPECS <- intersect(c("pairwise", "cubic"), sub("_fit.csv$", "", list.files(IN, "_fit.csv$")))
rd <- function(spec, what) read_csv(file.path(IN, paste0(spec, "_", what, ".csv")), show_col_types = FALSE) |> mutate(spec = spec)

# CV curves relative to the no-interaction end of the path (largest lambda: no terms)
cv <- map(SPECS, rd, what = "cv") |> bind_rows() |>
  group_by(spec, age) |>
  mutate(rel = 100 * (cvm / cvm[which.max(lambda)] - 1), rel_sd = 100 * cvsd / cvm[which.max(lambda)]) |> ungroup() |>
  mutate(age = factor(age, AGE_LV), spec = factor(spec, c("pairwise", "cubic")))
marks <- cv |> group_by(spec, age) |>
  summarise(bind_rows(tibble(rule = "min", lambda = lambda_min[1]), tibble(rule = "1se", lambda = lambda_1se[1])), .groups = "drop") |>
  left_join(cv |> select(spec, age, lambda, rel, nzero), by = c("spec", "age", "lambda"))
p <- ggplot(cv, aes(log(lambda), rel, colour = spec)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.7) +
  geom_point(data = marks, aes(shape = rule), size = 2.2) +
  geom_text(data = marks, aes(label = nzero), vjust = -0.9, size = 2.8, show.legend = FALSE) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c(pairwise = CORAL, cubic = BLUE), name = NULL) +
  scale_shape_manual(values = c(min = 16, `1se` = 1), name = "penalty") +
  labs(x = "log(lambda): smaller = more terms", y = "CV error vs no interaction (%)\n(below 0 = heterogeneity helps out of fold)") +
  theme_deck(10) + theme(legend.position = "top")
save_pdf(p, "lasso_cv.pdf", w = 10, h = 4)

# Fit table
fit <- map(SPECS, rd, what = "fit") |> bind_rows()
base <- fit |> filter(rule == "none") |> select(spec, age, wr2_base = wr2)
tab <- fit |> filter(rule != "none") |> left_join(base, by = c("spec", "age")) |>
  transmute(Spec = spec, Age = age, Penalty = rule, Terms = n_terms,
            `Within R2` = sprintf("%.5f", wr2), `Gain over none (x 10^4)` = sprintf("%.2f", 1e4 * (wr2 - wr2_base)))
write_tex(tab, "tab_lasso_fit.tex")
print(tab, n = Inf)

# Terms kept, post-LASSO coefficients
sel <- map(SPECS, \(s) { f <- file.path(IN, paste0(s, "_selected.csv")); if (file.exists(f) && file.size(f) > 5) rd(s, "selected") }) |> bind_rows()
for (s in "pairwise") {
  d <- filter(sel, spec == s)
  # per age: lambda.1se if it kept anything, else lambda.min
  d <- d |> group_by(age) |> filter(rule == ifelse(any(rule == "lambda.1se"), "lambda.1se", "lambda.min")) |> ungroup() |>
    mutate(age = factor(age, AGE_LV), label = paste0(term, ifelse(rule == "lambda.min", " (min)", "")))
  if (!nrow(d)) next
  p <- ggplot(d, aes(post_pct, tidytext_reorder <- reorder(label, post_pct))) +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(xmin = post_pct - 1.96 * post_se_pct, xmax = post_pct + 1.96 * post_se_pct), colour = CORAL, size = 0.3) +
    facet_wrap(~age, nrow = 1, scales = "free") +
    labs(x = "post-LASSO coefficient: shift in the drought effect per unit of the term\n(% per 1 SD drier year; terms use ranks centred at 1/2; naive 95% CI)",
         y = NULL, title = paste0("Terms kept (", s, "; lambda.1se, or lambda.min where 1se keeps none)")) +
    theme_deck(9) + theme(panel.grid.major.y = element_blank())
  save_pdf(p, paste0("lasso_terms_", s, ".pdf"), w = 10, h = 4.6)
}
print(sel |> select(spec, age, rule, term, post_pct, post_se_pct) |> arrange(spec, age, rule, desc(abs(post_pct))), n = 200)

# Maps of the learned index, quintiles within age (rule as above)
S <- map(SPECS, \(s) { f <- file.path(IN, paste0(s, "_S.csv")); if (file.exists(f) && file.size(f) > 5) rd(s, "S") }) |> bind_rows()
if (nrow(S)) {
  m <- read_map(unique(S$admin_code))
  Q_LAB <- c("Q1 (smallest)", "Q2", "Q3", "Q4", "Q5 (largest)")
  for (s in "pairwise") {
    Ss <- filter(S, spec == s) |> group_by(age) |>
      filter(rule == ifelse(any(rule == "lambda.1se"), "lambda.1se", "lambda.min")) |>
      mutate(q = factor(Q_LAB[pmin(ceiling(5 * rank(S, ties.method = "first") / n()), 5)], Q_LAB)) |> ungroup()
    panels <- map(AGE_LV, \(a) {
      sa <- filter(Ss, age == a)
      if (!nrow(sa)) return(plot_spacer())
      map_panel_bins(left_join(m, sa, by = "admin_code"), "q", title = paste0(a, " (", sa$rule[1], ")"),
                     legend = "learned extra\ndrought effect")
    })
    save_png(wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect"), paste0("map_lasso_", s, ".png"), w = 12, h = 3.4)
  }
}
