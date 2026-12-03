#========================================================================================#
#' Ad hoc: Model 0 concept slopes, cubic (pipeline, SCRATCH/step5/ols/full.csv) and quadratic
#' (model0_quad.R, SCRATCH/step5/ols_quad/full.csv) overlaid; same layout as step5_ols_weights.pdf.
#'
#'   step5_ols_weights_quad.pdf   gamma per concept and age, one 50-mm day, t + t-1, 95% CI
#' Run on a login node: VI_HAZARD=precip Rscript adhoc/precip_urban/model0_quad_figure.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
C4 <- unique(VARS$concept[VARS$var %in% STEP4_VARS])
CONCEPT_LAB <- setNames(C4, tolower(C4))
FORMS <- c(ols = "cubic", ols_quad = "quadratic")

full <- map(names(FORMS), \(f) read_csv(file.path(SCRATCH, "step5", f, "full.csv"), show_col_types = FALSE,
                                        col_types = cols(agegroup = "c")) |> mutate(form = FORMS[[f]])) |>
  bind_rows()
w <- full |> filter(spec == "full", term %in% names(CONCEPT_LAB), summary == HEADLINE) |>
  mutate(concept = factor(CONCEPT_LAB[term], rev(CONCEPT_LAB)), age = factor(age, AGES), form = factor(form, FORMS))
p <- ggplot(w, aes(est_pct, concept, colour = form)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(xmin = est_pct - 1.96 * se_pct, xmax = est_pct + 1.96 * se_pct),
                  position = position_dodge(width = -0.5), size = 0.35) +
  facet_wrap(~age, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c(cubic = CORAL, quadratic = BLUE), name = "rain polynomial:") +
  labs(x = paste0("gamma: extra ", HAZARD_NAME, " effect, least -> most vulnerable on this concept\n(% change in deaths ",
                  EFFECT_SHORT, ", ", COMB_LAB, ", 95% CI; others held fixed)"),
       y = NULL) +
  theme_deck(10) + theme(panel.grid.major.y = element_blank(), legend.position = "top")
save_pdf(p, "step5_ols_weights_quad.pdf", w = 10, h = 4.2)

w |> mutate(e = sprintf("%.2f (%.2f)", est_pct, se_pct)) |> select(age, concept, form, e) |>
  pivot_wider(names_from = form, values_from = e) |> arrange(age, desc(concept)) |> print(n = Inf)
full |> filter(term %in% c("median_effect", "wr2"), is.na(summary) | summary == HEADLINE) |>
  mutate(e = ifelse(term == "wr2", sprintf("%.5f", est), sprintf("%.2f (%.2f)", est_pct, se_pct))) |>
  select(spec, age, term, form, e) |> pivot_wider(names_from = form, values_from = e) |> print(n = Inf)
