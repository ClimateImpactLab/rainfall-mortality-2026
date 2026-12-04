#========================================================================================#
#' Step 5, model 0 figure, from 51_model0.R (SCRATCH/step5/ols/full.csv)
#'
#'   step5_ols_weights.pdf    gamma per concept and age (% per 1 SD drier year, from the least to
#'                            the most vulnerable unit = gamma x 1), 95% CI
#'
#' Run on a login node (small): Rscript 2_analysis/index/R/52_model0_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step5", "ols")
AGE_LV <- c("0-4", "5-64", "65+")
C4 <- unique(VARS$concept[VARS$var %in% STEP4_VARS])
CONCEPT_LAB <- setNames(C4, tolower(C4))   # the step-4 concepts

full <- read_csv(file.path(IN, "full.csv"), show_col_types = FALSE, col_types = cols(agegroup = "c"))

# Weights (full sample, the step-4 concepts), HEADLINE summary
if (!"summary" %in% names(full)) full$summary <- HEADLINE
w <- full |> filter(spec == "full", term %in% names(CONCEPT_LAB), summary == HEADLINE) |>
  mutate(concept = factor(CONCEPT_LAB[term], CONCEPT_LAB), age = factor(age, AGE_LV))
p <- ggplot(w, aes(est_pct, concept)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(xmin = est_pct - 1.96 * se_pct, xmax = est_pct + 1.96 * se_pct), colour = CORAL, size = 0.35) +
  facet_wrap(~age, nrow = 1, scales = "free_x") +
  labs(x = paste0("gamma: extra ", HAZARD_NAME, " effect, least -> most vulnerable on this concept\n(% change in deaths ", EFFECT_SHORT, ", ", COMB_LAB, ", 95% CI; others held fixed)"),
       y = NULL) +
  theme_deck(10) + theme(panel.grid.major.y = element_blank())
save_pdf(p, "step5_ols_weights.pdf", w = 10, h = 3.8)

print(select(w, age, concept, est_pct, se_pct), n = Inf)
print(filter(full, term %in% c("median_effect", "wr2")) |> select(spec, age, term, summary, est, est_pct), n = Inf)
