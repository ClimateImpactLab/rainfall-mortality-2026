#========================================================================================#
#' Figures for the weight selection (55_weights.R; SCRATCH/step5/weights/)
#'
#'   weights_heatmap.pdf     weights by scheme (rows) and concept (columns), with rho and fit gain;
#'                           one panel per age: equal, PCA of concepts, best additive, best CES,
#'                           ridge (CV), free OLS
#'   weights_ces.pdf         CES profile: best fit gain at each rho (vs additive), by age; labels =
#'                           share of bootstrap reps choosing that rho
#'   weights_ridge.pdf       ridge path: weights vs penalty (log scale), CV choice marked
#'
#' Run on a login node: Rscript 2_analysis/index/R/56_weights_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step5", "weights")
AGE_LV <- c("0-4", "5-64", "65+")
CON <- c("poor", "rural", "farming", "unirrigated", "hot")
rd <- function(what) map(AGE_LV, \(a) { f <- file.path(IN, paste0(a, "_", what, ".csv")); if (file.exists(f)) read_csv(f, show_col_types = FALSE) }) |> bind_rows()
cmp <- rd("compare"); ces <- rd("ces"); cboot <- rd("ces_boot"); ridge <- rd("ridge")


prof <- ces |> group_by(age, rho) |> summarise(gain = max(gain), .groups = "drop") |>
  group_by(age) |> mutate(rel = 1e4 * (gain - gain[rho == 1])) |> ungroup() |>
  left_join(cboot |> count(age, rho) |> group_by(age) |> mutate(share = n / sum(n)) |> select(-n), by = c("age", "rho")) |>
  mutate(share = replace_na(share, 0), age = factor(age, AGE_LV))
p <- ggplot(prof, aes(factor(rho), rel)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_col(aes(fill = rho == 1), width = 0.7) +
  geom_text(aes(label = scales::percent(share, 1), vjust = ifelse(rel >= 0, -0.3, 1.2)), size = 2.6, colour = INK) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = CORAL, `FALSE` = "grey60"), guide = "none") +
  labs(x = "rho:  -8 ~ weakest link,  0 = bundle (geometric mean),  1 = additive,  4 ~ strongest link",
       y = "fit gain vs additive\n(within R2, x 10^4)",
       title = "Best fit at each rho; labels: share of bootstrap reps that pick that rho") +
  theme_deck(9)
save_pdf(p, "weights_ces.pdf", w = 10, h = 3.8)

rp <- ridge |> mutate(age = factor(age, AGE_LV), concept = factor(concept, CON))
p <- ggplot(rp, aes(log10(lambda_rel), weight, colour = concept)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_hline(yintercept = 0.25, colour = "grey75", linewidth = 0.4) +
  geom_vline(data = distinct(rp, age, lambda_cv, lambda, lambda_rel) |> filter(lambda == lambda_cv),
             aes(xintercept = log10(lambda_rel)), linetype = 2, colour = INK) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~age, nrow = 1) +
  scale_colour_manual(values = c(poor = CORAL, rural = BLUE, farming = "#2E9D5B", unirrigated = "#B07AA1", hot = "#E8A33D"), name = NULL) +
  coord_cartesian(ylim = c(-0.6, 1.2)) +
  labs(x = "log10 penalty (left: free OLS; right: equal weights); dashed: chosen by ADM1-blocked CV", y = "weight") +
  theme_deck(9) + theme(legend.position = "top")
save_pdf(p, "weights_ridge.pdf", w = 10, h = 3.8)

print(prof, n = Inf)

# weights_heatmap.pdf: rows = scheme, columns = concept weight, plus rho and fit gain; one panel per
# age group. Weights sum to 1 (free OLS / ridge can be < 0).
ROW_LAB <- c(equal = "Equal weights", pca_concepts = "PCA of concepts", best_linear = "Best additive (rho = 1)",
             best_ces = "Best CES (any rho)", ridge_cv = "Ridge to equal (CV)", unconstrained_ols = "Free OLS (no constraint)")
hm <- cmp |>
  pivot_longer(all_of(CON), names_to = "col", values_to = "weight") |>
  mutate(label = sprintf("%.2f", weight))
extra <- cmp |>
  transmute(age, scheme, rho = as.character(rho), `fit gain (x 10^4)` = sprintf("%.1f", 1e4 * gain)) |>
  pivot_longer(c(rho, `fit gain (x 10^4)`), names_to = "col", values_to = "label") |>
  mutate(weight = NA_real_)
hm <- bind_rows(hm |> select(age, scheme, col, weight, label), extra) |>
  mutate(age = factor(age, AGE_LV), row = factor(ROW_LAB[scheme], rev(ROW_LAB)),
         col = factor(col, c(CON, "rho", "fit gain (x 10^4)")))
lim <- max(abs(hm$weight), na.rm = TRUE)
p <- ggplot(hm, aes(col, row)) +
  geom_tile(aes(fill = weight), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = label, colour = !is.na(weight) & abs(weight) > 0.55 * lim), size = 2.9, show.legend = FALSE) +
  facet_wrap(~age, nrow = 1) +
  scale_fill_gradientn(colours = COR_RAMP, limits = c(-lim, lim), na.value = "grey94", name = "weight") +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_deck(9) + theme(axis.text.x = element_text(angle = 40, hjust = 0), panel.grid = element_blank())
save_pdf(p, "weights_heatmap.pdf", w = 10, h = 3.9)
