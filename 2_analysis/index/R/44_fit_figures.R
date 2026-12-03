#========================================================================================#
#' Step 4c figure: fit of each index / single variable vs the no-interaction baseline,
#' from 43_fit_compare.R (SCRATCH/step4_fit/). Same sample for every model.
#'
#'   step4_fit_<cut>.pdf        left: LR statistic 2 x (logLik - baseline), 6 df;
#'                              right: within pseudo-R2 gain over the baseline (x 10^4)
#'
#' Run on a login node (small): Rscript 2_analysis/index/R/44_fit_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IDX_LAB <- c(additive = "INDEX: additive", bundle = "INDEX: bundle", weakest = "INDEX: weakest link",
             pca_concepts = "INDEX: PCA, 5 concepts", pca_vars = "INDEX: PCA, 6 variables")
CUT_LAB <- c(all = "ranks over all units", within = "ranks within country")

fit <- list.files(file.path(SCRATCH, "step4_fit"), "\\.csv$", full.names = TRUE) |>
  map(\(f) read_csv(f, show_col_types = FALSE)) |> bind_rows()
base <- filter(fit, model == "baseline")
stopifnot(nrow(base) == 1, n_distinct(fit$n_obs) == 1)
fit <- mutate(fit, wpr2 = 1 - loglik / base$ll_fe)
base <- filter(fit, model == "baseline")
fit <- fit |> filter(model != "baseline") |>
  mutate(lr = 2 * (loglik - base$loglik), d_wpr2 = wpr2 - base$wpr2,
         label = ifelse(model %in% names(IDX_LAB), IDX_LAB[model], VARS$name[match(model, VARS$var)]))
ord <- fit |> filter(cut == "all") |> arrange(lr) |> pull(label)
fit <- mutate(fit, label = factor(label, ord))

# One file per cut (main slides: all units; appendix: within country)
# indices in the main colour, single variables lighter
TYPE_COL <- list(all = c(index = CORAL, `single variable` = "#F2A7B2"),
                 within = c(index = BLUE, `single variable` = "#A9C8FB"))
for (k in c("all", "within")) {
  fk <- filter(fit, cut == k) |> mutate(type = ifelse(grepl("^INDEX", label), "index", "single variable"))
  ord_k <- fk |> arrange(lr) |> pull(label)
  fk <- mutate(fk, label = factor(as.character(label), as.character(ord_k)))
  qa <- ggplot(fk, aes(lr, label, fill = type)) + geom_col(width = 0.7) +
    scale_fill_manual(values = TYPE_COL[[k]], name = NULL) +
    labs(x = "likelihood-ratio gain over no interaction\n2 x (logLik - baseline), 6 df", y = NULL, title = CUT_LAB[[k]]) +
    theme_deck(10) + theme(legend.position = "top", panel.grid.major.y = element_blank())
  qb <- ggplot(fk, aes(1e4 * d_wpr2, label, fill = type)) + geom_col(width = 0.7) +
    scale_fill_manual(values = TYPE_COL[[k]], guide = "none") +
    labs(x = "within pseudo-R2 gain over no interaction\n(x 10^4)", y = NULL) +
    theme_deck(10) + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
  save_pdf(qa + qb + plot_layout(widths = c(1.3, 1)), paste0("step4_fit_", k, ".pdf"), w = 10, h = 4.4)
}

message("baseline within pseudo-R2: ", base$wpr2, "; n_obs ", base$n_obs, "; units ", base$n_units)
print(select(fit, label, cut, wpr2, d_wpr2, lr) |> arrange(cut, desc(lr)), n = Inf)
