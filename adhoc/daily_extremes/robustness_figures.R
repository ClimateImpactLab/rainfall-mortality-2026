#========================================================================================#
#' Ad hoc: robustness of the step-3 slopes and the Model 0 concept slopes (precip_rel deck)
#'
#' Inputs: SCRATCH/diag_urban/<spec>__<var>.csv (adhoc/precip_urban/diag_urban.R, one variable's
#'         rank at a time, as step 3 linear, all units) and SCRATCH/step5/ols_variants/<variant>.csv
#'         (adhoc/daily_extremes/model0_variants.R)
#'   robust_step3_loo.pdf    step-3 slopes: all units vs leaving one country (or Europe) out
#'   robust_step3_specs.pdf  step-3 slopes: weights, annual rain total x rank, unit-specific trends
#'   robust_model0_loo.pdf   Model 0 concept slopes: leave one out
#'   robust_model0_specs.pdf Model 0 concept slopes: unweighted, + annual total, unit-specific trends
#' All: one extra locally extreme day, t + t-1, 95% CI.
#' Run on a login node: VI_HAZARD=precip_rel Rscript adhoc/daily_extremes/robustness_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")

LOO <- c(base = "all units", drop_USA = "without USA", drop_BRA = "without Brazil", drop_JPN = "without Japan",
         drop_PHL = "without Philippines", drop_MEX = "without Mexico", drop_COL_ECU = "without COL, ECU",
         drop_THA = "without Thailand", drop_ITA = "without Italy", drop_CHN = "without China",
         drop_EUROPE = "without Europe (35 countries)")
LOO_COL <- setNames(c(CORAL, BLUE, "#7BAE5A", "#E0A030", INK, rep("grey60", 5), "#9B6FC0"), LOO)
SPECS3 <- c(base = "Poisson (main)", pois_unitw = "Poisson, units weighted equally", ols_popw = "OLS rate, pop-weighted",
            ols_unw = "OLS rate, unweighted", plus_total_r = "+ annual rain total x rank",
            unit_trend = "unit-specific linear trends")
SPECS0 <- c(base = "OLS, pop-weighted (main)", ols_unw = "OLS, unweighted", plus_total = "+ annual rain total",
            unit_trend = "unit-specific linear trends")
SPEC_COL <- function(lv) setNames(c(CORAL, BLUE, "#7BAE5A", "#E0A030", "grey50", INK)[seq_along(lv)], lv)

coef_plot <- function(d, lab, cols, ylab_var, file, h = 5.6) {
  d <- d |> filter(spec %in% names(lab)) |>
    mutate(spec = factor(lab[spec], lab), lo = est - 1.96 * se, hi = est + 1.96 * se)
  p <- ggplot(d, aes(est, row, colour = spec)) +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = -0.8), size = 0.12, linewidth = 0.4) +
    facet_wrap(~age, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = cols, name = NULL) +
    guides(colour = guide_legend(nrow = 2)) +
    labs(x = paste0(ylab_var, "\n(% change in deaths ", EFFECT_SHORT, ", ", COMB_LAB, ", 95% CI)"), y = NULL) +
    theme_deck(8) + theme(legend.position = "top", panel.grid.major.y = element_blank())
  save_pdf(p, file, w = 10, h = h)
  invisible(d)
}

# --- step 3: one variable at a time
f3 <- list.files(file.path(SCRATCH, "diag_urban"), "\\.csv$", full.names = TRUE)
s3 <- map(f3, \(x) read_csv(x, show_col_types = FALSE, col_types = cols(window = "c", agegroup = "c")) |>
            mutate(var = if ("var" %in% names(pick(everything()))) var else "urban_share")) |>
  bind_rows() |>
  filter(summary == HEADLINE, term == "slope", window == "sum") |>
  left_join(select(VARS, var, name), by = "var") |>
  mutate(age = factor(age, AGES), row = factor(name, rev(VARS$name)))
coef_plot(s3, LOO, LOO_COL, "slope: most minus least vulnerable unit", "robust_step3_loo.pdf", h = 6.2)
coef_plot(s3, SPECS3, SPEC_COL(SPECS3), "slope: most minus least vulnerable unit", "robust_step3_specs.pdf", h = 6.2)

# --- Model 0: concept slopes
C4 <- unique(VARS$concept[VARS$var %in% STEP4_VARS])
f0 <- list.files(file.path(SCRATCH, "step5", "ols_variants"), "\\.csv$", full.names = TRUE)
m0 <- map(f0, \(x) read_csv(x, show_col_types = FALSE, col_types = cols(agegroup = "c")) |>
            mutate(spec = sub("\\.csv$", "", basename(x)))) |>
  bind_rows() |>
  filter(spec != "none", term %in% tolower(C4), summary == HEADLINE) |>
  mutate(est = est_pct, se = se_pct, age = factor(age, AGES),
         row = factor(setNames(C4, tolower(C4))[term], rev(C4)))
m0 <- m0 |> filter(!is.na(est))
coef_plot(m0, LOO, LOO_COL, "Model 0: extra effect, least -> most vulnerable on the concept (others held fixed)",
          "robust_model0_loo.pdf", h = 5)
coef_plot(m0, SPECS0, SPEC_COL(SPECS0), "Model 0: extra effect, least -> most vulnerable on the concept (others held fixed)",
          "robust_model0_specs.pdf", h = 5)

# numbers for the captions: range over leave-one-out, and each spec
rng <- function(d, by) d |> filter(spec %in% names(LOO)) |> group_by(across(all_of(by)), age) |>
  summarise(base = est[spec == "base"], min = min(est), max = max(est),
            n_sig_same_sign = sum(sign(est) == sign(base[1]) & abs(est / se) > 1.96), n = n(), .groups = "drop")
print(rng(s3, "var"), n = Inf)
print(rng(m0, "term"), n = Inf)
print(s3 |> filter(spec %in% names(SPECS3)) |> mutate(e = sprintf("%.2f (%.2f)", est, se)) |>
        select(var, age, spec, e) |> pivot_wider(names_from = spec, values_from = e) |> arrange(var, age), n = Inf, width = 250)
print(m0 |> filter(spec %in% names(SPECS0)) |> mutate(e = sprintf("%.2f (%.2f)", est, se)) |>
        select(term, age, spec, e) |> pivot_wider(names_from = spec, values_from = e) |> arrange(term, age), n = Inf, width = 250)
