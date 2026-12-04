#========================================================================================#
#' Step 2 figures and tables, from 21_pooled_regression.R's outputs (SCRATCH/step2/)
#'
#' Windows: t, t-1, the two combined (LAG_COMBINE: avg or sum); t+1 only in the placebo spec.
#' Every number is a SUMMARY of the treatment (drought: per 1 SD drier year; precip: one X-mm day).
#'   step2_main.pdf        main spec (no lead), by age group (precip: one panel per X)
#'   step2_placebo.pdf     placebo spec (adds t+1, Marine's)
#'   step2_bins.pdf        (drought) SPI-12 severity bins, combined window
#'   step2_measures.pdf    (drought) per typical dry year (est x swing) for the 3 measures
#'   step2_robustness.pdf  (STEP2_ROBUST, precip) the headline summary, combined window, by spec
#'   tables/tab_step2_sample.tex, tab_step2_dvar.tex (drought)
#'
#' Run on a login node (small): Rscript 2_analysis/index/R/22_pooled_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step2")
WIN_ORDER <- c("t-1", "t", COMB, "t+1")
WIN_LAB <- setNames(c("t-1", "t", COMB_LAB, "placebo t+1"), WIN_ORDER)
WIN_COL <- setNames(c("grey60", BLUE, CORAL, "grey80"), WIN_ORDER)
slab <- function(x) factor(ifelse(x %in% names(SUMMARY_LAB), SUMMARY_LAB[x], x), unique(c(SUMMARY_LAB, x)))

coefs <- map(names(STEP2_SPECS), \(s) {
  f <- file.path(IN, paste0("coefs_", s, ".csv"))
  if (file.exists(f)) read_csv(f, show_col_types = FALSE, col_types = cols(agegroup = "c")) else NULL
}) |> bind_rows() |>
  mutate(window = factor(window, WIN_ORDER), age = factor(age, c("0-4", "5-64", "65+")))

ci_plot <- function(d, x, colour, ylab) {
  ggplot(d, aes({{ x }}, est, colour = {{ colour }})) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se),
                    position = position_dodge(width = 0.6), size = 0.35, linewidth = 0.8) +
    labs(x = NULL, y = ylab, colour = NULL) +
    theme_deck(11) + theme(legend.position = "top", panel.grid.major.x = element_blank())
}
YLAB <- EFFECT_YLAB

for (s in c("main", "placebo")) {
  d <- filter(coefs, spec == s)
  p <- ci_plot(d, age, window, YLAB) + scale_colour_manual(values = WIN_COL, labels = WIN_LAB)
  if (n_distinct(d$term) > 1) p <- p + facet_wrap(~slab(term), nrow = 1, scales = "free_y")
  save_pdf(p, paste0("step2_", s, ".pdf"), w = if (n_distinct(d$term) > 1) 10 else 8, h = 4.2)
}

# Sample (main spec)
smp <- read_csv(file.path(IN, "sample_main.csv"), show_col_types = FALSE)
write_tex(tibble(` ` = c("Obs (unit x year x age)", "Admin units", "Countries", "Years", "Unit-years"),
                 Value = c(scales::comma(smp$n_obs), scales::comma(smp$units), smp$countries,
                           paste0(smp$first_year, "-", smp$last_year), scales::comma(smp$unit_years))),
          "tab_step2_sample.tex")

# Variation left in D (main spec controls; one-column treatments)
if (file.exists(file.path(IN, "d_variation.csv"))) {
  dv <- read_csv(file.path(IN, "d_variation.csv"), show_col_types = FALSE)
  write_tex(dv |> mutate(value = round(value, 2)) |> rename(` ` = what, Value = value), "tab_step2_dvar.tex")
}

# Bins (drought), combined window
if ("bins" %in% coefs$spec) {
b <- coefs |> filter(spec == "bins", window == COMB) |>
  mutate(term = factor(sub("bin_", "", term), c("mild", "moderate", "severe", "extreme")))
p <- ci_plot(b, term, window, "% change in annual deaths\nvs a year that is not dry (95% CI)") +
  scale_colour_manual(values = WIN_COL, labels = WIN_LAB) +
  facet_wrap(~age, nrow = 1) +
  labs(x = "SPI-12 dry side: mild 0-1, moderate 1-1.5, severe 1.5-2, extreme 2+ SD below normal")
save_pdf(p, "step2_bins.pdf", w = 10, h = 4.2)
}

# Measures compared per typical dry year (drought), combined window
if (all(c("dry_wsum", "mckee") %in% coefs$spec)) {
ms <- coefs |> filter(spec %in% c("main", "dry_wsum", "mckee"), window == COMB) |>
  mutate(est = est_per_sd, se = se_per_sd,
         measure = factor(c(main = "SPI-12 dry side", dry_wsum = "monthly SPI, rain-weighted",
                            mckee = "McKee magnitude")[spec],
                          c("SPI-12 dry side", "monthly SPI, rain-weighted", "McKee magnitude")))
p <- ci_plot(ms, measure, window, "% change in annual deaths\nper typical dry year (95% CI)") +
  scale_colour_manual(values = WIN_COL, labels = WIN_LAB) +
  facet_wrap(~age, nrow = 1) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_pdf(p, "step2_measures.pdf", w = 10, h = 4.4)
}

# Robustness (STEP2_ROBUST): the headline summary, combined window, one point per spec
if (!is.null(STEP2_ROBUST)) {
  rb <- coefs |> filter(spec %in% names(STEP2_ROBUST), window == COMB, term == HEADLINE) |>
    mutate(spec = factor(STEP2_ROBUST[spec], STEP2_ROBUST))
  p <- ci_plot(rb, spec, window, paste0(SUMMARY_LAB[[HEADLINE]], ": ", YLAB)) +
    scale_colour_manual(values = WIN_COL, labels = WIN_LAB, guide = "none") +
    facet_wrap(~age, nrow = 1, scales = "free_y") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_pdf(p, "step2_robustness.pdf", w = 10, h = 4.4)
}

print(select(coefs, spec, age, term, window, est, se, p, est_per_sd) |> arrange(spec, age, term, window), n = Inf)
