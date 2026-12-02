#========================================================================================#
#' Step 2 figures and tables, from 21_pooled_regression.R's outputs (SCRATCH/step2/)
#'
#' Windows: t, t-1, avg (average of t and t-1, in %); t+1 only in the placebo spec.
#'   step2_main.pdf        main spec (no lead): t-1, t, avg by age group
#'   step2_placebo.pdf     placebo spec (adds t+1, Marine's): t-1, t, avg, t+1
#'   step2_bins.pdf        SPI-12 severity bins, avg window
#'   step2_measures.pdf    avg per typical dry year (est x swing) for the 3 measures
#'   tables/tab_step2_sample.tex, tab_step2_dvar.tex
#'
#' Run on a login node (small): Rscript 2_analysis/index/R/22_pooled_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step2")
WIN_ORDER <- c("t-1", "t", "avg", "t+1")
WIN_LAB <- c(`t-1` = "t-1", t = "t", avg = "average of t, t-1", `t+1` = "placebo t+1")
WIN_COL <- c(`t-1` = "grey60", t = BLUE, avg = CORAL, `t+1` = "grey80")

coefs <- map(c("main", "placebo", "bins", "dry_wsum", "mckee"), \(s) {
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
YLAB <- "% change in annual deaths\nper 1 SD drier year (95% CI)"

for (s in c("main", "placebo")) {
  d <- filter(coefs, spec == s)
  p <- ci_plot(d, age, window, YLAB) + scale_colour_manual(values = WIN_COL, labels = WIN_LAB)
  save_pdf(p, paste0("step2_", s, ".pdf"), w = 8, h = 4.2)
}

# Sample (main spec)
smp <- read_csv(file.path(IN, "sample_main.csv"), show_col_types = FALSE)
write_tex(tibble(` ` = c("Obs (unit x year x age)", "Admin units", "Countries", "Years", "Unit-years"),
                 Value = c(scales::comma(smp$n_obs), scales::comma(smp$units), smp$countries,
                           paste0(smp$first_year, "-", smp$last_year), scales::comma(smp$unit_years))),
          "tab_step2_sample.tex")

# Variation left in D (main spec controls)
dv <- read_csv(file.path(IN, "d_variation.csv"), show_col_types = FALSE)
write_tex(dv |> mutate(value = round(value, 2)) |> rename(` ` = what, Value = value), "tab_step2_dvar.tex")

# Bins, avg window
b <- coefs |> filter(spec == "bins", window == "avg") |>
  mutate(term = factor(sub("bin_", "", term), c("mild", "moderate", "severe", "extreme")))
p <- ci_plot(b, term, window, "% change in annual deaths\nvs a year that is not dry (95% CI)") +
  scale_colour_manual(values = WIN_COL, labels = WIN_LAB) +
  facet_wrap(~age, nrow = 1) +
  labs(x = "SPI-12 dry side: mild 0-1, moderate 1-1.5, severe 1.5-2, extreme 2+ SD below normal")
save_pdf(p, "step2_bins.pdf", w = 10, h = 4.2)

# Measures compared per typical dry year, avg window
ms <- coefs |> filter(spec %in% c("main", "dry_wsum", "mckee"), window == "avg") |>
  mutate(est = est_per_sd, se = se_per_sd,
         measure = factor(c(main = "SPI-12 dry side", dry_wsum = "monthly SPI, rain-weighted",
                            mckee = "McKee magnitude")[spec],
                          c("SPI-12 dry side", "monthly SPI, rain-weighted", "McKee magnitude")))
p <- ci_plot(ms, measure, window, "% change in annual deaths\nper typical dry year (95% CI)") +
  scale_colour_manual(values = WIN_COL, labels = WIN_LAB) +
  facet_wrap(~age, nrow = 1) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_pdf(p, "step2_measures.pdf", w = 10, h = 4.4)

print(select(coefs, spec, age, term, window, est, se, p, est_per_sd) |> arrange(spec, age, term, window), n = Inf)
