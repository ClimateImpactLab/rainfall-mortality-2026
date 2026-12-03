# ==============================================================================
# 05_plot_ols_vs_carleton_published.R
#
# The OLS temperature response with Carleton FE only, one column per age
# group: our two samples (01) and, over them, the published Carleton et al.
# (2022) response (Figure D3, spec2, from 04).
#
# The published curve is GMFD temperature on Carleton's own data; ours are
# ERA5-Land on the panel, with the precip cubic and wind as controls. All
# three are one day at T vs a 20 C day, in deaths per 100,000.
#
# Options (--order, --out): see 03 and ../paths.R.
#
# Input:  output/data/temperature_response/: curve_ols_*_carleton.csv (01,
#         tasks 4 and 6) and carleton_published_spec2.csv (04)
# Output: temperature_response_ols_carleton_fe.pdf, and _1, _2, _3 adding one
#         line at a time for slide builds (with _p3 for the 3rd order)
#
# Run from this folder, after 01 (tasks 4 and 6 at least) and 04:
#   Rscript 05_plot_ols_vs_carleton_published.R
# ==============================================================================

# -------------
# Packages
# -------------

library(data.table)
library(ggplot2)
library(patchwork)


# --------------
# Paths
# --------------

CURVES <- "../../../output/data/temperature_response"
source("../paths.R")
OUT <- out_dir("temperature")

# Order of our temperature polynomial (--order), 4 by default (the published one is always 4th order)
ORDER <- as.integer(sub("--order=", "", grep("^--order=", commandArgs(trailingOnly = TRUE), value = TRUE)[1]))
if (is.na(ORDER)) ORDER <- 4
SUFFIX <- if (ORDER == 4) "" else paste0("_p", ORDER)


# --------------
# Curves
# --------------

# Ours: OLS with Carleton FE, both samples. Published: spec2 from 04
ours <- rbindlist(lapply(file.path(CURVES, paste0("curve_ols_", c("carleton", "full"), "_carleton", SUFFIX, ".csv")), fread))
pub <- fread(file.path(CURVES, "carleton_published_spec2.csv"))
d <- rbindlist(list(ours, pub), fill = TRUE)

ages_lab <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
d[, age := factor(ages_lab[as.character(agegroup)], levels = ages_lab)]

# Blue Carleton sample and orange full panel as in 03, the published curve in black,
# in the order the slide builds add them
SAMPLE_LAB <- c(carleton_published = "Carleton et al. 2022 (GMFD)",
                carleton = "Carleton et al. sample (ERA5)", full = "new full panel (ERA5)")
SAMPLE_COL <- setNames(c("black", "#2072b1", "#f4821d"), SAMPLE_LAB)
SAMPLE_LTY <- setNames(c("22", "solid", "solid"), SAMPLE_LAB)
d[, sample := factor(SAMPLE_LAB[sample], levels = SAMPLE_LAB)]

X_RANGE <- c(-15, 40)
d <- d[temp >= X_RANGE[1] & temp <= X_RANGE[2]]

# Each age group's y range over all 3 curves and bands, so the axes stay put across the builds
Y_RANGE <- d[, .(lo = min(est - 1.96 * se), hi = max(est + 1.96 * se)), by = age]


# --------------
# Figure
# --------------

# One column per age group: the curves of the first k samples with light 95% bands
age_column <- function(a, first, k) {
  ggplot(d[age == a & as.integer(sample) <= k], aes(x = temp, y = est, colour = sample, fill = sample, linetype = sample)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = NA, alpha = 0.12) +
    geom_line(linewidth = 1.2) +
    scale_colour_manual(values = SAMPLE_COL, name = NULL) +
    scale_fill_manual(values = SAMPLE_COL, name = NULL) +
    scale_linetype_manual(values = SAMPLE_LTY, name = NULL) +
    scale_x_continuous(limits = X_RANGE) +
    scale_y_continuous(limits = unlist(Y_RANGE[age == a, .(lo, hi)])) +
    labs(title = a, x = "daily mean temperature (°C)", y = if (first) "deaths per 100,000\n(one day at T vs a 20 °C day)" else NULL) +
    theme_minimal(base_size = 16) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"))
}

# The 3 age columns, one shared legend (left-aligned so it does not move as lines are added)
plot_build <- function(k, f) {
  cols <- lapply(seq_along(ages_lab), function(j) age_column(ages_lab[j], j == 1, k))
  p <- wrap_plots(cols, nrow = 1) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.justification.bottom = "left",
          legend.text = element_text(size = 15), legend.key.width = unit(1.5, "cm"))
  ggsave(f, p, width = 14, height = 5.5)
  message("wrote ", f)
}

# The full figure, and the slide builds _1 to _3: published, + Carleton sample, + full panel
stem <- file.path(OUT, paste0("temperature_response_ols_carleton_fe", SUFFIX))
plot_build(3, paste0(stem, ".pdf"))
for (k in 1:3) plot_build(k, paste0(stem, "_", k, ".pdf"))
