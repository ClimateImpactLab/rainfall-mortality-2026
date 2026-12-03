# ==============================================================================
# 03_plot_temperature_response.R
#
# The temperature response from 01, one figure per model: one column per age
# group, Carleton FE on top and saturated FE below, the Carleton sample
# and the full panel as 2 curves with light 95% bands, and under them where
# the daily temperatures are (02).
#
# Options (--order, --out): see "Paths" below and ../paths.R.
#
# Input:  the curves of 01 and the support counts of 02, in
#         output/data/temperature_response/
# Output: temperature_response_poisson.pdf and temperature_response_ols.pdf
#         (with _p3 at the end for the 3rd order)
#
# Run from this folder:
#   Rscript 03_plot_temperature_response.R  (add --order=3 for the 3rd order)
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

# The 01 curves, and the output folder (see ../paths.R)
CURVES <- "../../../output/data/temperature_response"
source("../paths.R")
OUT <- out_dir("temperature")

# Order of the temperature polynomial (--order), 4 by default
ORDER <- as.integer(sub("--order=", "", grep("^--order=", commandArgs(trailingOnly = TRUE), value = TRUE)[1]))
if (is.na(ORDER)) ORDER <- 4
SUFFIX <- if (ORDER == 4) "" else paste0("_p", ORDER)


# --------------
# Curves
# --------------

files <- list.files(CURVES, "^curve_.*\\.csv$", full.names = TRUE)

# 4th order: the files without a suffix, otherwise the ones ending in _p<order>
files <- if (ORDER == 4) files[!grepl("_p[0-9]\\.csv$", files)] else files[grepl(paste0(SUFFIX, "\\.csv$"), files)]
d <- rbindlist(lapply(files, fread))
ages_lab <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
d[, age := factor(ages_lab[as.character(agegroup)], levels = ages_lab)]

# The two samples in the colours of the sample map (blue Carleton,
# orange for the full panel), the two FE sets as two rows
SAMPLE_LAB <- c(carleton = "Carleton et al. sample", full = "new full panel")
SAMPLE_COL <- c("#2072b1", "#f4821d")
FE_LAB <- c(carleton = "Carleton FE", saturated = "saturated FE")
d[, `:=`(sample = factor(SAMPLE_LAB[sample], levels = SAMPLE_LAB), fe = factor(FE_LAB[fe], levels = FE_LAB))]

# Admin unit-days at each daily temperature (02), for the strip under the curves, and the temperature range shown
support <- rbindlist(lapply(list.files(CURVES, "^support_.*\\.csv$", full.names = TRUE), fread))[, .(n = sum(n)), by = bin]
support[, share := n / sum(n)]

X_RANGE <- c(-15, 40)   # 99.9% of admin unit-days are below 34 C, the hottest at 41 C
d <- d[temp >= X_RANGE[1] & temp <= X_RANGE[2]]


# --------------
# Figures
# --------------

# One column per age group: Carleton FE on top, saturated FE below (named on the right)
# The 2 samples as 2 curves with light 95% bands, the same y axis in both rows
# Under them, the share of admin unit-days at each temperature
age_column <- function(m, a, y_lab, first, last) {
  curves <- ggplot(d[model == m & age == a], aes(x = temp, y = est, colour = sample, fill = sample)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = NA, alpha = 0.15) +
    geom_line(linewidth = 1.2) +
    scale_colour_manual(values = setNames(SAMPLE_COL, SAMPLE_LAB), name = NULL) +
    scale_fill_manual(values = setNames(SAMPLE_COL, SAMPLE_LAB), name = NULL) +
    scale_x_continuous(limits = X_RANGE) +
    facet_grid(fe ~ .) +
    labs(title = a, x = NULL, y = if (first) y_lab else NULL) +
    theme_minimal(base_size = 16) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"),
          # the FE names only right of the last column
          strip.text.y = if (last) element_text(size = 13, face = "bold", angle = -90) else element_blank(),
          axis.text.x = element_blank())
  strip <- ggplot(support, aes(x = bin + 0.5, y = 100 * share)) +
    geom_col(width = 1, fill = SAMPLE_COL[1], alpha = 0.6) +   # the Carleton blue
    scale_x_continuous(limits = X_RANGE) +
    labs(x = "daily mean temperature (°C)", y = if (first) "% of days" else NULL) +
    theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank())
  curves / strip + plot_layout(heights = c(4, 1))
}

# The 3 age columns side by side, one shared legend, one figure per model
plot_model <- function(m, y_lab) {
  cols <- lapply(seq_along(ages_lab), function(k) age_column(m, ages_lab[k], y_lab, k == 1, k == length(ages_lab)))
  p <- wrap_plots(cols, nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.text = element_text(size = 15))
  ggsave(file.path(OUT, paste0("temperature_response_", m, SUFFIX, ".pdf")), p, width = 14, height = 8)
}
plot_model("poisson", "% change in annual deaths\n(one day at T vs a 20 °C day)")
plot_model("ols", "deaths per 100,000\n(one day at T vs a 20 °C day)")

message("wrote temperature_response_poisson", SUFFIX, ".pdf and temperature_response_ols", SUFFIX, ".pdf in ", OUT)
