# ============================================================================
# 03_plot_het_terciles.R
#
# Extreme precip heterogeneity for the slides, one dimension at a time: the
# effect of one 200 mm day vs a 0 mm day at t, in each tercile, by age group,
# ERA5-Land, from the regs without next year's precip (03_regs.R
# --groups=terciles --leads=0 --same_sample=yes).
# Figures:
#  - het_terciles_main.pdf: income, urban share, annual rainfall and HAND,
#    saturated FE (main slide)
#  - het_terciles_other.pdf: average yearly max daily precip, population below
#    10 m, density, built-up share and travel time to care (appendix)
#
# Output: output/figures/cil_seminar/ in this repo, or the slides' Overleaf
# clone with --out=overleaf.
#
# Run from this folder:
#   Rscript 03_plot_het_terciles.R
# ============================================================================


# ---------------
# Packages
# ---------------

library(dplyr)
library(ggplot2)
library(ggh4x)   # facet_grid2: a grid with each panel's own y axis



# ----------------------------
# Paths, labels and colours
# ----------------------------

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("extreme_precip")

# The saved regs and the het var labels live in the extreme precip folder
setwd("../../extreme_precip/global_annual")
# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# Extreme precip figures in dark blue
ONE_COL <- "#163A57"

# Short panel titles
SHORT <- c(log_gdppc = "Income", urban_share = "Urban share", baseline_prcp_mm = "Annual rainfall",
           hand_pop_lt_5m = "HAND", wettest_day_mm = "Mean annual max day",
           share_pop_elev_lt_10m = "Below 10 m", landslide_pop_high = "Landslide risk",
           pop_density = "Density", landscan_pop_density = "Density (LandScan)",
           built_share_pop = "Built-up", impervious_pct = "Impervious surface", tt_motor_min = "Time to care")


# ---------------------
# Tercile effects
# ---------------------

# Effect at 200 mm at t, every het var, age group and tercile
d <- read.csv(file.path(het_dir, "het_k3_saturated_noplacebo_samesample.csv"), colClasses = c(group = "character")) %>%
  filter(window == "t", day_mm == 200, group %in% c("01", "02", "03")) %>%
  mutate(age = factor(ages[as.character(agegroup)], levels = ages))

# Each var's own tercile names on the x axis (for ex least urban, middle, most urban), on 2 lines.
# Names repeat across vars (middle, fewest, most), so each ets trailing spaces, a different number per var
# and every panel keeps its own low, middle, high order
tercile_label <- function(m, g) {
  v <- filter(vars, model == m)
  name <- if (g == "02") "middle" else sub(" ", "\n", if (g == "01") v$low else v$high)
  paste0(name, strrep(" ", match(m, names(SHORT))))
}
labelled <- function(models) {
  lev <- unlist(lapply(models, function(m) sapply(c("01", "02", "03"), function(g) tercile_label(m, g))))
  d %>%
    filter(model %in% models) %>%
    mutate(dim = factor(SHORT[model], levels = SHORT[models]),
           xlab = factor(mapply(tercile_label, model, group), levels = lev))
}


# -----------
# Figures
# -----------

# Age groups in rows, dimensions in columns, 95% CIs, points with a white rim,
# faint horizontal gridlines to read the effects
tercile_plot <- function(x) {
  ggplot(x, aes(x = xlab, y = est)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
    geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.8,
                  lineend = "round", colour = ONE_COL) +
    geom_point(shape = 21, fill = ONE_COL, colour = "white", stroke = 1.1, size = 4.6) +
    # Dimensions as column headers, age groups as row headers, each panel its  own y axis:
    # some terciles have few heavy days and very wide intervals, which would squash the others on a shared axis
    facet_grid2(age ~ dim, scales = "free", independent = "y", switch = "y",
                labeller = labeller(age = function(a) paste("ages", a))) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 22) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
          strip.text.x = element_text(size = 20, face = "bold", margin = margin(b = 6)),
          strip.text.y.left = element_text(size = 20, face = "bold", angle = 0, hjust = 1),
          strip.placement = "outside", strip.background = element_rect(fill = "grey95", colour = NA),
          axis.text.x = element_text(size = 14, lineheight = 0.85))
}

# Main slide: the 4 dimensions that map to the main channels
main_dims <- c("log_gdppc", "urban_share", "baseline_prcp_mm", "hand_pop_lt_5m")
ggsave(file.path(OUT, "het_terciles_main.pdf"), tercile_plot(labelled(main_dims)), width = 16, height = 6.8)

# Appendix: the other dimensions shown, same layout
other_dims <- c("wettest_day_mm", "share_pop_elev_lt_10m", "pop_density", "built_share_pop", "tt_motor_min")
ggsave(file.path(OUT, "het_terciles_other.pdf"), tercile_plot(labelled(other_dims)), width = 17, height = 8.5)
message("wrote het_terciles_main.pdf and het_terciles_other.pdf in ", OUT)
