# ============================================================================
# 01_plot_pooled_response.R
#
# The pooled response to one day of heavy precip, for the seminar slides, by
# age group, up to 200 mm (heavier days are too rare to estimate the response
# well). % change in annual deaths from one day of x mm vs a 0 mm day.
#
# Figures:
#  - pooled_curves_t_era5land_noplacebo_saturated.pdf: ERA5-Land, saturated
#    FE, from the regs without next year's precip (main slide)
#  - pooled_curves_t_era5land_noplacebo_main_saturated.pdf: the same with
#    Carleton FE and saturated FE in the same panels
#  - pooled_curves_t.pdf: precip at t, ERA5-Land vs CHIRPS on the same admin
#    unit-years, Carleton and saturated FE
#  - pooled_chirps_t.pdf: the same at 100, 150 and 200 mm, points with 95%
#    CIs, adding ERA5-Land on the full panel
#  - pooled_curves_era5land_effect_placebo.pdf: effect at t and placebo at
#    t+1, ERA5-Land, from the regs with next year's precip
#
# Input: the pooled regs of extreme_precip/global_annual/03_regs.R, their
# coefs (to draw the curves) and their effects at each day size.
#
# Output: output/figures/cil_seminar/ in this repo, or the slides' Overleaf
# clone with --out=overleaf.
#
# Run from this folder:
#   Rscript 01_plot_pooled_response.R
# ============================================================================


# ---------------
# Packages
# ---------------

library(ggplot2)


# ----------------------------
# Paths and functions
# ----------------------------

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("extreme_precip")

# The saved regs and the functions that read them live in the extreme precip folder, so run from there
setwd("../../extreme_precip/global_annual")
# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# The "main" FE set is called Carleton FE on the slides
fe_names <- c(main = "Carleton FE", saturated = "saturated FE")

# Extreme precip figures in dark blue
ONE_COL <- "#163A57"

# Last day size shown
MAX_MM <- 200

# Effect of one day of x mm vs a 0 mm day, precip in year per (t or t+1), every age group, from one saved reg
curve <- function(file, fe, per = "t") {
  f <- readRDS(file)[["pooled"]]
  grid <- expand.grid(agegroup = names(ages), x = seq(0, MAX_MM, by = 5), stringsAsFactors = FALSE)
  sums <- t(mapply(function(a, x) wsum(f, coef_weights(paste(a, "all", sep = "_"), x, per)), grid$agegroup, grid$x))
  data.frame(grid, est = sums[, "est"], se = sums[, "se"], fe = fe, period = per)
}

# Age groups and FE sets in the order of the panels
label_panels <- function(d) {
  d$age <- factor(ages[d$agegroup], levels = ages)
  d$fe <- factor(paste(fe_names[d$fe]), levels = paste(fe_names[c("main", "saturated")]))
  d
}

# Shared look of the curve figures
theme_curves <- theme_minimal(base_size = 22) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(size = 22, face = "bold"),
        legend.text = element_text(size = 22), legend.key.width = unit(2.5, "lines"))
x_lab <- "daily rainfall (mm), one such day vs a 0 mm day"
y_lab <- "% change in annual deaths"


# -----------------------------------------------
# ERA5-Land, regs without next year's precip
# -----------------------------------------------

# Regs with only precip at t (03_regs.R --leads=0 --same_sample=yes), on the rows of the regs with t+1
noplacebo <- function(fe) file.path(pooled_dir, sprintf("pooled_new_%s_noplacebo_samesample_coefs.rds", fe))

# Saturated FE, the 3 age groups side by side (main slide)
d <- label_panels(curve(noplacebo("saturated"), "saturated"))
p <- ggplot(d, aes(x = x, y = est)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.15, fill = ONE_COL) +
  geom_line(linewidth = 1.2, colour = ONE_COL) +
  facet_wrap(~ age, nrow = 1) +
  labs(x = x_lab, y = y_lab) +
  theme_curves
ggsave(file.path(OUT, "pooled_curves_t_era5land_noplacebo_saturated.pdf"), p, width = 12, height = 4.8)

# Carleton and saturated FE in the same panels, to compare them directly
d <- label_panels(do.call(rbind, lapply(c("main", "saturated"), function(fe) curve(noplacebo(fe), fe))))
fe_cols <- c("Carleton FE" = "#E6862B", "saturated FE" = ONE_COL)
p <- ggplot(d, aes(x = x, y = est, colour = fe, fill = fe)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 1.2) +
  scale_colour_manual(values = fe_cols, name = NULL) + scale_fill_manual(values = fe_cols, name = NULL) +
  facet_wrap(~ age, nrow = 1) +
  labs(x = x_lab, y = y_lab) +
  theme_curves
ggsave(file.path(OUT, "pooled_curves_t_era5land_noplacebo_main_saturated.pdf"), p, width = 12, height = 5.4)


# ------------------------------------
# ERA5-Land vs CHIRPS, precip at t
# ------------------------------------

# Curves: both products on the same admin unit-years (the CHIRPS sample)
d <- label_panels(do.call(rbind, lapply(c("main", "saturated"), function(fe) rbind(
  cbind(curve(file.path(pooled_dir, sprintf("pooled_new_%s_chirpsample_coefs.rds", fe)), fe), product = "ERA5-Land"),
  cbind(curve(file.path(pooled_dir, sprintf("pooled_new_%s_chirps_coefs.rds", fe)), fe), product = "CHIRPS")))))
d$product <- factor(d$product, levels = c("ERA5-Land", "CHIRPS"))

# One panel per FE set and age group, with 95% bands, ERA5-Land purple and CHIRPS green
p <- ggplot(d, aes(x = x, y = est, colour = product, fill = product)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c("#6A3D9A", "#2E8B57"), name = NULL) +
  scale_fill_manual(values = c("#6A3D9A", "#2E8B57"), name = NULL) +
  facet_grid(fe ~ age, scales = "free_y") +
  labs(x = x_lab, y = y_lab) +
  theme_curves + theme(legend.text = element_text(size = 24))

# Sized for half a slide, next to pooled_chirps_t.pdf
ggsave(file.path(OUT, "pooled_curves_t.pdf"), p, width = 10, height = 7.5)

# Points at 100 to 200 mm (at 50 mm everything is about 0, the curves show that part): 
# ERA5-Land on the full panel, ERA5-Land on the CHIRPS sample, CHIRPS
runs <- c(era5land = "", era5land_chirpsample = "_chirpsample", chirps = "_chirps")
pts <- do.call(rbind, lapply(c("main", "saturated"), function(fe) do.call(rbind, lapply(names(runs), function(r) {
  e <- read.csv(file.path(pooled_dir, sprintf("pooled_new_%s%s.csv", fe, runs[[r]])))
  e <- e[e$day_mm %in% seq(100, MAX_MM, 50) & e$window == "t", ]
  data.frame(e[c("agegroup", "day_mm", "est", "se")], rain = r, fe = fe)
}))))

pts$age <- factor(ages[as.character(pts$agegroup)], levels = ages)
pts$fe <- factor(paste(fe_names[pts$fe]), levels = paste(fe_names[c("main", "saturated")]))
pts$version <- factor(c(era5land = "ERA5-Land, full panel", era5land_chirpsample = "ERA5-Land, CHIRPS sample",
                        chirps = "CHIRPS, CHIRPS sample")[pts$rain],
                      levels = c("ERA5-Land, full panel", "ERA5-Land, CHIRPS sample", "CHIRPS, CHIRPS sample"))

# Same panel layout as the curves: FE in rows, age groups in columns
p <- ggplot(pts, aes(x = factor(day_mm), y = est, colour = version)) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.3) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.3, position = position_dodge(width = 0.6)) +
  geom_point(size = 3.3, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("#B9A3D6", "#6A3D9A", "#2E8B57"), name = NULL) +
  facet_grid(fe ~ age, scales = "free_y") +
  labs(x = x_lab, y = y_lab) +
  guides(colour = guide_legend(nrow = 2)) +
  theme_minimal(base_size = 22) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text = element_text(colour = ink), strip.text = element_text(size = 22, face = "bold"),
        legend.text = element_text(size = 24))
ggsave(file.path(OUT, "pooled_chirps_t.pdf"), p, width = 10, height = 7.5)


# --------------------------------
# Effect and placebo, ERA5-Land
# --------------------------------

# Effect at t and placebo at t+1, from the regs that include next year's  precip, full panel, Carleton and saturated FE
d <- label_panels(do.call(rbind, lapply(c("main", "saturated"), function(fe) do.call(rbind, lapply(c("t", "t+1"), function(per)
  curve(file.path(pooled_dir, sprintf("pooled_new_%s_coefs.rds", fe)), fe, per))))))
d$period <- factor(ifelse(d$period == "t", "effect (t)", "placebo (t+1)"), levels = c("effect (t)", "placebo (t+1)"))
per_cols <- c("effect (t)" = ONE_COL, "placebo (t+1)" = "#9A9A95")
p <- ggplot(d, aes(x = x, y = est, colour = period, fill = period)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 1.2) +
  scale_colour_manual(values = per_cols, name = NULL) + scale_fill_manual(values = per_cols, name = NULL) +
  facet_grid(fe ~ age, scales = "free_y") +
  labs(x = x_lab, y = y_lab) +
  theme_curves
ggsave(file.path(OUT, "pooled_curves_era5land_effect_placebo.pdf"), p, width = 12, height = 7.5)

message("created the 5 pooled response figures in ", OUT)
