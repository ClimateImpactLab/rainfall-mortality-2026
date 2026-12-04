# ==============================================================================
# 05_plot_subsample_curves.R
#
# Response to one day of heavy precip in poor, dense, urban and wet places vs
# every other admin unit, for 3 nested profiles (loose, middle, strict), by
# age group.
# One reg per profile  (come from running 03_regs.R with parameters:
# --groups=subsample --version=own_income --leads=0 --same_sample=yes --fe=saturated) 
# the profile and the rest each with their own precip cubic.

# Profiles (GDP per capita, Kummu 2000-2010, <= the median in all 3):
#  - Profile 1 (profile 2 in the code): urban share >= 50%, density >= 5,000/km2, rain >= 1,000 mm
#  - Profile 2 (profile 12): urban share >= 70%, density >= 5,000/km2, rain >= 1,500 mm
#  - Profile 3 (profile 16): urban share >= 70%, density >= 10,000/km2, rain >= 1,500 mm
#
# Output:
#   - subsample_curves.pdf (saturated FE
#   - subsample_curves_carleton.pdf (Carleton FE, appendix)
#   - subsample_points.pdf (effects at 100, 200 and 250 mm)
#   - subsample_curves_p2.pdf and subsample_points_p2.pdf with Profile 2 alone (main slides)
#
# Run from this folder:
#   Rscript 05_plot_subsample_curves.R
# ===============================================================================

library(ggplot2)
library(ggh4x)   # facet_grid2 and coloured strips


# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("extreme_precip")

# The saved regs and the functions that read them live in the extreme precip folder
setwd("../../extreme_precip/global_annual")
# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# Extreme precip in dark blue, the rest in light purple
COLS <- c("profile" = "#163A57", "all other admin units" = "#A98BD4")

# The profiles' colours on the map, for their titles
PROFILE_COLS <- c("#6F9FC7", "#4F86B5", "#163A57")
STRENGTH <- c("loose", "Wet Urban\nPoor", "strict")
PROFILES <- c("Profile 1" = 2, "Profile 2" = 12, "Profile 3" = 16)
MAX_MM <- 250

# Effect of one day of x mm vs a 0 mm day at t, for the profile and the rest, 
# every age group, from one saved reg (fe = saturated or main)
curves <- function(p, label, fe) {
  f <- readRDS(file.path(subsample_dir, sprintf("subsample_own_income_p%d_%s_noplacebo_samesample_coefs.rds", p, fe)))[[1]]
  grid <- expand.grid(agegroup = names(ages), group = c("profile", "comparison"), x = seq(0, MAX_MM, by = 5),
                      stringsAsFactors = FALSE)
  sums <- t(mapply(function(a, g, x) wsum(f, coef_weights(paste(a, g, sep = "_"), x, "t")), grid$agegroup, grid$group, grid$x))
  data.frame(grid, est = sums[, "est"], se = sums[, "se"], profile = label)
}

# Profiles in rows, age groups in columns, 95% bands. Saturated FE for the main slide, Carleton FE for the appendix
# Each age group has its own y scale, shared by the 3 profiles
# Profile titles on the right, in their map colour, with loose / middle / strict below
profile_label <- setNames(paste0(names(PROFILES), "\n", STRENGTH), names(PROFILES))
for (fe in c("saturated", "main")) {
  if (!all(file.exists(file.path(subsample_dir, sprintf("subsample_own_income_p%d_%s_noplacebo_samesample_coefs.rds", PROFILES, fe))))) next
  d <- do.call(rbind, Map(curves, PROFILES, names(PROFILES), fe))
  d$age <- factor(ages[d$agegroup], levels = ages)
  d$profile <- factor(profile_label[d$profile], levels = profile_label)
  d$group <- factor(ifelse(d$group == "profile", "profile", "all other admin units"), levels = names(COLS))

  # The range of the bands in each age group, drawn invisibly in every
  # panel of that age group so the 3 profiles share its y scale
  range_age <- do.call(rbind, lapply(split(d, d$age), function(x)
    data.frame(age = x$age[1], y = range(c(x$est - 1.96 * x$se, x$est + 1.96 * x$se)))))
  blank <- merge(range_age, data.frame(profile = factor(profile_label, levels = profile_label)))
  p <- ggplot(d, aes(x = x, y = est, colour = group, fill = group)) +
    geom_blank(data = blank, aes(x = 0, y = y), inherit.aes = FALSE) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
    geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1.6) +
    scale_colour_manual(values = COLS, name = NULL) + scale_fill_manual(values = COLS, name = NULL) +
    facet_grid2(profile ~ age, scales = "free_y", independent = "y",
                strip = strip_themed(text_y = elem_list_text(colour = PROFILE_COLS, face = "bold"))) +
    labs(x = "daily rainfall (mm), one such day vs a 0 mm day", y = "% change in annual deaths") +
    theme_minimal(base_size = 30) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
          strip.text = element_text(size = 30, face = "bold"), strip.text.y = element_text(angle = 0, hjust = 0, lineheight = 0.9),
          legend.text = element_text(size = 34), axis.text = element_text(size = 20), axis.title = element_text(size = 28),
          plot.margin = margin(2, 4, 2, 2), legend.box.spacing = unit(2, "pt"),
          legend.key.width = unit(4, "lines"), legend.key.height = unit(1.6, "lines"), legend.margin = margin(0, 0, 0, 0))
  
  # Wide and short, to fill the slide width
  name <- if (fe == "saturated") "subsample_curves.pdf" else "subsample_curves_carleton.pdf"
  ggsave(file.path(OUT, name), p, width = 17, height = 9.2)
  message("wrote ", name, " in ", OUT)
  if (fe == "saturated") curves_sat <- d
}

# Profile 2 alone for the main slides (the Wet Urban Poor profile): one row, an age group per panel, each with its own y scale
THEME_P2 <- theme_minimal(base_size = 30) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
        strip.text = element_text(size = 32, face = "bold"), legend.text = element_text(size = 34),
        axis.text = element_text(size = 22), axis.title = element_text(size = 28),
        plot.margin = margin(2, 8, 2, 2), legend.box.spacing = unit(2, "pt"),
        legend.key.width = unit(4, "lines"), legend.key.height = unit(1.6, "lines"), legend.margin = margin(0, 0, 0, 0))
LAB_P2 <- c("profile" = "Wet Urban Poor profile", "all other admin units" = "all other admin units")
d2 <- curves_sat[curves_sat$profile == profile_label[["Profile 2"]], ]
p <- ggplot(d2, aes(x = x, y = est, colour = group, fill = group)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.8) +
  scale_colour_manual(values = COLS, labels = LAB_P2, name = NULL) + scale_fill_manual(values = COLS, labels = LAB_P2, name = NULL) +
  facet_wrap(~ age, nrow = 1, scales = "free_y") +
  labs(x = "daily rainfall (mm), one such day vs a 0 mm day", y = "% change in annual deaths") +
  THEME_P2
ggsave(file.path(OUT, "subsample_curves_p2.pdf"), p, width = 17, height = 7.5)
message("wrote subsample_curves_p2.pdf in ", OUT)


# ----------------------------------
# Points at 100, 200 and 250 mm
# ----------------------------------

# The same regs, read at 3 day sizes: profile and rest side by side, 95% CIs, saturated FE. 
# Each age group its own y scale
POINT_MM <- c(100, 200, 250)
pts <- do.call(rbind, Map(function(p, label) {
  e <- read.csv(file.path(subsample_dir, sprintf("subsample_own_income_p%d_saturated_noplacebo_samesample.csv", p)))
  e <- e[e$window == "t" & e$day_mm %in% POINT_MM & e$group %in% c("profile", "comparison"), ]
  data.frame(agegroup = e$agegroup, group = e$group, day_mm = e$day_mm, est = e$est, se = e$se, profile = label)
}, PROFILES, names(PROFILES)))
pts$age <- factor(ages[as.character(pts$agegroup)], levels = ages)
pts$mm <- factor(pts$day_mm, levels = POINT_MM)
pts$profile <- factor(profile_label[pts$profile], levels = profile_label)
pts$group <- factor(ifelse(pts$group == "profile", "profile", "all other admin units"), levels = names(COLS))

# Each age group's range, drawn invisibly in all 3 profiles' panels
range_pts <- do.call(rbind, lapply(split(pts, pts$age), function(x)
  data.frame(age = x$age[1], y = range(c(x$est - 1.96 * x$se, x$est + 1.96 * x$se)))))
blank_pts <- merge(range_pts, data.frame(profile = factor(profile_label, levels = profile_label)))
p <- ggplot(pts, aes(x = mm, y = est, colour = group)) +
  geom_blank(data = blank_pts, aes(x = factor(200, levels = POINT_MM), y = y), inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.8, lineend = "round",
                position = position_dodge(width = 0.55)) +
  geom_point(size = 4.5, position = position_dodge(width = 0.55)) +
  scale_x_discrete(limits = as.character(POINT_MM)) +
  scale_colour_manual(values = COLS, name = NULL) +
  facet_grid2(profile ~ age, scales = "free_y", independent = "y",
              strip = strip_themed(text_y = elem_list_text(colour = PROFILE_COLS, face = "bold"))) +
  labs(x = "daily rainfall (mm), one such day vs a 0 mm day", y = "% change in annual deaths") +
  theme_minimal(base_size = 30) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
        strip.text = element_text(size = 30, face = "bold"), strip.text.y = element_text(angle = 0, hjust = 0, lineheight = 0.9),
        legend.text = element_text(size = 34), axis.text = element_text(size = 22), axis.title = element_text(size = 28),
        plot.margin = margin(2, 4, 2, 2), legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0))
ggsave(file.path(OUT, "subsample_points.pdf"), p, width = 17, height = 9.2)
message("wrote subsample_points.pdf in ", OUT)

# Profile 2 alone, same layout as its curves
p <- ggplot(pts[pts$profile == profile_label[["Profile 2"]], ], aes(x = mm, y = est, colour = group)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 2, lineend = "round",
                position = position_dodge(width = 0.55)) +
  geom_point(size = 5, position = position_dodge(width = 0.55)) +
  scale_x_discrete(limits = as.character(POINT_MM)) +
  scale_colour_manual(values = COLS, labels = LAB_P2, name = NULL) +
  facet_wrap(~ age, nrow = 1, scales = "free_y") +
  labs(x = "daily rainfall (mm), one such day vs a 0 mm day", y = "% change in annual deaths") +
  THEME_P2 + theme(panel.grid.major.x = element_blank())
ggsave(file.path(OUT, "subsample_points_p2.pdf"), p, width = 17, height = 7.5)
message("wrote subsample_points_p2.pdf in ", OUT)
