# ============================================================================
# 07_plot_subsample_appendix.R
#
# Appendix figures for the poor, dense, urban and wet admin units: effect of
# one 200 mm day at t, profile vs all other admin units, ERA5-Land, by age
# group.
# 

# Output
#    subsample_checks.pdf: the 3 profiles (profiles 2, 12 and 16 of the
#    density version) as on the slides (saturated FE, no t+1), with next
#    year's precip in the reg (effect and placebo), and with admin-unit trends
#
# Run from this folder: Rscript 07_plot_subsample_appendix.R
# ============================================================================

library(dplyr)
library(ggplot2)

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("extreme_precip")
setwd("../../extreme_precip/global_annual")
# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

PROFILES <- c("Profile 1" = 2, "Profile 2" = 12, "Profile 3" = 16)

# How each profile is named on the x axis (Profile 2 is the Wet Urban Poor profile of the main slides)
AXIS <- c("Profile 1" = "Profile 1", "Profile 2" = "Profile 2\n(Wet Urban Poor)", "Profile 3" = "Profile 3")
ONE_COL <- "#163A57"

# The profile's effect at 200 mm from one result file, NULL if the file doesn't exist
read_one <- function(file, windows = "t") {
  path <- file.path(subsample_dir, paste0(file, ".csv"))
  if (!file.exists(path)) return(NULL)
  read.csv(path) %>% filter(day_mm == 200, window %in% windows, group == "profile") %>%
    mutate(age = factor(ages[as.character(agegroup)], levels = ages))
}


# ---------------------------------
# Placebo and admin-unit trends
# ---------------------------------

checks <- bind_rows(lapply(names(PROFILES), function(nm) {
  p <- PROFILES[[nm]]
  base <- sprintf("subsample_own_income_p%d_saturated", p)
  
  # A version with no result file is left out of the figure
  slides <- read_one(paste0(base, "_noplacebo_samesample"))
  lead <- read_one(base, c("t", "t+1"))
  trends <- read_one(paste0(base, "_trends_noplacebo_samesample"))
  bind_rows(
    if (!is.null(slides)) mutate(slides, version = "as on the slides"),
    if (!is.null(lead)) mutate(lead, version = ifelse(window == "t", "with t+1: effect (t)", "with t+1: placebo (t+1)")),
    if (!is.null(trends)) mutate(trends, version = "with admin-unit trends")
  ) %>% mutate(profile = nm)
}))
if (nrow(checks)) {
  # The 4 versions in a fixed order and colour: the slides' version in dark
  # blue, the placebo in grey
  levels_v <- c("as on the slides", "with t+1: effect (t)", "with t+1: placebo (t+1)", "with admin-unit trends")
  checks <- mutate(checks, version = factor(version, levels = levels_v), profile = factor(profile, levels = names(PROFILES)))
  cols <- c("as on the slides" = ONE_COL, "with t+1: effect (t)" = "#4F86B5", "with t+1: placebo (t+1)" = "#9A9A95",
            "with admin-unit trends" = "#E6862B")
  # One panel per age group, each with its own y scale: the 3 profiles on the
  # x axis, the 4 versions side by side with their 95% CIs
  p <- ggplot(checks, aes(x = profile, y = est, colour = version)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
    geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.6, lineend = "round",
                  position = position_dodge(width = 0.7)) +
    geom_point(size = 4, position = position_dodge(width = 0.7)) +
    scale_x_discrete(labels = AXIS) +
    scale_colour_manual(values = cols, name = NULL) +
    facet_wrap(~ age, nrow = 1, scales = "free_y") +
    labs(x = NULL, y = "% change in annual deaths,\none 200 mm day") +
    guides(colour = guide_legend(nrow = 2)) +
    theme_minimal(base_size = 22) +
    theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5), strip.text = element_text(size = 22, face = "bold"),
          legend.text = element_text(size = 22))
  ggsave(file.path(OUT, "subsample_checks.pdf"), p, width = 15, height = 6.5, device = cairo_pdf)
  message("wrote subsample_checks.pdf in ", OUT)
}
