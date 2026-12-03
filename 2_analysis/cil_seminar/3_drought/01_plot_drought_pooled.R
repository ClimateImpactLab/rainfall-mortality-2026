# ==============================================================================
# 01_plot_drought_pooled.R
#
# The pooled drought response for the seminar slides: % change in annual
# deaths per 1 SD drier year (dry side of SPI-12), by age group & ERA5-Land (defautlt)
#
# Figures, from the regs without drought and precip at t+1 (02 --placebo=no),
# except the placebo figure:
#  - drought_pooled_total_saturated.pdf: effect over t and t-1, full panel,
#    saturated FE (main slide)
#  - drought_pooled_windows.pdf: t-1, t and the effect over both, Carleton and
#    saturated FE
#  - drought_pooled_products_total.pdf: the effect over t and t-1 for
#    ERA5-Land on the full panel, ERA5-Land on the CHIRPS sample and CHIRPS
#  - drought_pooled_effect_placebo.pdf: the effect over t and t-1 and the
#    placebo (t+1), from the regs with t+1
#
# The effect over t and t-1 is their average, or their sum with --total=sum
#
# Input: the pooled drought results in output/data/drought/global-annual/het/
#   (drought/global_annual/02_heterogeneity_regs.R, --part=pooled)
#
# Run from this folder:
#   Rscript 01_plot_drought_pooled.R  (add --total=sum for the sum)
# ==============================================================================

# -------------
# Packages
# -------------

library(dplyr)
library(ggplot2)


# ----------
# Paths
# ----------

# The 02 results
RESULTS <- "../../../output/data/drought/global-annual/het"
# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("drought")

# Effect over t and t-1 (--total): the average of the two years (default,
# a single dry year's effect spread over the 2 years it affects) or their sum (--total=sum).
# Same p-values: the estimate and its SE are both halved
TOTAL <- if ("--total=sum" %in% commandArgs(trailingOnly = TRUE)) "sum" else "average"
SCALE <- if (TOTAL == "sum") 1 else 0.5
TOTAL_LAB <- if (TOTAL == "sum") "total (t + t-1)" else "average of t and t-1"

# terracotta color for drought :) 
ONE_COL <- "#C2662D"


# --------------------------
# Results and figure style
# --------------------------

ages_lab <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")

# One result file: version (full, chirpsample, chirps), FE set, with or without the placebo in the reg
read_one <- function(version, fe, placebo) {
  suffix <- c(full = "", chirpsample = "_chirpsample", chirps = "_chirps")[[version]]
  file <- paste0("het_pooled_spi12_dry", if (fe == "main") "_mainfe", suffix, if (!placebo) "_noplacebo", ".csv")
  read.csv(file.path(RESULTS, file)) %>%
    mutate(version = version, fe = if_else(fe == "main", "Carleton FE", "saturated FE"),
           age = factor(ages_lab[as.character(agegroup)], levels = ages_lab),
           # the effect over t and t-1, averaged or summed
           est = if_else(window == "t + t-1", est * SCALE, est), se = if_else(window == "t + t-1", se * SCALE, se))
}
# Faint horizontal gridlines to read the effects
base_theme <- theme_minimal(base_size = 20) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
        strip.text = element_text(size = 18, face = "bold"), legend.position = "top", legend.text = element_text(size = 18))

# Intervals and points, side by side when there are several series
ci <- function(p, dodge = 0.6) p +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.8, lineend = "round",
                position = position_dodge(width = dodge)) +
  geom_point(size = 4.2, position = position_dodge(width = dodge))
y_lab <- "% change in annual deaths\nper 1 SD drier year"


# --------------
# Figures
# --------------

# Main slide: the effect over t and t-1, saturated FE
d <- read_one("full", "saturated", FALSE) %>% filter(window == "t + t-1")

# Small canvas with large text, so it reads well at the size of the slide
p <- ggplot(d, aes(x = age, y = est)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 2, colour = ONE_COL,
                lineend = "round") +
  geom_point(size = 6, colour = "white") +
  geom_point(size = 4.6, colour = ONE_COL) +
  # y axis from -2% to 2% (-1% to 1% for the average)
  scale_y_continuous(limits = c(-2, 2) * SCALE, breaks = seq(-2, 2, 1) * SCALE) +
  labs(x = "age group", y = "% change\nin deaths per\n1 SD drier year") +
  theme_minimal(base_size = 22) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
        axis.text = element_text(size = 22), axis.title = element_text(size = 19))

# Wide and short, so it fills the slide width above the text
ggsave(file.path(OUT, "drought_pooled_total_saturated.pdf"), p, width = 7.5, height = 3.3)

# Appendix: t-1, t and the effect over both, main and saturated FE
d <- bind_rows(read_one("full", "main", FALSE), read_one("full", "saturated", FALSE)) %>%
  filter(window %in% c("t-1", "t", "t + t-1")) %>%
  mutate(window = factor(if_else(window == "t + t-1", TOTAL_LAB, window), levels = c("t-1", "t", TOTAL_LAB)),
         fe = factor(fe, levels = c("Carleton FE", "saturated FE")))
p <- ci(ggplot(d, aes(x = age, y = est, colour = window))) +
  scale_colour_manual(values = setNames(c("#9A9A95", "#E6862B", ONE_COL), c("t-1", "t", TOTAL_LAB)), name = NULL) +
  facet_wrap(~ fe, nrow = 1) + labs(x = "age group", y = y_lab) + base_theme
ggsave(file.path(OUT, "drought_pooled_windows.pdf"), p, width = 13, height = 5.4)

# Products: the effect over t and t-1, ERA5-Land full panel, ERA5-Land on the CHIRPS sample and CHIRPS, main and saturated FE
VERS <- c(full = "ERA5-Land, full panel", chirpsample = "ERA5-Land, CHIRPS sample", chirps = "CHIRPS, CHIRPS sample")
d <- bind_rows(lapply(names(VERS), function(v) bind_rows(read_one(v, "main", FALSE), read_one(v, "saturated", FALSE)))) %>%
  filter(window == "t + t-1") %>%
  mutate(version = factor(VERS[version], levels = VERS), fe = factor(fe, levels = c("Carleton FE", "saturated FE")))
p <- ci(ggplot(d, aes(x = age, y = est, colour = version))) +
  # Same product colours as every other product figure: ERA5-Land purple
  # (lighter on the full panel), CHIRPS green
  scale_colour_manual(values = c("#B9A3D6", "#6A3D9A", "#2E8B57"), name = NULL) +
  facet_wrap(~ fe, nrow = 1) + labs(x = "age group", y = y_lab) + base_theme +
  guides(colour = guide_legend(nrow = 1))
ggsave(file.path(OUT, "drought_pooled_products_total.pdf"), p, width = 13, height = 5.4)

# Placebo: the effect over t and t-1 and next year's drought, from the regs with t+1
d <- bind_rows(read_one("full", "main", TRUE), read_one("full", "saturated", TRUE)) %>%
  filter(window %in% c("t + t-1", "t+1")) %>%
  mutate(window = factor(if_else(window == "t + t-1", TOTAL_LAB, "placebo (t+1)"), levels = c(TOTAL_LAB, "placebo (t+1)")),
         fe = factor(fe, levels = c("Carleton FE", "saturated FE")))
p <- ci(ggplot(d, aes(x = age, y = est, colour = window))) +
  scale_colour_manual(values = setNames(c(ONE_COL, "#9A9A95"), c(TOTAL_LAB, "placebo (t+1)")), name = NULL) +
  facet_wrap(~ fe, nrow = 1) + labs(x = "age group", y = y_lab) + base_theme
ggsave(file.path(OUT, "drought_pooled_effect_placebo.pdf"), p, width = 13, height = 5.4)

message("wrote the 4 pooled drought figures (", TOTAL, " over t and t-1) in ", OUT)
