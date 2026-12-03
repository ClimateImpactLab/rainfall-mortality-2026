# ==============================================================================
# 03_plot_drought_het.R
#
# Drought heterogeneity for the seminar slides: 
#     % change in annual deaths per 1 SD drier year (dry side of SPI-12)
#     effect over t and t-1 (their average,or their sum with --total=sum)
#     from the regs without drought and precip at t+1 (02 and 04 --placebo=no)
#
# Figures:
#  - drought_het_kids_total.pdf: under-5s, saturated FE, by tercile of urban
#    share, income and irrigated share (main slide)
#  - drought_het_all_ages_total_saturated.pdf and _main.pdf: the same for
#    every age group, saturated and Carleton FE
#  - drought_hot_months_all_ages_saturated.pdf: drought in usually cold,
#    middle and hot months, and in all months (the same monthly dry sum
#    without the split), every age group, saturated FE (main slide), and
#    drought_hot_months_all_ages.pdf with Carleton FE too
#  - drought_het_kids_brazil.pdf: under-5s, the same 3 dimensions, full panel
#    and without Brazil 2011-2024
#  - drought_het_other_dims.pdf: under-5s, the other dimensions tested
#    (annual rainfall, its variability, cropland share, rainfed share)
#  - drought_2x2_cropland_irrigation_kids.pdf: under-5s, cropland x irrigated
#    share, each cut at its median
#
# Input: the tercile, 2 x 2 and month-temperature results in
#   output/data/drought/global-annual/het/
#   (drought/global_annual/02_heterogeneity_regs.R and 04_temp_interaction_regs.R)
# Output: see --out below
#
# Run from this folder:
#   Rscript 03_plot_drought_het.R  (add --total=sum for the sum)
# ==============================================================================

# -------------
# Packages
# -------------

library(dplyr)
library(ggplot2)

# --------------------
# Paths and style
# --------------------

# The 02 results
RESULTS <- "../../../output/data/drought/global-annual/het"
# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("drought")

# Effect over t and t-1 (--total): the average of the two years 
# (default, a single dry year's effect spread over the 2 years it affects) or their sum (--total=sum)
# Same p-values: the estimate and its SE are both halved
TOTAL <- if ("--total=sum" %in% commandArgs(trailingOnly = TRUE)) "sum" else "average"
SCALE <- if (TOTAL == "sum") 1 else 0.5
TOTAL_LAB <- if (TOTAL == "sum") "total (t + t-1)" else "average of t and t-1"

# Same look for every figure, large text for a slide
theme_slide <- theme_minimal(base_size = 26) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.text = element_text(size = 22, face = "bold"), legend.text = element_text(size = 26),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, "pt"),
        plot.margin = margin(4, 6, 0, 6))

# Drought figures in terracotta, so they read apart from the extreme precip ones (dark blue)
ONE_COL <- "#C2662D"


# -----------------------------
# Results and figure helpers
# -----------------------------

ages_lab <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
# The 3 dimensions of the agricultural channel, with their tercile names
DIMS <- list(urban_share = c("Urban share", "least urban", "middle", "most urban"),
             log_gdppc = c("Income", "poorest", "middle", "richest"),
             irrigated_share = c("Irrigated share", "least irrigated", "middle", "most irrigated"))
ter <- function(file, fe) read.csv(file.path(RESULTS, file)) %>%
  filter(window == "t + t-1", model %in% names(DIMS), bin %in% c("1_low", "2_mid", "3_high")) %>%
  mutate(fe = fe, dim = factor(sapply(model, function(m) DIMS[[m]][1]), levels = sapply(DIMS, `[`, 1)),
         tercile = factor(c(`1_low` = "low", `2_mid` = "middle", `3_high` = "high")[bin], levels = c("low", "middle", "high")),
         age = factor(ages_lab[as.character(agegroup)], levels = ages_lab),
         est = est * SCALE, se = se * SCALE)   # the effect over t and t-1, averaged or summed
t_sat <- ter("het_terciles_spi12_dry_noplacebo.csv", "saturated FE")
t_main <- ter("het_terciles_spi12_dry_mainfe_noplacebo.csv", "Carleton FE")

# Each dimension's own tercile names on the x axis (for ex least urban, middle, most urban) on 2 lines
# panels in the order of DIMS
# "middle" gets trailing spaces, a different number per dimension, so each panel keeps its own low, middle, high order
lab_of <- function(m, t) {
  k <- match(m, names(DIMS))
  l <- DIMS[[m]][match(t, c("low", "middle", "high")) + 1]
  if (t == "middle") paste0(l, strrep(" ", k)) else sub(" ", "\n", l)
}
strip <- function(d) {
  lev <- unlist(lapply(names(DIMS), function(m) sapply(c("low", "middle", "high"), function(t) lab_of(m, t))))
  mutate(d, dim = factor(as.character(dim), levels = sapply(DIMS, `[`, 1)),
         xlab = factor(mapply(lab_of, as.character(model), as.character(tercile)), levels = lev))
}
# Intervals and points in one colour, points with a white rim, faint horizontal gridlines to read the effects
pts <- function(p, bar = 1.8, dot = 4.6) p +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = bar,
                lineend = "round", colour = ONE_COL) +
  geom_point(shape = 21, fill = ONE_COL, colour = "white", stroke = 1.1, size = dot) +
  theme_slide +
  theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5))
y_year <- "% change in deaths\nper 1 SD drier year"


# ---------------------------
# Terciles of the 3 dimensions
# ---------------------------

# Under-5s, saturated FE (main slide)
d <- strip(filter(t_sat, agegroup == 1))
p <- pts(ggplot(d, aes(x = xlab, y = est))) + facet_wrap(~ dim, nrow = 1, scales = "free_x") +
  labs(x = NULL, y = y_year) + theme(axis.text.x = element_text(size = 17))
ggsave(file.path(OUT, "drought_het_kids_total.pdf"), p, width = 12, height = 4.6)

# Every age group, one figure per FE set
for (fe in c("saturated", "main")) {
  d <- strip(if (fe == "saturated") t_sat else t_main)
  p <- pts(ggplot(d, aes(x = xlab, y = est))) + facet_grid(age ~ dim, scales = "free") +
    labs(x = NULL, y = y_year) + theme(strip.text = element_text(size = 18, face = "bold"), axis.text.x = element_text(size = 15))
  ggsave(file.path(OUT, paste0("drought_het_all_ages_total_", fe, ".pdf")), p, width = 15, height = 10)
}


# ---------------------------
# Drought by month temperature
# ---------------------------

# Drought in usually cold, middle and hot months: effect over t and t-1 from
# the month-group coefs of 04, per month 1 SD drier (averaged or summed)
hot <- function(fe) {
  r <- readRDS(file.path(RESULTS, "temp_interaction", paste0("temp_abs_rolling", if (fe == "main") "_mainfe", "_noplacebo.rds")))
  bind_rows(lapply(1:3, function(a) bind_rows(lapply(c("cold", "mid", "hot"), function(g) {
    nm <- grep(paste0("agegroup::", a, ":dry_", g, "(_lag1)?$"), names(r$coef), value = TRUE)
    w <- rep(1, length(nm))
    tibble(agegroup = a, group = g, est = 100 * SCALE * sum(r$coef[nm]),
           se = 100 * SCALE * sqrt(as.numeric(t(w) %*% r$vcov[nm, nm] %*% w)))
  })))) %>%
    # plus all months: the same monthly dry sum without the split by month temperature (02 --measure=dry_sum)
    # the reference for the 3 groups
    bind_rows(read.csv(file.path(RESULTS, paste0("het_pooled_dry_sum", if (fe == "main") "_mainfe", "_noplacebo.csv"))) %>%
                filter(window == "t + t-1") %>%
                transmute(agegroup, group = "all", est = est * SCALE, se = se * SCALE)) %>%
    mutate(fe = if_else(fe == "main", "Carleton FE", "saturated FE"), age = factor(ages_lab[as.character(agegroup)], levels = ages_lab),
           group = factor(c(all = "all\nmonths", cold = "usually\ncold", mid = "middle", hot = "usually\nhot")[group],
                          levels = c("all\nmonths", "usually\ncold", "middle", "usually\nhot")))
}
# All months in grey, left of a dashed line, so it reads as the reference
all_months <- function(p, d, bar = 1.8, dot = 4.6) p +
  geom_vline(xintercept = 1.5, colour = "grey70", linewidth = 0.5, linetype = "dashed") +
  geom_errorbar(data = filter(d, group == "all\nmonths"), aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se),
                width = 0, linewidth = bar, lineend = "round", colour = "grey55") +
  geom_point(data = filter(d, group == "all\nmonths"), shape = 21, fill = "grey55", colour = "white", stroke = 1.1, size = dot)
h <- bind_rows(hot("main"), hot("saturated")) %>%
  mutate(fe = factor(fe, levels = c("Carleton FE", "saturated FE")))
y_month <- "% change in deaths\nper month 1 SD drier"

# Every age group, saturated FE, one row (main slide), thicker bars and points since the wide figure is scaled down more on the slide
hs <- filter(h, fe == "saturated FE")
p <- all_months(pts(ggplot(filter(hs, group != "all\nmonths"), aes(x = group, y = est)), bar = 2.8, dot = 6.5) +
                  scale_x_discrete(limits = levels(h$group)), hs, bar = 2.8, dot = 6.5) +
  facet_wrap(~ age, nrow = 1) +
  labs(x = NULL, y = y_month) +
  theme(axis.text.x = element_text(size = 18, lineheight = 0.85))
ggsave(file.path(OUT, "drought_hot_months_all_ages_saturated.pdf"), p, width = 14.5, height = 4.4)
p <- all_months(pts(ggplot(filter(h, group != "all\nmonths"), aes(x = group, y = est))) +
                  scale_x_discrete(limits = levels(h$group)), h) + facet_grid(fe ~ age) +
  labs(x = NULL, y = y_month) +
  theme(axis.text.x = element_text(size = 18, lineheight = 0.85))
ggsave(file.path(OUT, "drought_hot_months_all_ages.pdf"), p, width = 15, height = 9)

# ---------------------------
# Without Brazil 2011-2024
# ---------------------------

# Under-5s, same 3 dimensions, full panel vs without Brazil 2011-2024 (the
# years added to Carleton et al.'s Brazil), saturated FE, the 2 samples side
# by side in 2 shades of the drought colour
samples <- c("full panel" = "het_terciles_spi12_dry_noplacebo.csv",
             "without Brazil 2011-2024" = "het_terciles_spi12_dry_no_brazil_post2010_noplacebo.csv")
d <- bind_rows(lapply(names(samples), function(n) ter(samples[[n]], "saturated FE") %>% mutate(sample = n))) %>%
  filter(agegroup == 1) %>%
  mutate(sample = factor(sample, levels = names(samples)))
d <- strip(d)
dodge <- position_dodge(width = 0.6)
p <- ggplot(d, aes(x = xlab, y = est, colour = sample, fill = sample)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.8,
                lineend = "round", position = dodge) +
  geom_point(shape = 21, colour = "white", stroke = 1.1, size = 4.6, position = dodge) +
  scale_colour_manual(values = c(ONE_COL, "#6B2E0E"), name = NULL) +
  scale_fill_manual(values = c(ONE_COL, "#6B2E0E"), name = NULL) +
  facet_wrap(~ dim, nrow = 1, scales = "free_x") +
  labs(x = NULL, y = y_year) +
  theme_slide +
  theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
        axis.text.x = element_text(size = 17), legend.position = "top", legend.text = element_text(size = 18))
ggsave(file.path(OUT, "drought_het_kids_brazil.pdf"), p, width = 12, height = 5.4)


# ---------------------------
# Other dimensions
# ---------------------------

# The other dimensions tested, ages 0-4, saturated FE (appendix), same layout as the main figure
OTHER <- list(baseline_prcp_mm = c("Annual rainfall", "driest", "middle", "wettest"),
              baseline_prcp_cv = c("Rainfall variability", "least\nvariable", "middle", "most\nvariable"),
              cropland_share = c("Cropland share", "least\ncropland", "middle", "most\ncropland"),
              rainfed_share_land = c("Rainfed share\n(harvested area /\nland area)", "least\nrainfed", "middle", "most\nrainfed"))
o <- read.csv(file.path(RESULTS, "het_terciles_spi12_dry_noplacebo.csv")) %>%
  filter(window == "t + t-1", agegroup == 1, model %in% names(OTHER), bin %in% c("1_low", "2_mid", "3_high")) %>%
  mutate(k = match(model, names(OTHER)), t = match(bin, c("1_low", "2_mid", "3_high")),
         # tercile names, with trailing spaces so each panel keeps its own order
         xlab = paste0(mapply(function(m, t) OTHER[[m]][t + 1], model, t), strrep(" ", k)),
         dim = factor(sapply(model, function(m) OTHER[[m]][1]), levels = sapply(OTHER, `[`, 1)),
         est = est * SCALE, se = se * SCALE)
o$xlab <- factor(o$xlab, levels = unique(o$xlab[order(o$k, o$t)]))
p <- pts(ggplot(o, aes(x = xlab, y = est))) + facet_wrap(~ dim, nrow = 1, scales = "free_x") +
  labs(x = NULL, y = y_year) + theme(axis.text.x = element_text(size = 17, lineheight = 0.85))
ggsave(file.path(OUT, "drought_het_other_dims.pdf"), p, width = 15, height = 4.8)


# ---------------------------
# Cropland x irrigation
# ---------------------------

# Cropland x irrigated share, each cut at its median, ages 0-4: the 4 cells, rain-fed farming = lots of cropland, little irrigation
cells <- c(hi_lo = "high cropland,\nlow irrigation", hi_hi = "high cropland,\nhigh irrigation",
           lo_lo = "low cropland,\nlow irrigation", lo_hi = "low cropland,\nhigh irrigation")
c2 <- read.csv(file.path(RESULTS, "het_two_by_two_spi12_dry_noplacebo.csv")) %>%
  filter(model == "cropland_share x irrigated_share", window == "t + t-1", agegroup == 1, bin %in% names(cells)) %>%
  mutate(cell = factor(cells[bin], levels = cells), est = est * SCALE, se = se * SCALE)
p <- pts(ggplot(c2, aes(x = cell, y = est))) +
  labs(x = NULL, y = y_year) + theme(axis.text.x = element_text(size = 22, lineheight = 0.85))
ggsave(file.path(OUT, "drought_2x2_cropland_irrigation_kids.pdf"), p, width = 10, height = 4.8)

message("wrote the 8 drought het figures (", TOTAL, " over t and t-1) in ", OUT)
