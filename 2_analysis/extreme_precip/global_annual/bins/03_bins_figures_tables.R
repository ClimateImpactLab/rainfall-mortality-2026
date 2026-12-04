# ============================================================================
# bins/03_bins_figures_tables.R
#
# Tables of the bin regs (02) for the adaptation notes. Every number: 100 x the
# change in log annual deaths from one more day in the bin (about %), with
# stars, effect at t and placebo at t+1.
#
# Input: the bin regs of 02 (bins/) and rain_bins_counts.csv from 01.
#
# Output, in output/data/extreme_precip/global-annual/, the tables and figures
# the adaptation notes use:
#  - tables/: unit-days per bin, the bins by age group x tercile (ERA5-Land,
#    main FE), the relative bands, and compact versions for the short note
#  - figures/: the bins and relative bands (ERA5-Land, main FE) and the pooled
#    bins, with 95% CIs
#
# Run from the global_annual folder, one up (it only reads small files):
#   Rscript bins/03_bins_figures_tables.R
# ============================================================================


# ---------------
# Packages
# ---------------

suppressPackageStartupMessages(library(dplyr))


# --------------------
# Paths and labels
# --------------------

# bins_dir (from 02) and tables_dir
source("paths.R")

# Age groups and terciles of the average yearly max daily precip as they appear
# in the tables, with the tercile cutoffs in mm
ages <- c(`1` = "0--4", `2` = "5--64", `3` = "65+")
terciles <- c(`01` = "least used (under 47 mm)", `02` = "middle (47--66 mm)", `03` = "most used (over 66 mm)")
# The bins and relative bands, in the order of the table columns
BINS <- c("d_020_030", "d_030_040", "d_040_050", "d_050_070", "d_070_100", "d_100_up")
REL <- c("r_050_100", "r_100_150", "r_150_up")

# Estimate with stars, and its SE in brackets
cell <- function(est, p) paste0(sprintf("%.2f", est), if (p < 0.01) "$^{***}$" else if (p < 0.05) "$^{**}$" else if (p < 0.1) "$^{*}$" else "")
se_cell <- function(se) sprintf("{\\footnotesize(%.2f)}", se)


# ---------------------------------
# Unit-days per bin and tercile
# ---------------------------------

# From 01, ERA5-Land full panel, 100-150 and 150+ mm merged as in the regs
counts <- read.csv(file.path(tables_dir, "rain_bins_counts.csv"), colClasses = c(tercile = "character")) %>%
  filter(version == "era5land") %>%
  mutate(bin_100_up = bin_100_150 + bin_150_up)
# One row per tercile: admin units, then unit-days in each bin
num <- function(x) format(round(x), big.mark = ",", trim = TRUE)
writeLines(sapply(seq_len(nrow(counts)), function(i) with(counts[i, ], paste0(
  terciles[[tercile]], " & ", num(admin_units), " & ", num(bin_020_030), " & ", num(bin_030_040), " & ", num(bin_040_050),
  " & ", num(bin_050_070), " & ", num(bin_070_100), " & ", num(bin_100_up), " \\\\"))),
  file.path(tables_dir, "bins_counts.tex"))


# ---------------------------------
# Bins by age group and tercile
# ---------------------------------

# Four rows per age x tercile: effect and its SE, placebo and its SE
bins_table <- function(file) {
  d <- read.csv(file.path(bins_dir, file), colClasses = c(agegroup = "character", group = "character"))
  lines <- c()
  for (a in names(ages)) for (g in names(terciles)) {
    pick <- function(w) d %>% filter(agegroup == a, group == g, window == w) %>% slice(match(BINS, bin))
    t <- pick("t")
    pl <- pick("t+1")
    lead <- if (g == "01") ages[[a]] else ""
    lines <- c(lines,
               paste0(lead, " & ", terciles[[g]], " & effect & ", paste(mapply(cell, t$est, t$p), collapse = " & "), " \\\\"),
               paste0(" & & & ", paste(sapply(t$se, se_cell), collapse = " & "), " \\\\"),
               paste0(" & & placebo & ", paste(mapply(cell, pl$est, pl$p), collapse = " & "), " \\\\"),
               paste0(" & & & ", paste(sapply(pl$se, se_cell), collapse = " & "), " \\\\"))
    if (g != "03") lines <- c(lines, "\\addlinespace[2pt]")
  }
  lines
}
# The full table for ERA5-Land, main FE (the long note), a midrule between
# age groups
out <- bins_table("bins_main.csv")
out <- unlist(lapply(split(out, cumsum(grepl("^0--4|^5--64|^65\\+", out))), function(x) c(x, "\\midrule")))
writeLines(head(out, -1), file.path(tables_dir, "bins_era5land_main.tex"))


# ---------------------------------
# Relative bands, every version
# ---------------------------------

# One block per precip version and FE set, one row per age group with the
# effect and placebo of each band side by side, SE on the row below
versions <- c("main" = "ERA5-Land, main FE", "main_chirpsample" = "ERA5-Land, CHIRPS sample, main FE",
              "main_chirps" = "CHIRPS, main FE", "saturated" = "ERA5-Land, saturated FE",
              "saturated_chirpsample" = "ERA5-Land, CHIRPS sample, saturated FE", "saturated_chirps" = "CHIRPS, saturated FE")
lines <- c()
for (v in names(versions)) {
  f <- file.path(bins_dir, paste0("relative_", v, ".csv"))
  if (!file.exists(f)) next
  d <- read.csv(f, colClasses = c(agegroup = "character"))
  lines <- c(lines, paste0("\\multicolumn{7}{l}{\\textit{", versions[[v]], "}} \\\\"))
  for (a in names(ages)) {
    t <- d %>% filter(agegroup == a, window == "t") %>% slice(match(REL, bin))
    pl <- d %>% filter(agegroup == a, window == "t+1") %>% slice(match(REL, bin))
    lines <- c(lines,
               paste0(ages[[a]], " & ", paste(c(rbind(mapply(cell, t$est, t$p), mapply(cell, pl$est, pl$p))), collapse = " & "), " \\\\"),
               paste0(" & ", paste(c(rbind(sapply(t$se, se_cell), sapply(pl$se, se_cell))), collapse = " & "), " \\\\"))
  }
  lines <- c(lines, "\\addlinespace")
}
writeLines(head(lines, -1), file.path(tables_dir, "relative_all.tex"))


# ----------------------------------------
# Compact versions, for the short note
# ----------------------------------------

# Estimate and SE in one cell, one row for the effect and one for the
# placebo, ERA5-Land full panel, main and saturated FE
both <- function(est, p, se) paste0(cell(est, p), " {\\scriptsize(", sprintf("%.2f", se), ")}")
short_terciles <- c(`01` = "least used", `02` = "middle", `03` = "most used")
for (fe in c("main", "saturated")) {
  d <- read.csv(file.path(bins_dir, paste0("bins_", fe, ".csv")), colClasses = c(agegroup = "character", group = "character"))
  lines <- c()
  for (a in names(ages)) {
    for (g in names(terciles)) {
      pick <- function(w) d %>% filter(agegroup == a, group == g, window == w) %>% slice(match(BINS, bin))
      t <- pick("t")
      pl <- pick("t+1")
      lines <- c(lines,
                 paste0(if (g == "01") ages[[a]] else "", " & ", short_terciles[[g]], " & effect & ", paste(mapply(both, t$est, t$p, t$se), collapse = " & "), " \\\\"),
                 paste0(" & & placebo & ", paste(mapply(both, pl$est, pl$p, pl$se), collapse = " & "), " \\\\"))
    }
    if (a != "3") lines <- c(lines, "\\midrule")
  }
  writeLines(lines, file.path(tables_dir, paste0("bins_era5land_", fe, "_compact.tex")))
}

# Relative bands, main and saturated FE: ERA5-Land full panel and CHIRPS,
# one row per age group
labels_v <- c(main = "ERA5-Land, main FE", main_chirps = "CHIRPS, main FE",
              saturated = "ERA5-Land, saturated FE", saturated_chirps = "CHIRPS, saturated FE")
lines <- c()
for (v in names(labels_v)) {
  d <- read.csv(file.path(bins_dir, paste0("relative_", v, ".csv")), colClasses = c(agegroup = "character"))
  for (a in names(ages)) {
    t <- d %>% filter(agegroup == a, window == "t") %>% slice(match(REL, bin))
    pl <- d %>% filter(agegroup == a, window == "t+1") %>% slice(match(REL, bin))
    lines <- c(lines, paste0(if (a == "1") labels_v[[v]] else "", " & ", ages[[a]], " & ",
                             paste(c(rbind(mapply(both, t$est, t$p, t$se), mapply(both, pl$est, pl$p, pl$se))), collapse = " & "), " \\\\"))
  }
  if (v != "saturated_chirps") lines <- c(lines, "\\midrule")
}
writeLines(lines, file.path(tables_dir, "relative_main_compact.tex"))
message("wrote tables/bins_*.tex, relative_all.tex and the compact versions")


# ---------------
# Figures
# ---------------

# The same estimates as the tables, effect and placebo side by side with
# their 95% CI, main FE
library(ggplot2)
ink <- "#2b2b2b"
gray <- "#9a9a95"
age_lab <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
bin_lab <- c(d_020_030 = "20-30", d_030_040 = "30-40", d_040_050 = "40-50", d_050_070 = "50-70",
             d_070_100 = "70-100", d_100_up = "100+")
rel_lab <- c(r_050_100 = "50-100%", r_100_150 = "100-150%", r_150_up = "150%+")

# Effect (t) in dark, placebo (t+1) in gray, shifted a little to the right
# so the two don't overlap
ci_plot <- function(d, x_lab) {
  ggplot(d, aes(x = x, y = est, color = period)) +
    geom_hline(yintercept = 0, color = "#cfcfcb", linewidth = 0.4) +
    geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se),
                    position = position_dodge(width = 0.5), size = 0.25, linewidth = 0.5) +
    scale_color_manual(values = c(`effect (t)` = ink, `placebo (t+1)` = gray), name = NULL) +
    labs(x = x_lab, y = "% change in annual deaths per day") +
    theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.text = element_text(face = "bold"), legend.position = "top",
          axis.text.x = element_text(angle = 30, hjust = 1))
}

# Absolute bins, ERA5-Land full panel: one panel per age group (rows) and
# tercile of the average yearly max daily precip (columns), y scale free by age
# group since the under-5 estimates are much less precise
d <- read.csv(file.path(bins_dir, "bins_main.csv"), colClasses = c(agegroup = "character", group = "character")) %>%
  mutate(x = factor(bin_lab[bin], levels = bin_lab),
         period = if_else(window == "t", "effect (t)", "placebo (t+1)"),
         age = factor(age_lab[agegroup], levels = age_lab),
         tercile = factor(sub(" \\(", "\n(", gsub("--", "-", terciles[group])), levels = sub(" \\(", "\n(", gsub("--", "-", terciles))))
p <- ci_plot(d, "daily precip (mm), vs a 0-20 mm day") + facet_grid(age ~ tercile, scales = "free_y")
ggsave(file.path(figures_dir, "bins_era5land_main.pdf"), p, width = 7.5, height = 6.5)

# Relative bands, main FE, ERA5-Land full panel and CHIRPS: one panel per
# age group (rows) and precip version (columns)
d <- bind_rows(
  read.csv(file.path(bins_dir, "relative_main.csv"), colClasses = c(agegroup = "character")) %>% mutate(version = "ERA5-Land"),
  read.csv(file.path(bins_dir, "relative_main_chirps.csv"), colClasses = c(agegroup = "character")) %>% mutate(version = "CHIRPS")) %>%
  mutate(x = factor(rel_lab[bin], levels = rel_lab),
         period = if_else(window == "t", "effect (t)", "placebo (t+1)"),
         age = factor(age_lab[agegroup], levels = age_lab),
         version = factor(version, levels = c("ERA5-Land", "CHIRPS")))
p <- ci_plot(d, "daily precip relative to the place's mean annual max day, vs under 50%") +
  facet_grid(age ~ version, scales = "free_y")
ggsave(file.path(figures_dir, "relative_main.pdf"), p, width = 5.5, height = 6)
message("wrote figures/bins_era5land_main.pdf and figures/relative_main.pdf")


# -------------------------
# Bins pooled over places
# -------------------------

# The pooled reg with bins instead of the cubic (02 --days=bins_pooled),
# top bin split into 100-150, 150-200 and 200+ mm
POOLED_BINS <- c("d_020_030", "d_030_040", "d_040_050", "d_050_070", "d_070_100", "d_100_150", "d_150_200", "d_200_up")
POOLED_LAB <- c(d_020_030 = "20-30", d_030_040 = "30-40", d_040_050 = "40-50", d_050_070 = "50-70",
                d_070_100 = "70-100", d_100_150 = "100-150", d_150_200 = "150-200", d_200_up = "200+")
pooled_versions <- c(main = "ERA5-Land, main FE", saturated = "ERA5-Land, saturated FE", main_chirps = "CHIRPS, main FE")

# Figure: one panel per age group (rows) and version (columns), effect and
# placebo with 95% CIs
d <- bind_rows(lapply(names(pooled_versions), function(v)
  read.csv(file.path(bins_dir, paste0("bins_pooled_", v, ".csv")), colClasses = c(agegroup = "character")) %>%
    mutate(version = pooled_versions[[v]]))) %>%
  filter(bin %in% POOLED_BINS) %>%
  mutate(x = factor(POOLED_LAB[bin], levels = POOLED_LAB),
         period = if_else(window == "t", "effect (t)", "placebo (t+1)"),
         age = factor(age_lab[agegroup], levels = age_lab),
         version = factor(version, levels = pooled_versions))
p <- ci_plot(d, "daily precip (mm), vs a 0-20 mm day") + facet_grid(age ~ version, scales = "free_y")
ggsave(file.path(figures_dir, "bins_pooled.pdf"), p, width = 9, height = 6.5)
message("wrote figures/bins_pooled.pdf")
