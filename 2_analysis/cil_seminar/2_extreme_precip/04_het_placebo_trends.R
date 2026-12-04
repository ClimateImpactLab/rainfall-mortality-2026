# ============================================================================
# 04_het_placebo_trends.R
#
# Extreme precip heterogeneity with precip at t+1 in the regs as a placebo,
# and admin-unit trends as a check: the figure and tables of the deck's
# appendix FG.3. 
# just reading saved results, not runnign any regs
# ERA5-Land unless stated, % change in annual deaths from one day of 150 mm
# (200 mm where stated) instead of a 0 mm day, SEs clustered by ADM1.
#
# Outputs:
#  - het_windows_urban_share_main.pdf: by urban share tercile, precip at t-1,
#    t and t+1 in one reg, without and with admin-unit trends, 5-64 and 65+
#  - het_urban_terciles.tex: effect (t) and placebo (t+1) by urban share
#    tercile, main and saturated FE
#  - het_drift_test.tex: mortality trend per decade of the least urban and
#    middle terciles, relative to the most urban places of the same country
#  - het_income.tex: the poorest income tercile, 5-64, 200 mm, effect and
#    placebo across FE sets, trends and precip products
#  - het_composition_units.tex: share of each country's admin units in each
#    income tercile, the 8 countries with the most 100+ mm days
# The .tex files are full tabulars, \input in a slide.
#
# Input: output/data/extreme_precip/global-annual/, from 03_regs.R and
# checks/05_drift_checks.R (check 2) in extreme_precip/global_annual.
#
# Output: output/figures/cil_seminar/ in this repo, or the slides' Overleaf
# clone with --out=overleaf.
#
# Run from this folder:
#   Rscript 04_het_placebo_trends.R
# ============================================================================


# ---------------
# Packages
# ---------------

library(dplyr)
library(ggplot2)



# ---------------------------------
# Paths, labels and table cells
# ---------------------------------

# Results of the extreme precip regs
RESULTS <- "../../../output/data/extreme_precip/global-annual"
HET <- file.path(RESULTS, "heterogeneity")

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("extreme_precip")

# Age groups and urban share terciles as they appear in the tables
AGES <- c(`1` = "0--4", `2` = "5--64", `3` = "65+")
URBAN <- c("least urban", "middle", "most urban")   # urban share terciles, low to high

# Read one results file, tercile codes kept as text ("01")
read_res <- function(dir, file) read.csv(file.path(dir, file), colClasses = c(group = "character"))

# A table cell: estimate with stars, or its SE in small type
stars <- function(p) ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.1, "^{*}", "")))
est_cell <- function(est, p) sprintf("$%+.2f%s$", est, stars(p))
se_cell <- function(se) sprintf("{\\scriptsize(%.2f)}", se)
write_tab <- function(lines, file) writeLines(lines, file.path(OUT, file))


# ---------------------------------------------------
# Precip at t-1, t and t+1 by urban share tercile
# ---------------------------------------------------

# 150 mm, 5-64 and 65+, main FE, without and with admin-unit trends
windows <- bind_rows(
  read_res(HET, "het_k3_main_lags1.csv") %>% mutate(trend = "no trends"),
  read_res(HET, "het_k3_main_trends_lags1.csv") %>% mutate(trend = "admin-unit trends")) %>%
  filter(model == "urban_share", day_mm == 150, agegroup %in% c(2, 3)) %>%
  # plain hyphen in figure labels (the "--" of the tables is LaTeX)
  mutate(age = factor(sub("--", "-", AGES[as.character(agegroup)]), levels = sub("--", "-", AGES)),
         tercile = factor(URBAN[as.integer(group)], levels = URBAN),
         window = factor(window, levels = c("t-1", "t", "t+1")),
         trend = factor(trend, levels = c("no trends", "admin-unit trends")))

# Points with 95% CIs, terciles light to dark blue.
# The year of the precip (t) is shaded pale purple (grey marks placebos in the other figures)
p <- ggplot(windows, aes(x = window, y = est, colour = tercile)) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = -Inf, ymax = Inf, fill = "#F6F5FA") +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 1.6,
                position = position_dodge(width = 0.6)) +
  geom_point(size = 4.2, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("#8FB3CF", "#3C6E94", "#163A57"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 6))) +
  facet_grid(age ~ trend, scales = "free_y") +
  labs(x = "year of the rain", y = "% change in deaths,\none 150 mm day") +
  theme_minimal(base_size = 26) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.spacing.x = unit(3.5, "lines"), strip.text = element_text(size = 22, face = "bold"),
        strip.text.x = element_text(size = 28, face = "bold"), legend.text = element_text(size = 32),
        legend.key.size = unit(2.2, "lines"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(4, "pt"), plot.margin = margin(4, 6, 0, 6))
ggsave(file.path(OUT, "het_windows_urban_share_main.pdf"), p, width = 15, height = 8.4)


# ---------------------------------------------
# Effect and placebo by urban share tercile
# ---------------------------------------------

# Rows: age x tercile, columns: main and saturated FE, effect and placebo
# Each row's estimates with stars, then their SEs on the row below
urban <- bind_rows(lapply(c("main", "saturated"), function(fe) read_res(HET, sprintf("het_k3_%s.csv", fe)) %>% mutate(fe = fe))) %>%
  filter(model == "urban_share", day_mm == 150, window %in% c("t", "t+1"))

# One row of cells for an age group and tercile: estimates or SEs
urban_cells <- function(a, g, what) {
  cells <- sapply(c("main", "saturated"), function(fe) sapply(c("t", "t+1"), function(w) {
    r <- urban[urban$agegroup == a & urban$group == g & urban$fe == fe & urban$window == w, ]
    if (what == "est") est_cell(r$est, r$p) else se_cell(r$se)
  }))
  paste(cells, collapse = " & ")
}

# An italic age heading, then each tercile's estimates and SEs
urban_rows <- unlist(lapply(c(2, 3), function(a) c(
  sprintf("\\multicolumn{5}{l}{\\color{accent}\\itshape ages %s} \\\\[-0.15em]", AGES[as.character(a)]),
  unlist(lapply(1:3, function(k) {
    g <- sprintf("%02d", k)
    c(sprintf("%s & %s \\\\", URBAN[k], urban_cells(a, g, "est")), sprintf(" & %s \\\\", urban_cells(a, g, "se")))
  })))))
write_tab(c("\\begin{tabular}{l cc cc}", "\\toprule",
            " & \\multicolumn{2}{c}{\\textbf{Carleton FE}} & \\multicolumn{2}{c}{\\textbf{Saturated FE}} \\\\",
            "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
            " & effect & placebo & effect & placebo \\\\", "\\midrule",
            urban_rows, "\\bottomrule", "\\end{tabular}"), "het_urban_terciles.tex")


# ------------------------------------------
# Mortality drift by urban share tercile
# ------------------------------------------

# Poisson drift test of checks/05_drift_checks.R (check 2): % per decade, 
# relative to them most urban tercile of the same country, all 3 age groups
drift <- read.csv(file.path(RESULTS, "tables", "unit_trends_test.csv"))

# One row of cells for a tercile, the 3 age groups: estimates or SEs
drift_cells <- function(terc, what) paste(sapply(1:3, function(a) {
  r <- drift[drift$agegroup == a & drift$tercile == terc, ]
  if (what == "est") sprintf("$%+.1f%s$", r$pct_per_decade, stars(r$p)) else sprintf("{\\scriptsize(%.1f)}", r$se)
}), collapse = " & ")
write_tab(c("\\begin{tabular}{l ccc}", "\\toprule", " & 0--4 & 5--64 & 65+ \\\\", "\\midrule",
            unlist(lapply(c("least urban", "middle"), function(terc)
              c(sprintf("%s & %s \\\\", terc, drift_cells(terc, "est")), sprintf(" & %s \\\\", drift_cells(terc, "se"))))),
            "most urban & \\multicolumn{3}{c}{reference} \\\\", "\\bottomrule", "\\end{tabular}"), "het_drift_test.tex")


# ---------------------
# The income result
# ---------------------

# Poorest income tercile, 5-64, 200 mm: one row per precip version and FE set
INCOME_RUNS <- tribble(~rain, ~fe, ~file,
  "ERA5-Land, full panel", "main", "het_k3_main.csv",
  "", "main + admin-unit trends", "het_k3_main_trends.csv",
  "", "saturated", "het_k3_saturated.csv",
  "", "saturated + admin-unit trends", "het_k3_saturated_trends.csv",
  "ERA5-Land, CHIRPS sample", "main", "het_k3_main_chirpsample.csv",
  "CHIRPS", "main", "het_k3_main_chirps.csv",
  "", "main + admin-unit trends", "het_k3_main_trends_chirps.csv",
  "", "saturated", "het_k3_saturated_chirps.csv")

# Estimate with stars and SE in brackets, for t or t+1
income_cell <- function(d, w) {
  r <- d[d$window == w, ]
  sprintf("%s%s (%.2f)", ifelse(r$est < 0, sprintf("$%.2f$", r$est), sprintf("%.2f", r$est)), gsub("[\\^{}]", "", stars(r$p)), r$se)
}

# One row per run, a small gap before each precip version
income_rows <- unlist(lapply(seq_len(nrow(INCOME_RUNS)), function(i) {
  run <- INCOME_RUNS[i, ]
  d <- read_res(HET, run$file) %>% filter(model == "log_gdppc", group == "01", agegroup == 2, day_mm == 200)
  c(if (i > 1 && run$rain != "") "\\addlinespace",
    sprintf("%s & %s & %s & %s \\\\", run$rain, run$fe, income_cell(d, "t"), income_cell(d, "t+1")))
}))
write_tab(c("\\begin{tabular}{ll cc}", "\\toprule", "rain & FE & effect ($t$) & placebo ($t+1$) \\\\", "\\midrule",
            income_rows, "\\bottomrule", "\\end{tabular}"), "het_income.tex")


# ---------------------------------------
# How income terciles split countries
# ---------------------------------------

# Share of each country's admin units in each income tercile, the 8 countries with the most 100+ mm days 
# (they identify the heavy precip response)
# Tercile composition of every het var: admin units and heavy days per country and tercile

comp <- read.csv(file.path(HET, "het_composition.csv"), colClasses = c(group = "character"))

# The 8 countries with the most heavy days
top <- comp %>% filter(model == "urban_share") %>% group_by(iso) %>% summarize(h = sum(heavy_days)) %>%
  arrange(desc(h)) %>% head(8) %>% pull(iso)

# Each country's admin units across the income terciles, in %
income_comp <- comp %>% filter(model == "log_gdppc") %>% group_by(iso) %>% mutate(pct = 100 * units / sum(units)) %>% ungroup()

# One row of cells per country, 0 where it has no unit in a tercile
comp_cells <- function(iso) paste(sapply(c("01", "02", "03"), function(g) {
  x <- income_comp$pct[income_comp$iso == iso & income_comp$group == g]
  sprintf("%.0f", if (length(x)) x else 0)
}), collapse = " & ")
write_tab(c("\\begin{tabular}{l ccc}", "\\toprule", " & poorest & middle & richest \\\\", "\\midrule",
            sprintf("%s & %s \\\\", top, sapply(top, comp_cells)), "\\bottomrule", "\\end{tabular}"),
          "het_composition_units.tex")


cat("wrote the heterogeneity figure and tables in", OUT, "\n")
