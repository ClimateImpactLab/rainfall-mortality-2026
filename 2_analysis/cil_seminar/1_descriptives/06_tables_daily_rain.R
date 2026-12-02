# ============================================================================
# 06_tables_daily_rain.R
#
# Slide tables on daily rainfall, ERA5-Land and CHIRPS side by side:
#  - daily_distribution_wet_slide.tex: distribution of daily rainfall on wet
#    days (1+ mm), in the whole sample and in each country (median, p90, p99,
#    p99.9, p99.99, max, in mm)
#  - heavy_day_frequency_slide.tex: how frequent 100+, 200+ and 300+ mm days
#    are within each of the 8 countries of the heavy days figures, in days
#    per 100,000 admin unit-days
#  - heavy_day_agreement_slide.tex: of ERA5-Land's 100+ and 200+ mm days,
#    the share CHIRPS also records as heavy on the same day (or a day either
#    side) and over the same 5-day pentad
#
# Inputs, from extreme_precip/global_annual/checks/:
#  - 02_daily_distribution.R: every day of every admin unit-year in the
#    regression sample with both rainfall products, counted in 0.1 mm bins,
#    so percentiles are exact to 0.1 mm. EU is one group
#  - 01_agreement_windows.R: the heavy days both products record
# Output: the 3 tables above (see --out below)
#
# Run from this folder (it only reads small files):
#   Rscript 06_tables_daily_rain.R
# ============================================================================


# --------------
# Packages
# --------------

library(data.table)


# ---------------------------------
# Paths and countries
# ---------------------------------

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("descriptives")

# The results folder (results_dir) lives with the extreme precip code
setwd("../../extreme_precip/global_annual")
source("paths.R")

# The 8 countries of the heavy days figures, in their order
main_countries <- c("PHL", "BRA", "COL", "CRI", "MEX", "KOR", "ECU", "USA")

# Days per 0.1 mm bin, by country and product, plus all countries together
bins <- rbindlist(lapply(list.files(file.path(results_dir, "checks", "distribution"), pattern = "^dist_.*\\.csv$", full.names = TRUE), fread))
bins <- rbind(bins[, .(n = sum(n)), by = .(product, bin)][, country := "All"], bins)
groups <- c("All", sort(setdiff(unique(bins$country), "All")))


# -----------------------------
# Distribution
# -----------------------------

# Median, p90, p99, p99.9, p99.99 and max of one group's days, in mm: 
# the first bin where the cumulative share of days reaches each probability
percentiles <- function(b) {
  b <- b[order(bin)]
  cum <- cumsum(b$n) / sum(b$n)
  c(sapply(c(0.50, 0.90, 0.99, 0.999, 0.9999), function(p) b$bin[which(cum >= p)[1]]), max(b$bin)) / 10
}

# One decimal under 10 mm, whole numbers above
mm <- function(x) ifelse(x < 10, sprintf("%.1f", x), sprintf("%.0f", x))

# One table: a row per group, ERA5-Land and CHIRPS side by side, wet days only 
# (1+ mm, the usual wet-day cutoff, so bins from 10 in 0.1 mm)
write_distribution <- function(file) {
  min_bin <- 10
  rows <- sapply(groups, function(k) {
    e <- percentiles(bins[country == k & product == "era5land" & bin >= min_bin])
    ch <- percentiles(bins[country == k & product == "chirps" & bin >= min_bin])
    paste0(k, " & ", paste(mm(e), collapse = " & "), " & ", paste(mm(ch), collapse = " & "), " \\\\")
  })
  writeLines(c("\\begin{tabular}{l rrrrrr rrrrrr}", "\\toprule",
               " & \\multicolumn{6}{c}{ERA5-Land} & \\multicolumn{6}{c}{CHIRPS} \\\\",
               "\\cmidrule(lr){2-7} \\cmidrule(lr){8-13}",
               " & p50 & p90 & p99 & p99.9 & p99.99 & max & p50 & p90 & p99 & p99.9 & p99.99 & max \\\\", "\\midrule",
               rows[1], "\\midrule", rows[-1], "\\bottomrule", "\\end{tabular}"),
             file.path(OUT, file))
}
write_distribution("daily_distribution_wet_slide.tex")


# -----------------------------
# Frequency of heavy days
# -----------------------------

# Days of 100+ (200+, 300+) mm per 100,000 days of the group
per_100k <- function(b, x) 1e5 * sum(b[bin >= 10 * x]$n) / sum(b$n)

# Same rounding as mm()
num <- function(x) ifelse(x < 10, sprintf("%.1f", x), sprintf("%.0f", x))

# One row per country, 100+, 200+ and 300+ mm in each product
rows <- sapply(c("All", main_countries), function(k) {
  cells <- sapply(c("era5land", "chirps"), function(p) sapply(c(100, 200, 300), function(x) per_100k(bins[country == k & product == p], x)))
  paste0(k, " & ", paste(num(cells), collapse = " & "), " \\\\")
})
writeLines(c("\\begin{tabular}{l rrr rrr}", "\\toprule",
             " & \\multicolumn{3}{c}{ERA5-Land} & \\multicolumn{3}{c}{CHIRPS} \\\\",
             "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
             " & 100+ mm & 200+ mm & 300+ mm & 100+ mm & 200+ mm & 300+ mm \\\\", "\\midrule",
             rows[1], "\\midrule", rows[-1], "\\bottomrule", "\\end{tabular}"),
           file.path(OUT, "heavy_day_frequency_slide.tex"))


# --------------------------------------------
# Do the products record the same heavy days?
# --------------------------------------------

# Of ERA5-Land's 100+ (200+) mm days, the share (%) CHIRPS also records as heavy on the same 
# day or a day either side, and over the same calendar pentad (CHIRPS built from 5-day totals)

# All admin units, 1981-2025, countries with at least 300 ERA5-Land days of 100+ mm
agree <- rbindlist(lapply(list.files(file.path(results_dir, "checks", "agreement"), pattern = "^agreement_.*\\.csv$", full.names = TRUE), fread))
agree[, country := sub("_STABLE", "", country)]
keep <- agree[threshold == 100 & era5_days >= 300][order(-era5_days)]$country
# The 3 cells of one country and threshold: days, +-1 day, same pentad
cell <- function(k, x) {
  r <- agree[country == k & threshold == x]
  if (nrow(r) == 0 || r$era5_days == 0) return(" & 0 & -- & --")
  paste0(" & ", format(r$era5_days, big.mark = ","), " & ", sprintf("%.0f", 100 * r$within_1_day / r$era5_days),
         " & ", sprintf("%.0f", 100 * r$same_pentad / r$era5_days))
}
rows <- sapply(keep, function(k) paste0(k, cell(k, 100), cell(k, 200), " \\\\"))
writeLines(c("\\begin{tabular}{l rrr rrr}", "\\toprule",
             " & \\multicolumn{3}{c}{100+ mm} & \\multicolumn{3}{c}{200+ mm} \\\\",
             "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
             " & ERA5-Land days & $\\pm$1 day (\\%) & same pentad (\\%) & ERA5-Land days & $\\pm$1 day (\\%) & same pentad (\\%) \\\\",
             "\\midrule", rows, "\\bottomrule", "\\end{tabular}"),
           file.path(OUT, "heavy_day_agreement_slide.tex"))
message("wrote daily_distribution_wet_slide.tex, heavy_day_frequency_slide.tex and heavy_day_agreement_slide.tex in ", OUT)
