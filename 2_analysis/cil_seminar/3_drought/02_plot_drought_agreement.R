# ==============================================================================
# 02_plot_drought_agreement.R
#
# How much ERA5-Land and CHIRPS agree on drought, for the seminar slide, in the
# same format as the heavy-day agreement table (heavy_day_agreement_slide.tex).
# For each country, 1981-2024:
#  - the admin unit-years ERA5-Land calls dry (SPI-12 below -1)
#  - the share CHIRPS also calls dry
#  - the correlation of the two dry sides within admin unit (each minus the
#    admin unit's average)
#
# Input: the drought het panel
#   (drought/global_annual/01_build_heterogeneity_panel.R)
# Output: drought_agreement_slide.tex (see --out below)
#
# Run from this folder, on a compute node:
#   Rscript 02_plot_drought_agreement.R
# ==============================================================================

# -------------
# Packages
# -------------

library(dplyr)

# ----------
# Paths
# ----------

# The drought het panel
PANEL <- "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/reg_panels/drought_het_panel.rds"
# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("drought")


# -----------------------
# Dry side of SPI-12
# -----------------------

# One row per admin unit-year (the panel repeats them for each age group), where both products have SPI-12
# era5 and chirps are each product's dry side minus the unit's own average
d <- readRDS(PANEL) %>%
  distinct(iso, admin_code, year, era5_dry = spi12_dry, chirps_dry = spi12_dry_CHIRPS) %>%
  filter(!is.na(era5_dry), !is.na(chirps_dry)) %>%
  group_by(admin_code) %>%
  mutate(era5 = era5_dry - mean(era5_dry), chirps = chirps_dry - mean(chirps_dry)) %>%
  ungroup()

# Agreement for a group of rows: ERA5-Land dry years, share also dry with CHIRPS, corr within admin unit
agreement <- function(x) x %>% summarise(
  dry = sum(era5_dry > 1),
  also = 100 * mean(chirps_dry[era5_dry > 1] > 1),
  corr = cor(era5, chirps))

# Every country with at least 100 ERA5-Land dry years, most first, then all
by_country <- d %>% group_by(iso) %>% agreement() %>% filter(dry >= 100) %>% arrange(desc(dry))
all <- agreement(d) %>% mutate(iso = "all countries")
print(as.data.frame(bind_rows(by_country, all)), digits = 2)


# ----------
# Table
# ----------

# Rows in the heavy-day table's format, a line before the all-countries row
row <- function(r) sprintf("%s & %s & %.0f\\%% & %.2f \\\\", r$iso, format(r$dry, big.mark = ","), r$also, r$corr)
lines <- c("\\begin{tabular}{l rrr}", "\\toprule",
           " & ERA5-Land dry admin unit-years & also dry with CHIRPS & correlation within admin unit \\\\",
           "\\midrule",
           sapply(seq_len(nrow(by_country)), function(i) row(by_country[i, ])),
           "\\midrule", row(all), "\\bottomrule", "\\end{tabular}")
writeLines(lines, file.path(OUT, "drought_agreement_slide.tex"))
message("wrote ", file.path(OUT, "drought_agreement_slide.tex"))
