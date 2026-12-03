# ============================================================================
# paths.R
#
# Input and output paths of the extreme precip scripts, set once here
# Run the scripts from this folder
# ============================================================================

# The mortality panel from 1_data/panel_build: deaths, population,
# temperature, wind, the precip poly of both products, urban shares and
# building cover (read by 01)
panel_file <- "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/combined_panel/03_panel_full.rds"

# Climate files made by 01 and the bins scripts (wettest day, daily measures,
# rain bins)
het_panel_dir <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND/precip_heterogeneity"

# Reg-ready panel, one row per admin unit x year x age group (made by 01,
# read by every reg script), next to the full panel
het_panel_file <- "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/reg_panels/precip_het_panel.rds"

# Per admin unit: 1981-2010 annual rainfall in ERA5-Land and CHIRPS and their
# ratio (from the rain gauge check in lit_review/reports/rain_station_check),
# for --groups=ratio
era5_chirps_ratio_file <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/station_check/units_era5land_vs_chirps_1981_2010.csv"

# Drought heterogeneity panel (same mortality data), for the mortality drift
# check in checks/05_drift_checks.R
drought_het_panel_file <- "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/reg_panels/drought_het_panel.rds"

# GHSL 2010 population per admin unit, for the population cutoff of the
# subsample profiles (02)
ghsl_density_file <- "/project/cil/gcp/estimation/rainfall-mortality/heterogeniety_data/pop_density/current_boundaries/ghsl_density.csv"

# Per admin unit, one CSV per source and shard (from 1_data/heterogeniety_data/
# 1_data_cleaning): HAND (height above nearest drainage), GMIS impervious
# surface, landslide susceptibility and travel time to care (read by 01)
hand_dir <- "/project/cil/gcp/estimation/rainfall-mortality/heterogeniety_data/elevation_data/hand/output"
impervious_dir <- "/project/cil/gcp/estimation/rainfall-mortality/heterogeniety_data/impervious"
landslide_dir <- "/project/cil/gcp/estimation/rainfall-mortality/heterogeniety_data/landslide"
travel_time_dir <- "/project/cil/gcp/estimation/rainfall-mortality/heterogeniety_data/travel_time"

# Reg results (made by 03), one folder per kind of run: pooled, heterogeneity
# terciles, subsample profiles and rank gradients.
# In the output folder of the repo of whoever runs the scripts (the path is
# from this folder, 3 levels below the repo)
results_dir <- normalizePath("../../../output/data/extreme_precip/global-annual", mustWork = FALSE)
pooled_dir <- file.path(results_dir, "pooled")
het_dir <- file.path(results_dir, "heterogeneity")
subsample_dir <- file.path(results_dir, "subsample")
gradient_dir <- file.path(results_dir, "gradient")

# Days per year in each precip bin (bins/01) and the bin regs (bins/02)
rain_bins_dir <- file.path(results_dir, "rain_bins")
bins_dir <- file.path(results_dir, "bins")

# Figures and tables for the notes and slides
figures_dir <- file.path(results_dir, "figures")
tables_dir <- file.path(results_dir, "tables")

# Make the output folders if they don't exist
for (dir in c(het_panel_dir, results_dir, pooled_dir, het_dir, subsample_dir, gradient_dir, rain_bins_dir, bins_dir, figures_dir, tables_dir)) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
}
