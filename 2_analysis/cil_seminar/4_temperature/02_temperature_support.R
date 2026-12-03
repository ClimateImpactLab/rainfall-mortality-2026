# ==============================================================================
# 02_temperature_support.R
#
# Where our temperature data are: how many admin unit-days fall at each daily
# mean temperature (1 C bins), over each country's years in the panel, to see
# how far the temperature response can be read before it is extrapolated.
# One country (climate folder) per array task.
#
# Daily mean temperature: ERA5-Land, population-weighted over the admin unit
# (tmean_pop_p1 in the daily climate files, as in the panel's temperature
# terms). Years: the years the country has in the full panel.
#
# Input:  the daily ERA5-Land files of each country
#         (1_data/climate_data/climate_aggregation_global/era5land_admin/
#         shapefiles_current.csv lists the folders) and the full panel (years)
# Output: output/data/temperature_response/, one support csv per country
#
# Run on a compute node:
#   sbatch run_02_temperature_support.sbatch
# ==============================================================================

# -------------
# Packages
# -------------

library(data.table)


# --------------
# Paths
# --------------

# The repo of whoever runs the script, 3 levels above this folder
REPO <- normalizePath("../../..")
MAPS <- file.path(REPO, "1_data/climate_data/climate_aggregation_global/era5land_admin/shapefiles_current.csv")
PANEL <- "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/combined_panel/03_panel_full.rds"
OUT <- file.path(REPO, "output/data/temperature_response")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# The climate folder of this task (Rwanda is outside the panel)
maps <- fread(MAPS)[country != "RWA"]
code <- maps$country[as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0")) + 1]
folder <- file.path(maps$climate_folder[maps$country == code], "daily")


# ------------------
# Years in the panel
# ------------------

# The country's panel years
EUROPE <- c("AUT", "BEL", "BGR", "CHE", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "GBR", "GRC", "HRV", "HUN",
            "IRL", "ISL", "ITA", "LIE", "LTU", "LUX", "LVA", "MKD", "MLT", "MNE", "NLD", "NOR", "POL", "PRT", "ROU",
            "SVK", "SVN", "SWE", "TUR")
isos <- if (code == "EU") EUROPE else if (code == "BRA_STABLE") "BRA" else code
years <- unique(as.data.table(readRDS(PANEL))[iso %in% isos, year])


# ------------------------------
# Admin unit-days per 1 C bin
# ------------------------------

# The country's daily files for its panel years, each day's temperature
# floored to its 1 C bin, then the days counted per bin over all years
files <- list.files(folder, pattern = "_daily_[0-9]{4}\\.csv$", full.names = TRUE)
files <- files[as.integer(sub(".*_daily_([0-9]{4})\\.csv$", "\\1", files)) %in% years]
bins <- rbindlist(lapply(files, function(f) {
  t <- fread(f, select = "tmean_pop_p1")$tmean_pop_p1
  data.table(bin = floor(t[!is.na(t)]))[, .(n = .N), by = bin]
}))[, .(n = sum(n)), by = bin][order(bin)]
bins[, country := code]
fwrite(bins, file.path(OUT, paste0("support_", code, ".csv")))
message(code, ": ", length(files), " years, ", sum(bins$n), " admin unit-days, ", min(bins$bin), " to ", max(bins$bin), " C")
