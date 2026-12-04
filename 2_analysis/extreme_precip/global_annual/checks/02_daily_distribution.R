# ============================================================================
# checks/02_daily_distribution.R
#
# Distribution of daily rainfall in each product, for the whole sample and by
# country (min, p1, p10, p25, median, p75, p90, p99, max), to put the 100,
# 200 and 300 mm days in context. Every day of the regression sample with
# both products, dry days included.
#
# 2 steps:
#  1. one country per task: days counted in 0.1 mm bins
#  2. --combine=yes: all countries added up, and the percentiles read off
#
# Options (--task, --combine): see "Options and paths" below.
#
# Output: the day counts per country in checks/distribution/, and one table
# per product in tables/ (output/data/extreme_precip/global-annual/)
#
# Run from the global_annual folder:
#   sbatch --array=1-20 checks/run_checks.sbatch distribution
#   Rscript checks/02_daily_distribution.R --combine=yes   (on a compute node)
# ============================================================================

# ---------------
# Packages
# ---------------

library(dplyr)
library(data.table)

# ----------------------
# Options and paths
# ----------------------

# need: het_panel_file, results_dir, tables_dir
source("paths.R")

# Options:
#  - task: which country to count (one per Slurm task, numbered from 1)
#  - combine=yes: add up all countries' counts and compute the percentiles,
#    once every task is done
args <- commandArgs(trailingOnly = TRUE)

# Where the day counts are saved, one csv per country
dist_dir <- file.path(results_dir, "checks", "distribution")
dir.create(dist_dir, recursive = TRUE, showWarnings = FALSE)


# -------------------------------------
# One country: days per 0.1 mm bin
# -------------------------------------

count_country <- function(task) {
  
  # Panel build files: each country's folder of daily files in each product,
  # and which admin unit each climate region belongs to
  build_dir <- "../../../1_data/panel_build"
  source(file.path(build_dir, "paths.R"), local = TRUE)
  source(file.path(build_dir, "climate_inputs.R"), local = TRUE)
  codes <- intersect(climate_maps$country, chirps_maps$country)
  code <- codes[task]
  message("country ", code)

  # The sample: admin unit-years with both products
  sample <- readRDS(het_panel_file) %>%
    filter(!is.na(prcp_poly_3), !is.na(prcp_poly_3_CHIRPS), !is.na(era5_days100), !is.na(chirps_days100)) %>%
    distinct(admin_code, year = as.integer(year))

  # One product's daily population-weighted rainfall for one year, in mm
  read_day <- function(maps, y) {
    path <- list.files(file.path(maps$climate_folder[maps$country == code], "daily"),
                       pattern = paste0("_daily_", y, "\\.csv$"), full.names = TRUE)
    if (length(path) != 1) stop(code, ": no daily file for ", y, call. = FALSE)
    fread(path, select = c("date", "region_id", "prcp_pop_p1"), colClasses = list(character = "region_id"))
  }

  # Each climate region's admin unit, from the crosswalk, or from the region
  # id where the climate regions are the admin units themselves
  region_unit <- function(regions) {
    old <- crosswalk %>% filter(climate_country == code) %>% 
      transmute(region_id, admin_code = paste(iso, admin_id, sep = "_"))
    new <- country_files %>% filter(climate_country == code)
    
    new <- if (nrow(new) == 1) tibble(region_id = regions, admin_code = paste(new$iso, substring(regions, nchar(code) + 2L), sep = "_")) else NULL
    as.data.table(bind_rows(old, new) %>%
                    filter(region_id %in% regions) %>% distinct())
  }

  # Each year: count the days at each 0.1 mm of daily rainfall, both products, n the sample's regions
  # (bin 1234 = days with 123.4 to 123.5 mm). 
  # Counts instead of every day keep it small, and the percentiles can be read off them exactly
  years <- intersect(1981:2025, sample$year)
  
  counts <- rbindlist(lapply(years, function(y) {
    
    d <- merge(read_day(climate_maps, y)[, .(date, region_id, era5land = prcp_pop_p1)],
               read_day(chirps_maps, y)[, .(date, region_id, chirps = prcp_pop_p1)], by = c("region_id", "date"))
    
    keep <- merge(region_unit(unique(d$region_id)), as.data.table(sample)[year == y], by = "admin_code")
    d <- d[region_id %in% keep$region_id]
    
    long <- melt(d, id.vars = c("region_id", "date"), measure.vars = c("era5land", "chirps"),
                 variable.name = "product", value.name = "mm")[!is.na(mm)]
    long[, .(n = .N), by = .(product, bin = as.integer(floor(mm * 10)))]
  }))

  # All years added up, then saved
  counts <- counts[, .(n = sum(n)), by = .(product, bin)][, country := sub("_STABLE", "", code)]
  out_file <- file.path(dist_dir, paste0("dist_", code, ".csv"))
  fwrite(counts, out_file)
  message("wrote ", out_file, ": ", sum(counts$n) / 2, " admin unit-days")
}


# ------------------------------
# All countries: percentiles
# ------------------------------

# Percentiles in the tables, besides the min and max
probs <- c(0.01, 0.10, 0.25, 0.50, 0.75, 0.90, 0.99)

# Percentiles of one group's days from its bin counts:
# the first bin where the cumulative share of days reaches each probability
group_row <- function(b) {
  b <- b[order(bin)]
  cum <- cumsum(b$n) / sum(b$n)
  q <- sapply(probs, function(p) b$bin[which(cum >= p)[1]]) / 10
  c(days = sum(b$n), min = min(b$bin) / 10, q, max = max(b$bin) / 10)
}

# One table per product: all countries together, then each country, with the 
# number of days in millions and the amounts in mm
combine <- function() {
  counts <- rbindlist(lapply(list.files(dist_dir, pattern = "^dist_.*\\.csv$", full.names = TRUE), fread))
  mm <- function(x) ifelse(x < 10, sprintf("%.1f", x), sprintf("%.0f", x))
  for (p in c("era5land", "chirps")) {
    b <- counts[product == p]
    rows <- rbind(c(group = "All", group_row(b[, .(n = sum(n)), by = bin])),
                  do.call(rbind, lapply(sort(unique(b$country)), function(k) c(group = k, group_row(b[country == k])))))
    t <- as.data.frame(rows, stringsAsFactors = FALSE)
    num <- lapply(t[-1], as.numeric)
    lines <- paste0(t$group, " & ", sprintf("%.1f", num$days / 1e6), " & ",
                    do.call(paste, c(lapply(num[-1], mm), sep = " & ")), " \\\\")
    writeLines(lines, file.path(tables_dir, paste0("daily_distribution_", p, ".tex")))
    cat("\n", p, "\n")
    print(t, row.names = FALSE)
  }
  message("wrote tables/daily_distribution_*.tex")
}


# ------------
# Run
# ------------

# One country with --task, all countries with --combine=yes
task <- sub("--task=", "", args[grepl("^--task=", args)])
if (length(task) == 1) count_country(as.integer(task))
if (any(args == "--combine=yes")) combine()
