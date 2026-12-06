# ==============================================================================
# 3g_add_hand_extra_dims.R
#
# Add HAND, impervious surface, landslide susceptibility and travel time to care
#
# These vars are fixed over time and merge by country and admin unit:
#
#  - hand_pop_lt_5m, hand_pop_lt_10m, hand_pop_lt_20m: share of people living
#      less than 5, 10 and 20 m above the nearest river (HAND, people spread
#      evenly over the 30 m cells of their LandScan 2011 cell)
#  - impervious_pct: % of the ground covered by roofs, roads and pavement
#      around the average person (GMIS 2010), impervious_coverage: share of
#      people in cells GMIS could see (clouds, Landsat gaps)
#  - landslide_pop_high: share of people in high or very high landslide
#      susceptibility (NASA, Stanley and Kirschbaum 2017)
#  - tt_motor_min, tt_walk_min: minutes to the nearest hospital or clinic for
#      the average person, by car and on foot (Weiss et al. 2020, about 2019)
#
# Input:  heterogeniety_data/elevation_data/hand/output/, impervious/,
#           landslide/ and travel_time/ (one CSV per boundary source or shard)
#         combined_panel/03_panel_full.csv
# Output: combined_panel/03_panel_full.csv (same rows, vars added)
# ==============================================================================

# ---------------
# Packages
# ---------------

library(dplyr)
library(readr)


# ---------------
# Paths
# ---------------

# Run from the panel_build folder
build_dir <- getwd()
source(file.path(build_dir, "paths.R"))

panel_file <- full_panel_file


# ---------------
# Variables
# ---------------

# Vars added to the panel
added_vars <- c("hand_pop_lt_5m", "hand_pop_lt_10m", "hand_pop_lt_20m",
                "impervious_pct", "impervious_coverage", "landslide_pop_high",
                "tt_motor_min", "tt_walk_min")


# --------------------
# Read the 4 sources
# --------------------

# All CSVs of one source stacked, read as text (ID types differ across sources)
read_source <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop("No files in ", dir, call. = FALSE)
  bind_rows(lapply(files, read_csv, show_col_types = FALSE, col_types = cols(.default = "c")))
}

# HAND: the elevation pipeline's columns, with the height above the nearest
# river in place of the elevation
hand <- read_source(hand_dir, "_admin_elevation_exposure.*\\.csv$") %>%
  transmute(iso, admin_id,
            hand_pop_lt_5m = as.numeric(share_pop_elev_lt_5m),
            hand_pop_lt_10m = as.numeric(share_pop_elev_lt_10m),
            hand_pop_lt_20m = as.numeric(share_pop_elev_lt_20m))

# Impervious surface (GMIS)
impervious <- read_source(impervious_dir, "_admin_impervious.*\\.csv$") %>%
  transmute(iso, admin_id,
            impervious_pct = as.numeric(impervious_pop_mean_pct),
            impervious_coverage = as.numeric(pop_share_with_gmis))

# Landslide susceptibility
landslide <- read_source(landslide_dir, "_admin_landslide\\.csv$") %>%
  transmute(iso, admin_id, landslide_pop_high = as.numeric(landslide_pop_high))

# Travel time to care
travel <- read_source(travel_time_dir, "_admin_travel_time\\.csv$") %>%
  transmute(iso, admin_id,
            tt_motor_min = as.numeric(tt_motor_min),
            tt_walk_min = as.numeric(tt_walk_min))


# ------------------
# Add to panel
# ------------------

# The full panel, IDs as text so they match the source files
panel <- read_csv(panel_file, show_col_types = FALSE,
                  col_types = cols(.default = col_character()))

# Drop the vars first so a rerun does not duplicate columns.
# The values repeat on every year and age group row
updated <- panel %>%
  select(-any_of(added_vars)) %>%
  left_join(hand, by = c("iso", "admin_id")) %>%
  left_join(impervious, by = c("iso", "admin_id")) %>%
  left_join(landslide, by = c("iso", "admin_id")) %>%
  left_join(travel, by = c("iso", "admin_id"))

# Stop if a source had a unit twice (the join would have added rows)
stopifnot(nrow(updated) == nrow(panel))

# Share of admin units without a value, by country, in the log
units <- distinct(updated, iso, admin_id, across(all_of(c("hand_pop_lt_5m", "tt_motor_min"))))
print(units %>% group_by(iso) %>%
        summarise(units = n(), no_hand = sum(is.na(hand_pop_lt_5m)), no_travel = sum(is.na(tt_motor_min))) %>%
        filter(no_hand > 0 | no_travel > 0), n = Inf)

write_csv(updated, panel_file, na = "")
message("Updated panel: ", panel_file)
