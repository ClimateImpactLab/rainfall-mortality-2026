library(dplyr)

panel <- readRDS("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/combined_panel/new_mortality_panel_urban.rds")

# Variables that change over time: take the first observed year (as unit_components() does)
tv <- c("urban_share", "kummu_loggdppc", "kummu_lowinc_share", "loggdppc_adm1")
# Variables that should be fixed per unit
ti <- c("loggdppc_adm1_avg", "lr_prcp_ERA5LAND_adm1_avg", "lr_tavg_ERA5LAND_adm1_avg",
        "kummu_loggdppc_avg_2010_2024", "kummu_lowinc_avg_2010_2024", "kummu_admin_fallback",
        "elev_median_m", "elev_pop_median_m", "share_area_elev_lt_10m",
        "share_pop_elev_lt_5m", "share_pop_elev_lt_10m", "share_pop_elev_lt_20m",
        "panel_pop_density", "landscan2011_pop_density", "ghsl2010_pop_pop_density")

unit_years <- panel |>
  distinct(iso, admin_id, year, .keep_all = TRUE) |>   # age groups repeat the covariates
  select(iso, admin_id, year, all_of(c(tv, ti))) |>
  arrange(iso, admin_id, year)

# Check the "fixed" variables really are fixed within a unit
unit_years |>
  group_by(iso, admin_id) |>
  summarise(across(all_of(ti), \(x) n_distinct(na.omit(x))), .groups = "drop") |>
  summarise(across(all_of(ti), \(x) sum(x > 1))) |>
  print(width = Inf)   # should be all zeros

xs <- unit_years |>
  group_by(iso, admin_id) |>
  summarise(
    first_year = min(year), last_year = max(year), n_years = n_distinct(year),
    across(all_of(tv), \(x) first(na.omit(x)), .names = "{.col}_first"),
    across(all_of(ti), \(x) first(na.omit(x))),
    .groups = "drop"
  )

saveRDS(xs, "/scratch/midway3/tbearpark/unit_cross_section.rds")