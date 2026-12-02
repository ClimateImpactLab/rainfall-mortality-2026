#========================================================================================#
#' Unit-level cross-section of the drought heterogeneity variables
#'
#' Collapses Marine's drought reg panel (admin unit x year x age group) to one row
#' per admin unit with its het vars, so the vulnerability indices can be built
#' without loading the panel. The het vars are fixed in time; this checks that.
#'
#' Sample: as in Marine's 2_analysis/drought/global_annual/02_heterogeneity_regs.R
#' (main spec): rows with spi12_dry and the precip poly at t, t-1, t+1 and both
#' temp terms. in_sample = the unit has at least one such row.
#' Income: log_gdppc = log_gdppc_2000_2010 (Kummu, her default).
#'
#' Input:   panel_update/reg_panels/drought_het_panel.rds
#' Outputs: /scratch/midway3/tbearpark/vulnerability_index/drought/
#'            units.rds, units.csv          one row per admin_code
#'            coverage_by_country.csv       share missing by country x variable
#'
#' Run: sbatch 2_analysis/index/00_unit_cross_section.sbatch
#========================================================================================#

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
})

PANEL_FILE <- file.path(
  "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
  "panel_update/reg_panels/drought_het_panel.rds"
)
OUT_DIR <- "/scratch/midway3/tbearpark/vulnerability_index/drought"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# The 7 index variables (PLAN.md), plus SPAM irrigation as a check on irrigated_share
HET_VARS <- c("log_gdppc", "urban_share", "baseline_prcp_mm", "baseline_prcp_cv",
              "cropland_share", "rainfed_share_land", "irrigated_share")
EXTRA_VARS <- c("irrigated_share_spam")
ID_VARS <- c("admin_code", "iso", "country_group", "adm1_code")

# Regression terms that define the sample (Marine's main spec: spi12_dry, ERA5-Land)
WHEN <- c("", "_lag1", "_lead1")
CLIMATE <- c(paste0("spi12_dry", WHEN),
             as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0)),
             "tavg_1", "tavg_2")

# ---------------------------------------------------------------------------
# 1. Read, keep the columns we need
# ---------------------------------------------------------------------------
t0 <- Sys.time()
panel <- readRDS(PANEL_FILE)
message("panel: ", format(nrow(panel), big.mark = ","), " rows, ", ncol(panel), " columns (",
        round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s to read)")
message("columns: ", paste(names(panel), collapse = ", "))

panel <- mutate(panel, log_gdppc = log_gdppc_2000_2010)

needed <- c(ID_VARS, "year", "agegroup", CLIMATE, HET_VARS, EXTRA_VARS)
missing_vars <- setdiff(needed, names(panel))
if (length(missing_vars)) stop("panel is missing: ", paste(missing_vars, collapse = ", "))

rows <- panel |>
  select(all_of(needed)) |>
  mutate(full_climate = if_all(all_of(CLIMATE), \(x) !is.na(x)))
rm(panel); invisible(gc())

message("rows with every climate term: ", format(sum(rows$full_climate), big.mark = ","),
        " of ", format(nrow(rows), big.mark = ","))

# ---------------------------------------------------------------------------
# 2. Check the het vars and IDs really are fixed within a unit
# ---------------------------------------------------------------------------
FIXED <- c("iso", "country_group", "adm1_code", HET_VARS, EXTRA_VARS)
not_fixed <- rows |>
  distinct(admin_code, across(all_of(FIXED))) |>
  group_by(admin_code) |>
  summarise(across(all_of(FIXED), \(x) n_distinct(x[!is.na(x)]) > 1), .groups = "drop") |>
  summarise(across(all_of(FIXED), sum)) |>
  pivot_longer(everything(), names_to = "var", values_to = "units_with_several_values") |>
  filter(units_with_several_values > 0)
if (nrow(not_fixed)) {
  message("WARNING: these vars vary within some units (first non-missing value kept):")
  print(not_fixed)
} else {
  message("check: IDs and het vars are constant within admin_code")
}

# ---------------------------------------------------------------------------
# 3. Collapse to one row per unit
# ---------------------------------------------------------------------------
units <- rows |>
  group_by(admin_code) |>
  summarise(
    across(all_of(FIXED), \(x) first(na.omit(x))),
    in_sample = any(full_climate),
    first_year = if (in_sample) min(year[full_climate]) else NA,
    last_year = if (in_sample) max(year[full_climate]) else NA,
    n_years = n_distinct(year[full_climate]),
    n_obs = sum(full_climate),
    .groups = "drop"
  )
stopifnot(!anyDuplicated(units$admin_code))

message("\nunits: ", nrow(units), " (", sum(units$in_sample), " in the reg sample), ",
        n_distinct(units$iso[units$in_sample]), " countries, ",
        n_distinct(units$country_group[units$in_sample]), " country groups")
message("reg sample obs (unit x year x age): ", format(sum(units$n_obs), big.mark = ","))

saveRDS(units, file.path(OUT_DIR, "units.rds"))
write_csv(units, file.path(OUT_DIR, "units.csv"))
message("wrote ", file.path(OUT_DIR, "units.rds"))

# ---------------------------------------------------------------------------
# 4. Coverage (reg-sample units): units per country, share missing by variable
# ---------------------------------------------------------------------------
s <- filter(units, in_sample)
VARS <- c(HET_VARS, EXTRA_VARS)

message("\nshare of reg-sample units missing each variable:")
s |>
  summarise(across(all_of(VARS), \(x) mean(is.na(x)))) |>
  pivot_longer(everything(), names_to = "var", values_to = "share_missing") |>
  mutate(share_missing = round(share_missing, 3)) |>
  print(n = Inf)

message("\nunits with all 7 index vars: ", sum(complete.cases(s[HET_VARS])), " of ", nrow(s))

cov <- s |>
  group_by(iso, country_group) |>
  summarise(units = n(), years = paste0(min(first_year), "-", max(last_year)),
            all_7 = sum(complete.cases(pick(all_of(HET_VARS)))),
            across(all_of(VARS), \(x) round(mean(is.na(x)), 2)),
            .groups = "drop") |>
  arrange(desc(units))
write_csv(cov, file.path(OUT_DIR, "coverage_by_country.csv"))

message("\nunits per country and share missing (only vars with any missing shown):")
print(select(cov, iso, country_group, units, years, all_7, where(\(x) is.numeric(x) && any(x > 0))),
      n = Inf, width = Inf)

message("\ndone in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
