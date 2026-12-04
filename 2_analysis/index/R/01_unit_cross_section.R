#========================================================================================#
#' Step 0: one row per admin unit with the hazard's heterogeneity variables (VI_HAZARD; config in
#' hazards/<hazard>.R), so the indices can be built without loading the panel. The het vars are
#' fixed in time; this checks that.
#'
#' Sample: rows with the hazard's treatment and lagged controls at t, t-1, t+1 and both temp
#' terms (SAMPLE_TERMS; drought: spi12_dry and the precip poly, as Marine's main spec).
#' in_sample = the unit has at least one such row. Also tavg_mean, the unit's annual mean temperature.
#'
#' Input:   the hazard's panel (PANEL_FILE)
#' Output:  SCRATCH/units.rds, one row per admin_code (coverage by country is printed to the log)
#'
#' Run: sbatch 2_analysis/index/slurm/0_unit_cross_section.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")

OUT_DIR <- SCRATCH

# The index variables (hazard config; tavg_mean is computed below from tavg_1), plus extra
# unit-level columns kept for checks
HET_VARS <- setdiff(VARS$var, "tavg_mean")
ID_VARS <- c("admin_code", "iso", "country_group", "adm1_code")

# Regression terms that define the sample (hazard config: the treatment and lagged controls at
# t, t-1, t+1, and temperature)
CLIMATE <- SAMPLE_TERMS

# ---------------------------------------------------------------------------
# 1. Read, keep the columns we need
# ---------------------------------------------------------------------------
t0 <- Sys.time()
panel <- prep_units_panel(prep_panel(readRDS(PANEL_FILE)))
message("panel: ", format(nrow(panel), big.mark = ","), " rows, ", ncol(panel), " columns (",
        round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s to read)")
message("columns: ", paste(names(panel), collapse = ", "))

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
    # Annual mean temperature (C), averaged over the unit's sample years.
    # tavg_1 is the year's sum of daily mean temperature, so / days in the year.
    tavg_mean = mean((tavg_1 / (365 + (year %% 4 == 0 & (year %% 100 != 0 | year %% 400 == 0))))[full_climate & agegroup == first(agegroup)]),
    .groups = "drop"
  )
stopifnot(!anyDuplicated(units$admin_code))

message("\nunits: ", nrow(units), " (", sum(units$in_sample), " in the reg sample), ",
        n_distinct(units$iso[units$in_sample]), " countries, ",
        n_distinct(units$country_group[units$in_sample]), " country groups")
message("reg sample obs (unit x year x age): ", format(sum(units$n_obs), big.mark = ","))

saveRDS(units, file.path(OUT_DIR, "units.rds"))
message("wrote ", file.path(OUT_DIR, "units.rds"))

# ---------------------------------------------------------------------------
# 4. Coverage (reg-sample units): units per country, share missing by variable
# ---------------------------------------------------------------------------
s <- filter(units, in_sample)
CHECK_VARS <- c(HET_VARS, "tavg_mean", EXTRA_VARS)

message("\nshare of reg-sample units missing each variable:")
s |>
  summarise(across(all_of(CHECK_VARS), \(x) mean(is.na(x)))) |>
  pivot_longer(everything(), names_to = "var", values_to = "share_missing") |>
  mutate(share_missing = round(share_missing, 3)) |>
  print(n = Inf)

message("\nunits with all ", length(HET_VARS), " index vars (before tavg_mean): ", sum(complete.cases(s[HET_VARS])), " of ", nrow(s))

cov <- s |>
  group_by(iso, country_group) |>
  summarise(units = n(), years = paste0(min(first_year), "-", max(last_year)),
            all_vars = sum(complete.cases(pick(all_of(HET_VARS)))),
            across(all_of(CHECK_VARS), \(x) round(mean(is.na(x)), 2)),
            .groups = "drop") |>
  arrange(desc(units))

message("\nunits per country and share missing (only vars with any missing shown):")
print(select(cov, iso, country_group, units, years, all_vars, where(\(x) is.numeric(x) && any(x > 0))),
      n = Inf, width = Inf)

message("\ndone in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
