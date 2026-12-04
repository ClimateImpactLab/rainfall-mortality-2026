# ============================================================================
# 02_select_subsample.R
#
# Which admin units are in each subsample profile: poor, dense, urban and wet
# places (like Mumbai), where a heavy precip day is expected to do most harm

# Every combination of 2 cutoffs on income, urban share, density and annual
# precip (16 profiles) -  profile 12 is the Wet Urban Poor profile presented in 
# CIL Seminar on Dec 3rd 2026. 
# Two versions: income of the admin unit itself (own_income, main), or averaged 
# to its ADM1 (adm1_income)
#
# Output: in output/data/extreme_precip/global-annual/subsample/:
# which admin units are in each profile (read by 03_regs.R --groups=subsample),
# the cutoffs, and each profile's descriptives and countries
#
# Run from this folder, on a compute node, before 03_regs.R --groups=subsample:
#   Rscript 02_select_subsample.R
# ============================================================================

# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# --------------------------
# One row per admin unit
# --------------------------

# The variables of the profiles, fixed per admin unit
# Population: GHSL 2010 where there is one, otherwise the panel's mean

unit_vars <- function(panel) {
  
  # GHSL 2010 population of each admin unit
  ghsl_pop <- read_csv(ghsl_density_file, show_col_types = FALSE, col_types = cols(admin_id = col_character())) %>%
    distinct(admin_code, ghsl_pop = ghsl2010_population)
  
  # Mean total population over the panel years (all ages)
  panel_pop <- panel %>% group_by(admin_code, year) %>%
    summarize(pop = sum(population), .groups = "drop") %>%
    group_by(admin_code) %>% 
    summarize(panel_pop = mean(pop), years = n(), .groups = "drop")
  
  # 100+ mm days (ERA5-Land) over the panel years, for the descriptives
  heavy <- panel %>% distinct(admin_code, year, era5_days100)  %>% 
  group_by(admin_code) %>%
    summarize(days100 = sum(era5_days100, na.rm = TRUE), .groups = "drop")
  
  # The admin unit's own variables
  units <- panel %>% 
    distinct(admin_code, iso, adm1_code, urban_share, pop_density, 
             log_gdppc, baseline_prcp_mm, wettest_day_mm)
  units %>% left_join(ghsl_pop, by = "admin_code") %>%
    left_join(panel_pop, by = "admin_code") %>% 
    left_join(heavy, by = "admin_code") %>%
    mutate(pop = coalesce(ghsl_pop, panel_pop)) %>%
    
    # Kummu income averaged over the ADM1's admin units, weighted by population
    group_by(adm1_code) %>% 
    mutate(adm1_kummu = weighted.mean(exp(log_gdppc), pop, na.rm = TRUE)) %>% 
    ungroup()
}


# --------------------------
# Cutoffs and membership
# --------------------------

# The cutoffs of every profile, one row each: 
# income (Kummu, 2000-2010, $) <= its p30 or median across admin units
# urban share >= 50% or 70%
# density >= 5,000 or 10,000 people per km2 where people live
# the admin unit's own annual precip >= 1,000 or 1,500 mm

cutoffs <- function(u) {
  # Kummu income percentiles across admin units, own or ADM1 income
  inc <- function(q) round(quantile(exp(u$log_gdppc), q, na.rm = TRUE))
  inc_k1 <- function(q) round(quantile(u$adm1_kummu, q, na.rm = TRUE))
  own_income <- expand.grid(income = c(inc(0.3), inc(0.5)), urban = c(50, 70),
                            size = c(5000, 10000), rain = c(1000, 1500))
  adm1_income <- expand.grid(income = c(inc_k1(0.3), inc_k1(0.5)), urban = c(50, 70),
                             size = c(5000, 10000), rain = c(1000, 1500))
  bind_rows(
    tibble(version = "own_income", profile = seq_len(nrow(own_income)), own_income),
    tibble(version = "adm1_income", profile = seq_len(nrow(adm1_income)), adm1_income))
}

# In or out of one profile, for every admin unit (missing variable = out)
membership <- function(u, cut) {
  income <- if (cut$version == "adm1_income") u$adm1_kummu else exp(u$log_gdppc)
  inside <- income <= cut$income & u$urban_share >= cut$urban & u$pop_density >= cut$size & u$baseline_prcp_mm >= cut$rain
  tibble(admin_code = u$admin_code, version = cut$version, profile = cut$profile, in_profile = inside %in% TRUE)
}


# -----------------------------
# Profiles and descriptives
# -----------------------------

# Every admin unit's variables, the cutoffs, and who is in each profile
panel <- load_panel()
u <- unit_vars(panel)
cuts <- cutoffs(u)
profiles <- bind_rows(lapply(seq_len(nrow(cuts)), function(i) membership(u, cuts[i, ])))

# Descriptives in and out of each profile
d <- profiles %>% left_join(u, by = "admin_code")
descriptives <- d %>% group_by(version, profile, in_profile) %>%
  summarize(admin_units = n(), countries = n_distinct(iso), 
            population_m = sum(pop, na.rm = TRUE) / 1e6,
            median_years = median(years), days100 = sum(days100, na.rm = TRUE),
            median_urban_share = median(urban_share, na.rm = TRUE), 
            median_density = median(pop_density, na.rm = TRUE),
            median_gdppc = median(exp(log_gdppc), na.rm = TRUE),
            median_rain_mm = median(baseline_prcp_mm, na.rm = TRUE),
            median_wettest_day_mm = median(wettest_day_mm, na.rm = TRUE), .groups = "drop")

# Which countries make up each profile
countries <- d %>% filter(in_profile) %>% 
  group_by(version, profile, iso) %>%
  summarize(admin_units = n(), days100 = sum(days100, na.rm = TRUE), .groups = "drop") %>%
  group_by(version, profile) %>%
  mutate(share_units = admin_units / sum(admin_units), share_days100 = days100 / sum(days100)) %>%
  arrange(version, profile, desc(admin_units))

# Save, and print the size of each profile
write_csv(profiles, file.path(subsample_dir, "profiles.csv"))
write_csv(cuts, file.path(subsample_dir, "profile_cutoffs.csv"))
write_csv(descriptives, file.path(subsample_dir, "profile_descriptives.csv"))
write_csv(countries, file.path(subsample_dir, "profile_countries.csv"))
print(as.data.frame(filter(descriptives, in_profile) %>% select(version, profile, admin_units, countries, population_m, days100)), digits = 3)
message("wrote profiles.csv, profile_cutoffs.csv, profile_descriptives.csv, profile_countries.csv in ", subsample_dir)
