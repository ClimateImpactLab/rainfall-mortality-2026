# ============================================================================
# checks/05_drift_checks.R
#
# 4 checks on the slow drift behind the urbanisation heterogeneity results:
#
#  1. Does heavy rainfall itself drift by urbanisation? Each term of the
#     rainfall cubic on a linear trend for the least urban and middle
#     terciles, relative to the most urban places of the same country, in SDs
#     per decade, in each product
#
#  2. Does mortality drift by urbanisation? How much faster deaths rise in the
#     least urban and middle terciles than in the most urban places of the
#     same country, in % per decade, one Poisson regression per age group.
#     This is the drift test in the slides' appendix
#
#  3. The same mortality test on the drought panel (same mortality data)
#
#  4. Within each tercile, do the admin units whose heavy rainfall rises also
#     see their mortality rise? Each unit's slope of log mortality regressed on
#     its slope of rainfall (both relative to the country x year mean),
#     weighted by deaths
#
# Trends are per decade: (year - 2000) / 10.
#
# Options (--terc_var): see "Options and paths" below.
#
# Output: the drift test of check 2 in tables/ (read by the slides), the
# other checks in checks/ (output/data/extreme_precip/global-annual/)
#
# Run from the global_annual folder:
#   sbatch --mem=24G checks/run_checks.sbatch drift [--terc_var=hand_pop_lt_5m]
# ============================================================================


# ----------------------
# Options and paths
# ----------------------

# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# Where the outputs go
out_dir <- file.path(results_dir, "checks")

# Options:
#  - terc_var = urban_share (default), or any het var
#      the variable whose terciles checks 1 and 4 use, for ex
#      --terc_var=hand_pop_lt_5m
# Checks 2 and 3 always use urban share
TERC_VAR <- get_arg("terc_var", "urban_share")


# -------------------------------------
# 1. Rainfall cubic drift by product
# -------------------------------------

# One row per admin unit-year, both products, with its tercile and the trend of the least urban and middle terciles
p <- readRDS(het_panel_file)
terciles <- bin_groups(p, TERC_VAR)
rain <- p %>% distinct(admin_code, iso, adm1_code, year, across(matches("^prcp_poly_[1-3](_CHIRPS)?$"))) %>%
  inner_join(terciles, by = "admin_code") %>%
  mutate(decade = (year - 2000) / 10, least = (group == "01") * decade, middle = (group == "02") * decade)

# Trend of each cubic term (in units of 100 mm) in SDs per decade, by product
rain_drift <- bind_rows(lapply(c(ERA5_Land = "", CHIRPS = "_CHIRPS"), function(suffix) {
  bind_rows(lapply(1:3, function(k) {
    v <- paste0("prcp_poly_", k, suffix)
    d <- rain[!is.na(rain[[v]]), ]
    d$y <- d[[v]] / 100^k
    m <- feols(y ~ least + middle | admin_code + iso^year, data = d, cluster = ~adm1_code)
    s <- sd(d$y)
    tibble(term = paste0("sum P^", k), tercile = c("least urban", "middle"),
           sd_per_decade = coef(m)[c("least", "middle")] / s, se = se(m)[c("least", "middle")] / s,
           p = pvalue(m)[c("least", "middle")], n_obs = nobs(m))
  }))
}), .id = "product")
# Saved, with the het var in the name if not urban share
write_csv(rain_drift, file.path(out_dir, if (TERC_VAR == "urban_share") "drift_rain_cubic.csv" else paste0("drift_rain_cubic_", TERC_VAR, ".csv")))


# ------------------------------------------------
# 2. Mortality drift on the extreme precip panel
# ------------------------------------------------

# Deaths on year x urban share tercile, with the main FE (admin unit x age, country x year x age),
# log(population) offset, SEs clustered by ADM1, one  reg per age group, all admin units

# The country x year FE take out the common trend, so the least urban and middle terciles
# are measured against the most urban one: how much faster their mortality rises, in % per decade

panel <- load_panel()

d <- inner_join(panel, bin_groups(panel, "urban_share"), by = "admin_code") %>%
  mutate(decade = (year - 2000) / 10, least = (group == "01") * decade, middle = (group == "02") * decade)

drift_test <- bind_rows(lapply(c("1", "2", "3"), function(a) {
  m <- fepois(deaths ~ least + middle | admin_code + iso^year, data = filter(d, agegroup == a),
              offset = ~log(population), cluster = ~adm1_code)
  tibble(agegroup = a, tercile = c("least urban", "middle"), pct_per_decade = 100 * coef(m)[c("least", "middle")],
         se = 100 * se(m)[c("least", "middle")], p = pvalue(m)[c("least", "middle")], n_obs = nobs(m))
}))

# Saved where the slides' table reads it
write_csv(drift_test, file.path(tables_dir, "unit_trends_test.csv"))


# --------------------------------------------
# 3. Mortality drift on the drought panel
# --------------------------------------------

# The drought panel by age group, with its urban share terciles and 
# the trend of the least urban and middle terciles
dr <- readRDS(drought_het_panel_file) %>%
  filter(agegroup %in% c(1, 2, 3), population > 0, !is.na(deaths))

dr_terc <- distinct(dr, admin_code, urban_share) %>%
  mutate(group = cut_k(urban_share, 3, TRUE)) %>% filter(!is.na(group)) %>% select(admin_code, group)
dr <- inner_join(dr, dr_terc, by = "admin_code") %>%
  mutate(decade = (year - 2000) / 10, least = (group == "01") * decade, middle = (group == "02") * decade)

# Mortality trend relative to the most urban places, % per decade, by age
mort_drift <- bind_rows(lapply(c("1", "2", "3"), function(a) {
  m <- fepois(deaths ~ least + middle | admin_code + iso^year, data = filter(dr, as.character(agegroup) == a),
              offset = ~log(population), cluster = ~adm1_code)
  tibble(agegroup = a, tercile = c("least urban", "middle"), pct_per_decade = 100 * coef(m)[c("least", "middle")],
         se = 100 * se(m)[c("least", "middle")], p = pvalue(m)[c("least", "middle")], n_obs = nobs(m))
}))

write_csv(mort_drift, file.path(out_dir, "drift_mortality_drought_panel.csv"))


# -----------------------------------------------------------
# 4. Admin unit slopes of rainfall and mortality, together
# -----------------------------------------------------------

# Slope of y over the years, NA with fewer than 8 years
slope <- function(y, x) {
  ok <- !is.na(y)
  if (sum(ok) < 8) return(NA_real_)
  unname(coef(lm(y[ok] ~ x[ok]))[2])
}

# Per admin unit-year and age (5-64, 65+): log mortality rate (+0.5 death so years with 0 deaths stay in)
# the cubic terms in units of 100 mm, and the 150 mm index 
#  (the response to a 150 mm day, 1.5 x term 1 + 1.5^2 x term 2 + 1.5^3 x term 3)

rain_vars <- c(paste0("prcp_poly_", 1:3), paste0("prcp_poly_", 1:3, "_CHIRPS"))

unit_year <- p %>% 
  filter(agegroup %in% c(2, 3), population > 0, !is.na(deaths)) %>%
  select(admin_code, iso, adm1_code, year, agegroup,
         deaths, population, all_of(rain_vars)) %>%
  mutate(lrate = log((deaths + 0.5) / population))

for (k in 1:3) for (sfx in c("", "_CHIRPS")) unit_year[[paste0("prcp_poly_", k, sfx)]] <- unit_year[[paste0("prcp_poly_", k, sfx)]] / 100^k

unit_year <- unit_year %>% 
  mutate(idx = 1.5 * prcp_poly_1 + 1.5^2 * prcp_poly_2 + 1.5^3 * prcp_poly_3,
         idx_CHIRPS = 1.5 * prcp_poly_1_CHIRPS + 1.5^2 * prcp_poly_2_CHIRPS + 1.5^3 * prcp_poly_3_CHIRPS)

rel_vars <- c("lrate", "prcp_poly_1", "prcp_poly_3", "idx", 
              "prcp_poly_1_CHIRPS", "prcp_poly_3_CHIRPS", "idx_CHIRPS")

# Each variable relative to its country x year x age mean, then each admin unit's slope over its years
unit_slopes <- unit_year %>% group_by(iso, year, agegroup) %>%
  mutate(across(all_of(rel_vars), ~ .x - mean(.x, na.rm = TRUE))) %>%
  ungroup() %>%
  group_by(admin_code, adm1_code, agegroup) %>%
  summarize(across(all_of(rel_vars), ~ slope(.x, year)), w = sum(deaths), .groups = "drop") %>%
  inner_join(terciles, by = "admin_code")

# Within each tercile and age, mortality slopes on rainfall slopes (in SDs),
# weighted by deaths as the Poisson regressions are, % per decade per SD
unit_level <- bind_rows(lapply(c("2", "3"), function(a) bind_rows(lapply(c("01", "02", "03"), function(g) {
  d <- filter(unit_slopes, as.character(agegroup) == a, group == g)
  bind_rows(lapply(setdiff(rel_vars, "lrate"), function(v) {
    dd <- d[!is.na(d$lrate) & !is.na(d[[v]]), ]
    dd$x <- dd[[v]] / sd(dd[[v]])
    m <- feols(lrate ~ x, data = dd, weights = ~w, cluster = ~adm1_code)
    tibble(agegroup = a, tercile = g, rain = v, mort_pct_per_decade_per_sd = 1000 * coef(m)["x"],
           se = 1000 * se(m)["x"], p = pvalue(m)["x"], units = nrow(dd),
           cor = cor(dd$lrate, dd$x))
  }))
}))))
write_csv(unit_level, file.path(out_dir, if (TERC_VAR == "urban_share") "drift_unit_level.csv" else paste0("drift_unit_level_", TERC_VAR, ".csv")))

# All 3 checks printed in the log
print(as.data.frame(rain_drift), digits = 3)
print(as.data.frame(unit_level), digits = 3)
print(as.data.frame(mort_drift), digits = 3)
