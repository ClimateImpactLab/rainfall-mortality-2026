# ============================================================================
# bins/02_bins_regs.R
#
# Bin regs: the precip cubic is replaced by days per year in bins of daily
# precip (from 01), at t and t+1 (placebo), by age group. Same Poisson,
# controls and FE as the main regs (reg_functions.R).
#
# 3 kinds of day counts:
#  - bins: days in 20-30, 30-40, 40-50, 50-70, 70-100 and 100+ mm vs a
#    0-20 mm day, by tercile of the average yearly max daily precip
#  - bins_pooled: the same with all places together, the top bin split into
#    100-150, 150-200 and 200+ mm
#  - relative: days at 50-100%, 100-150% and 150%+ of the place's own average
#    yearly max daily precip vs a day under 50%, all places together
#
# Each coefficient: about the % change in annual deaths from one more day in
# that bin.
#
# Options (--days, plus --product, --sample, --fe): see "Options" below.
#
# Output: bins/ in output/data/extreme_precip/global-annual/, one file per
# kind of day count, FE set and precip version
#
# Run from the global_annual folder: sbatch bins/run_bins.sbatch
# ============================================================================


# ---------------
# Options
# ---------------

# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# days = bins | bins_pooled | relative
#   - bins: absolute bins by tercile
#   - bins_pooled: the same bins with one response for all places (the pooled reg with bins instead of the cubic)
#   - relative: bands of the place's own average yearly max daily preci0p 
EXPOSURE_BINS <- get_arg("days", "bins")
stopifnot(EXPOSURE_BINS %in% c("bins", "bins_pooled", "relative"))


# ----------------------------
# Day counts, at t and t+1
# ----------------------------

# Day counts for the precip product of this run.
# For the tercile regs, all days of 100 mm or more form one top bin:
# in the least-used-to-heavy-rain tercile there are too few 150+ mm days 
# (296  unit-days) to estimate their own bin.
# 01 counts relative days cumulatively (at or above 50%, 100%, 150% of the average 
# yearly max daily precip). Here they become separate bands:50-100%, 100-150% and 150%+

product <- if (PRODUCT == "chirps") "chirps" else "era5land"
days <- data.table::fread(file.path(het_panel_dir, "rain_bins_by_unit_year.csv")) %>%
  as_tibble() %>%
  filter(product == .env$product) %>%
  transmute(admin_code, year = as.integer(year),
            d_020_030 = bin_020_030, d_030_040 = bin_030_040, d_040_050 = bin_040_050,
            d_050_070 = bin_050_070, d_070_100 = bin_070_100, d_100_up = bin_100_150 + bin_150_up,
            d_100_150 = bin_100_150, d_150_200 = bin_150_200, d_200_up = bin_200_up,
            r_050_100 = rel_050 - rel_100, r_100_150 = rel_100 - rel_150, r_150_up = rel_150)

# The day counts of the chosen kind
terms <- if (EXPOSURE_BINS == "bins") {
  c("d_020_030", "d_030_040", "d_040_050", 
    "d_050_070", "d_070_100", "d_100_up")
} else if (EXPOSURE_BINS == "bins_pooled") {
  # Pooled over all places there are enough very heavy days (about 19,000 unit-days of 150+ mm) 
  # to split the top into 100-150, 150-200 and 200+
  c("d_020_030", "d_030_040", "d_040_050", "d_050_070",
    "d_070_100", "d_100_150", "d_150_200", "d_200_up")
} else {
  c("r_050_100", "r_100_150", "r_150_up")
}
days <- days %>% select(admin_code, year, all_of(terms))

# The same counts one year ahead, for the placebo
ahead <- days %>% mutate(year = year - 1L) %>% 
  rename_with(~ paste0(.x, "_lead1"), all_of(terms))

TERMS_T <- c(terms, paste0(terms, "_lead1"))


# --------------------
# Panel and groups
# --------------------

# The panel of the chosen precip version (sample, temperature and wind, FE groups)
# with the day counts at t and t+1
panel <- load_panel() %>%
  mutate(year = as.integer(year)) %>%
  inner_join(days, by = c("admin_code", "year")) %>%
  inner_join(ahead, by = c("admin_code", "year")) %>%
  filter(if_all(all_of(TERMS_T), ~ !is.na(.x)))

# Terciles of the average yearly max daily precip (ERA5-Land, 1981-2010), cut across countries
# over the ERA5-Land full panel's admin units (rows with every term of the main reg)
# The same for every precip version, so the groups are the same places and only the precip measure changes.
# Pooled bins and relative: every admin unit in one group

if (EXPOSURE_BINS == "bins") {
  full_units <- readRDS(het_panel_file) %>%
    filter(if_all(all_of(c("prcp_poly_1", "prcp_poly_1_lead1", "tavg_1", "tavg_2", "windmax", "winddays")), ~ !is.na(.x)))
  groups <- bin_groups(full_units, "wettest_day_mm")
} else {
  groups <- one_group(panel)
}

# Each row's cell: age group x tercile, for ex "3_01" = 65+ in the lowest
df <- panel %>%
  inner_join(groups, by = "admin_code") %>%
  mutate(cell = paste(agegroup, group, sep = "_"))
message(nrow(df), " rows, ", n_distinct(df$admin_code), " admin units")


# ---------------
# Regression
# ---------------

# temp and wind by age group, each day count by cell (age group x tercile), at t and t+1
# No precip cubic, the bins replace it
controls <- paste0("i(agegroup, ", c("tavg_1", "tavg_2", "windmax", "winddays"), ")")
rain <- paste0("i(cell, ", TERMS_T, ")")
f <- as.formula(paste("deaths ~", paste(c(controls, rain), collapse = " + "), "|", FE))
model <- fepois(f, data = df, offset = ~log(population), cluster = ~adm1_code)


# ---------------
# Effects
# ---------------

# One row per bin x cell x period: 100 x coef, about the % change in annual deaths from one more day in that bin
b <- coef(model)
se <- sqrt(diag(vcov(model)))
keep <- grepl("^cell::", names(b))
out <- tibble(name = names(b)[keep], est = 100 * b[keep], se = 100 * se[keep]) %>%
  mutate(cell = sub("^cell::([^:]+):.*$", "\\1", name),
         term = sub("^cell::[^:]+:", "", name),
         window = ifelse(grepl("_lead1$", term), "t+1", "t"),
         bin = sub("_lead1$", "", term),
         agegroup = sub("_.*$", "", cell),
         group = sub("^[^_]+_", "", cell),
         p = 2 * pnorm(-abs(est / se)),
         n_obs = nobs(model)) %>%
  select(bin, agegroup, group, window, est, se, p, n_obs)

# One file per kind of day count, FE set and precip version, for ex bins_main_chirps.csv
name <- paste0(EXPOSURE_BINS, "_", FE_SET, if (PRODUCT == "chirps") "_chirps" else if (SAMPLE == "chirps") "_chirpsample")
readr::write_csv(out, file.path(bins_dir, paste0(name, ".csv")))
message("wrote ", file.path(bins_dir, paste0(name, ".csv")))
