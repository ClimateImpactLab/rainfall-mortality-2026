#========================================================================================#
#' Step 2: Marine's main drought regression, no heterogeneity, plus checks on D
#'
#' Repeats the pooled spec of Marine's 2_analysis/drought/global_annual/02_heterogeneity_regs.R:
#' fepois of deaths on drought x age at t, t-1, with temp (tavg_1, tavg_2) and the
#' precip poly (1-3, at t, t-1) x age; FE admin x age, country x year x age,
#' ADM1 x year x age; offset log(pop); unweighted; SEs clustered by ADM1.
#' Our main spec has no t+1 (lead) terms; the placebo spec adds D and the precip poly at t+1,
#' as Marine's does. Lag windows are reported as the AVERAGE of t and t-1 (Tom, 2026-12-02:
#' effects are in %, so average rather than sum).
#'
#' One spec per run (Slurm array), --spec=
#'   main      D = spi12_dry (dry side of SPI-12), linear, at t and t-1
#'   placebo   main + D and precip poly at t+1 (Marine's pooled reg): the diagnostic
#'   bins      D replaced by SPI-12 severity bins (McKee): mild 0-1, moderate 1-1.5,
#'             severe 1.5-2, extreme 2+ (in SD below normal); reference = not dry
#'   dry_wsum  Marine's monthly measure: monthly SPI dry side, weighted by each month's rain share
#'   mckee     Marine's McKee drought magnitude (months in drought events)
#' main also writes the diagnostic: how much of D's variation is left after FE + controls.
#'
#' Outputs: SCRATCH/step2/coefs_<spec>.csv, sample_<spec>.csv, (main) d_variation.csv
#' Run: sbatch 2_analysis/index/slurm/2_pooled_response.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)  # Marine: jobs on more threads got stuck on Midway

args <- commandArgs(trailingOnly = TRUE)
SPEC <- sub("^--spec=", "", grep("^--spec=", args, value = TRUE))
if (!length(SPEC)) SPEC <- "main"
stopifnot(SPEC %in% c("main", "placebo", "bins", "dry_wsum", "mckee", "temp4"))
# temp4 (Tom, 2026-12-02): main spec with a 4th-order temperature polynomial (adds the sums of daily
# T^3 and T^4, tavg_poly_3/4_ERA5LAND from Marine's full panel) as a robustness check
TEMPS <- if (SPEC == "temp4") paste0("tavg_", 1:4) else c("tavg_1", "tavg_2")

PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
OUT <- file.path(SCRATCH, "step2")
dir.create(OUT, showWarnings = FALSE)

AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
WHEN <- c(t = "", `t-1` = "_lag1")
WINDOWS <- list(t = "t", `t-1` = "t-1", avg = c("t", "t-1"))
if (SPEC == "placebo") {
  WHEN <- c(WHEN, `t+1` = "_lead1")
  WINDOWS <- c(WINDOWS, list(`t+1` = "t+1"))
}
MEASURE <- if (SPEC %in% c("main", "placebo", "bins", "temp4")) "spi12_dry" else SPEC
POLY <- as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0))
FE <- "admin_code^agegroup + iso^year^agegroup + fe_adm1^year^agegroup"

# ---------------------------------------------------------------------------
# Panel: rows with every drought, precip and temp term (Marine's sample)
# ---------------------------------------------------------------------------
t0 <- Sys.time()
panel <- readRDS(PANEL_FILE) |>
  filter(if_all(all_of(c(paste0(MEASURE, WHEN), POLY, "tavg_1", "tavg_2")), \(x) !is.na(x)))
if (SPEC == "temp4") {
  full <- data.table::fread(file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                                      "panel_update/combined_panel/03_panel_full.csv"),
                            select = c("iso", "admin_id", "year", "tavg_poly_3_ERA5LAND", "tavg_poly_4_ERA5LAND"),
                            colClasses = list(character = c("iso", "admin_id")))
  t34 <- full |> distinct(iso, admin_id, year, .keep_all = TRUE) |>
    transmute(admin_code = paste(iso, admin_id, sep = "_"), year, tavg_3 = tavg_poly_3_ERA5LAND, tavg_4 = tavg_poly_4_ERA5LAND)
  rm(full); invisible(gc())
  n0 <- nrow(panel)
  panel <- inner_join(panel, t34, by = c("admin_code", "year")) |> filter(!is.na(tavg_3), !is.na(tavg_4))
  message("temp4: joined T^3, T^4; kept ", nrow(panel), " of ", n0, " rows")
}
message(SPEC, ": ", nrow(panel), " rows, ", n_distinct(panel$admin_code), " admin units, ",
        n_distinct(panel$iso), " countries, ", min(panel$year), "-", max(panel$year))
stopifnot(all(as.character(unique(panel$agegroup)) %in% names(AGES)))

# Standardise the climate controls for numerical conditioning (2026-12-02): daily-power sums of
# precip in mm reach ~1e9 for P^3, and fixest then 'fixes' a non-PSD clustered vcov by flooring
# eigenvalues at ~1e-12, which made the control SEs meaningless. Each control is divided by its SD
# (kept in CTRL_SD); fitted values and the drought coefficients and SEs are unchanged (checked).
CTRL_SD <- sapply(c(TEMPS, POLY), \(v) sd(panel[[v]]))
for (v in names(CTRL_SD)) panel[[v]] <- panel[[v]] / CTRL_SD[[v]]

# Drought regressors: the measure itself, or SPI-12 severity bins
BINS <- c(mild = 0, moderate = 1, severe = 1.5, extreme = 2)
if (SPEC == "bins") {
  for (w in WHEN) {
    d <- panel[[paste0("spi12_dry", w)]]
    # mild: 0 < D < 1; moderate: 1 <= D < 1.5; severe: 1.5 <= D < 2; extreme: D >= 2
    for (k in seq_along(BINS)) {
      hi <- if (k < length(BINS)) BINS[k + 1] else Inf
      in_bin <- if (k == 1) d > 0 & d < hi else d >= BINS[k] & d < hi
      panel[[paste0("bin_", names(BINS)[k], w)]] <- as.numeric(in_bin)
    }
  }
  TERMS <- paste0("bin_", names(BINS))
  message("share of unit-years in each bin (t): ",
          paste(names(BINS), round(colMeans(panel[paste0("bin_", names(BINS))]), 3), collapse = ", "))
} else {
  TERMS <- MEASURE
}
DROUGHT <- as.vector(outer(TERMS, WHEN, paste0))

# ---------------------------------------------------------------------------
# The regression
# ---------------------------------------------------------------------------
controls <- paste0("i(agegroup, ", c(TEMPS, POLY), ")")
drought <- paste0("i(agegroup, ", DROUGHT, ")")
f <- as.formula(paste("deaths ~", paste(c(controls, drought), collapse = " + "), "|", FE))
model <- fepois(f, data = panel, offset = ~log(population), cluster = ~adm1_code)
message("fit in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; nobs ", nobs(model))
# main spec: keep the full coefficient vector and covariance (for the temperature and precip
# response curves in 23_climate_response_curves.R)
if (SPEC %in% c("main", "temp4")) saveRDS(list(coef = coef(model), vcov = vcov(model), ctrl_sd = CTRL_SD), file.path(OUT, paste0("model_", SPEC, ".rds")))

# Average of the window's coefs (x 100 = % change in deaths), SE from vcov
coef_sum <- function(names) {
  b <- coef(model)
  if (!all(names %in% names(b))) return(tibble(est = NA_real_, se = NA_real_))
  a <- setNames(0 * b, names(b)); a[names] <- 1 / length(names)  # average over the window's years
  tibble(est = 100 * sum(a * b), se = 100 * sqrt(as.numeric(t(a) %*% vcov(model) %*% a)))
}
coef_name <- function(age, term, years) paste0("agegroup::", age, ":", term, WHEN[years])

# Swing: SD of the measure within a place (its deviation from the place's mean),
# so est x swing = % change per typical dry year, comparable across measures (Marine's est_per_sd)
uy <- distinct(panel, admin_code, year, .keep_all = TRUE)
swing <- if (SPEC == "bins") NA_real_ else sd(uy[[MEASURE]] - ave(uy[[MEASURE]], uy$admin_code))

coefs <- expand_grid(agegroup = names(AGES), term = TERMS, window = names(WINDOWS)) |>
  mutate(res = pmap(list(agegroup, term, window), \(a, tm, w) coef_sum(coef_name(a, tm, WINDOWS[[w]])))) |>
  unnest(res) |>
  mutate(spec = SPEC, age = AGES[agegroup], p = 2 * pnorm(-abs(est / se)),
         swing = swing, est_per_sd = est * swing, se_per_sd = se * swing,
         n_obs = nobs(model))
write_csv(coefs, file.path(OUT, paste0("coefs_", SPEC, ".csv")))
print(select(coefs, age, term, window, est, se, p), n = Inf)

write_csv(tibble(spec = SPEC, n_obs = nobs(model), rows = nrow(panel), units = n_distinct(panel$admin_code),
                 countries = n_distinct(panel$iso), first_year = min(panel$year), last_year = max(panel$year),
                 unit_years = nrow(uy), swing = swing),
          file.path(OUT, paste0("sample_", SPEC, ".csv")))

# ---------------------------------------------------------------------------
# main only: how much of D's variation is left for identification (unit-years)
# ---------------------------------------------------------------------------
if (SPEC == "main") {
  FE_UY <- "admin_code + iso^year + fe_adm1^year"
  poly_all <- paste(POLY, collapse = " + ")
  m_unit <- feols(as.formula(paste("spi12_dry ~", poly_all, "| admin_code")), uy, notes = FALSE)
  m_fe <- feols(spi12_dry ~ 1 | admin_code + iso^year + fe_adm1^year, uy, notes = FALSE)
  m_all <- feols(as.formula(paste("spi12_dry ~", poly_all, "+ tavg_1 + tavg_2 |", FE_UY)), uy, notes = FALSE)
  sd_within <- sd(uy$spi12_dry - ave(uy$spi12_dry, uy$admin_code))
  dv <- tibble(
    what = c("SD of D within unit", "SD of D left after unit FE + precip poly",
             "SD of D left after all FE", "SD of D left after all FE + precip poly + temp",
             "share of unit-years with D > 0"),
    value = c(sd_within, sd(resid(m_unit)), sd(resid(m_fe)), sd(resid(m_all)), mean(uy$spi12_dry > 0))
  )
  write_csv(dv, file.path(OUT, "d_variation.csv"))
  print(dv)
}
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
