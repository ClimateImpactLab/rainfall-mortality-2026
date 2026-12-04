# ==============================================================================
# 08_interacted_response.R
#
# Heterogeneity of the temperature response by income and climate, as in
# Carleton et al. (2022). One run per array task, of three kinds:
#
#  - interacted: the 01 model plus each temperature term x log GDP per capita
#    and x long-run temperature (ADM1 averages), by age group, on the
#    Carleton sample and on the full panel. Saves the 36 temperature
#    coefficients and their vcov, so 10 can evaluate the response anywhere.
#  - bins: the 01 model (no interactions) on each income x climate tercile
#    cell, on each sample, to check the interacted model (Carleton's
#    Figure I does the same). Saves the response curves.
#  - alone: the 01 model on one country alone (COL), to compare with what the
#    interacted model predicts at its income and climate.
#
# Model as in 01: deaths per 100,000 winsorized at the top 1% within country x
# age group, population weighted, 4th-order ERA5-Land temperature polynomial,
# precip cubic and wind by age group, FE admin unit x age and country x year x
# age, SEs clustered by ADM1.
# Covariates: loggdppc_adm1_avg and lr_tavg_ERA5LAND_adm1_avg from the full
# panel, constant within ADM1 (Carleton's main spec). Terciles: over the full
# panel's ADM1s, unweighted, as in Carleton's Figure I.
#
# Options: --model=poisson runs Poisson instead of OLS (files end in _poisson)
#
# Input:  the extreme precip reg panel and the full panel (as in 01)
# Output: output/data/temperature_response/interacted/
#           interacted_<sample>.rds, bin_<sample>_i<income>_c<climate>.csv,
#           alone_<iso>.csv, adm1_covariates.csv (task 0)
#
# Run on a compute node (21 tasks, see RUNS):
#   sbatch run_08_interacted_response.sbatch
# ==============================================================================

# -------------
# Packages
# -------------

library(data.table)
library(fixest)

setFixest_nthreads(1)


# --------------
# Paths
# --------------

paths <- new.env()
source("../../extreme_precip/global_annual/paths.R", local = paths)
OUT <- "../../../output/data/temperature_response/interacted"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)


# ------------------
# Runs and options
# ------------------

MODEL <- if ("--model=poisson" %in% commandArgs(trailingOnly = TRUE)) "poisson" else "ols"
SUFFIX <- if (MODEL == "ols") "" else "_poisson"

# Task 0-1 interacted, 2-19 bins (sample x 9 cells), 20 alone
ALONE <- c("COL")
RUNS <- rbind(
  data.table(kind = "interacted", sample = c("carleton", "full"), inc_t = NA_integer_, clim_t = NA_integer_, iso = NA_character_),
  CJ(kind = "bins", sample = c("carleton", "full"), inc_t = 1:3, clim_t = 1:3, iso = NA_character_, sorted = FALSE),
  data.table(kind = "alone", sample = "full", inc_t = NA_integer_, clim_t = NA_integer_, iso = ALONE))
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))
run <- RUNS[task + 1]

ORDER <- 4
CARLETON_FE <- "admin_code^agegroup + iso^year^agegroup"
CARLETON_ISO <- c("AUT", "BEL", "BGR", "CHE", "CHL", "CHN", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "FRA",
                  "GBR", "GRC", "HRV", "HUN", "IND", "IRL", "ISL", "ITA", "JPN", "LIE", "LTU", "LUX", "LVA", "MEX",
                  "MKD", "MLT", "MNE", "NLD", "NOR", "POL", "PRT", "ROU", "SVK", "SVN", "SWE", "TUR", "USA", "BRA")
T_GRID <- -15:45
T_REF <- 20


# --------------
# Panel (as in 01, plus the 2 covariates)
# --------------

load_panel <- function() {
  p <- as.data.table(readRDS(paths$het_panel_file))
  p <- p[, .(iso, admin_id, admin_code, adm1_code, fe_adm1, year, agegroup, deaths, population,
             prcp_poly_1, prcp_poly_2, prcp_poly_3, windmax, winddays)]
  p[, agegroup := as.integer(as.character(agegroup))]
  tcols <- paste0("tavg_poly_", 1:ORDER, "_ERA5LAND")
  f <- as.data.table(readRDS(paths$panel_file))[, c("iso", "admin_id", "year", "agegroup", tcols,
                                                    "loggdppc_adm1_avg", "lr_tavg_ERA5LAND_adm1_avg"), with = FALSE]
  f[, agegroup := as.integer(as.character(agegroup))]
  stopifnot(!anyDuplicated(f, by = c("iso", "admin_id", "year", "agegroup")))
  p <- merge(p, f, by = c("iso", "admin_id", "year", "agegroup"))
  setnames(p, c("loggdppc_adm1_avg", "lr_tavg_ERA5LAND_adm1_avg"), c("inc", "clim"))
  for (k in 1:ORDER) set(p, j = paste0("X", k), value = p[[tcols[k]]] / 365 / 10^k)
  p[, rate := deaths / population * 1e5]
  p[, rate := pmin(rate, quantile(rate, 0.99, na.rm = TRUE)), by = .(iso, agegroup)]
  # the 01 controls, and the covariates for every run so all runs use the same rows
  p[complete.cases(p[, c(paste0("X", 1:ORDER), "prcp_poly_1", "prcp_poly_2", "prcp_poly_3", "windmax", "winddays",
                         "inc", "clim"), with = FALSE])]
}

# One row per ADM1: its covariates, population (65+ mean over years), whether it is in the
# Carleton sample, and its income and climate terciles over the full panel's ADM1s
adm1_table <- function(p) {
  a <- p[, .(iso = iso[1], inc = inc[1], clim = clim[1],
             in_carleton = any(iso %in% CARLETON_ISO & year <= 2010)), by = adm1_code]
  pop <- p[agegroup == 3, .(pop = sum(population)), by = .(adm1_code, year)][, .(pop65 = mean(pop)), by = adm1_code]
  a <- merge(a, pop, by = "adm1_code", all.x = TRUE)
  a[, `:=`(inc_t = cut(inc, quantile(inc, 0:3 / 3), labels = FALSE, include.lowest = TRUE),
           clim_t = cut(clim, quantile(clim, 0:3 / 3), labels = FALSE, include.lowest = TRUE))]
  a
}


# ----------------------------
# Regressions
# ----------------------------

# The temperature terms (with or without the interactions), precip cubic and wind, by age group
fit_reg <- function(p, interacted) {
  terms <- paste0("i(agegroup, X", 1:ORDER, ")")
  if (interacted) {
    for (k in 1:ORDER) {
      set(p, j = paste0("XI", k), value = p[[paste0("X", k)]] * p$inc)
      set(p, j = paste0("XC", k), value = p[[paste0("X", k)]] * p$clim)
    }
    terms <- c(terms, paste0("i(agegroup, XI", 1:ORDER, ")"), paste0("i(agegroup, XC", 1:ORDER, ")"))
  }
  terms <- c(terms, paste0("i(agegroup, prcp_poly_", 1:3, ")"), "i(agegroup, windmax)", "i(agegroup, winddays)")
  if (MODEL == "ols") {
    f <- as.formula(paste("rate ~", paste(terms, collapse = " + "), "|", CARLETON_FE))
    return(feols(f, data = p, weights = ~population, cluster = ~adm1_code, notes = FALSE))
  }
  f <- as.formula(paste("deaths ~", paste(terms, collapse = " + "), "|", CARLETON_FE))
  fepois(f, data = p, offset = ~log(population), cluster = ~adm1_code, notes = FALSE)
}

# One day at T vs a 20 C day per age group, from the uninteracted model (as in 01)
response <- function(fit) {
  sc <- if (MODEL == "ols") 1 else 100
  rbindlist(lapply(1:3, function(a) {
    nm <- paste0("agegroup::", a, ":X", 1:ORDER)
    b <- coef(fit)[nm]; V <- vcov(fit)[nm, nm]
    rbindlist(lapply(T_GRID, function(T) {
      w <- ((T / 10)^(1:ORDER) - (T_REF / 10)^(1:ORDER)) / 365
      data.table(agegroup = a, temp = T, est = sc * sum(w * b), se = sc * sqrt(drop(t(w) %*% V %*% w)))
    }))
  }))
}


# ------------
# Run
# ------------

p <- load_panel()
adm1 <- adm1_table(p)
if (task == 0) fwrite(adm1, file.path(OUT, "adm1_covariates.csv"))

# The run's sample: the Carleton sample, a tercile cell of it or of the full panel, or one country
if (run$sample == "carleton") p <- p[iso %in% CARLETON_ISO & year <= 2010]
if (run$kind == "bins") p <- p[adm1_code %in% adm1[inc_t == run$inc_t & clim_t == run$clim_t, adm1_code]]
if (run$kind == "alone") p <- p[iso == run$iso]
message(run$kind, ", ", run$sample, " sample", if (run$kind == "bins") paste0(", income tercile ", run$inc_t, ", climate tercile ", run$clim_t),
        if (run$kind == "alone") paste0(", ", run$iso), ": ", nrow(p), " rows, ", uniqueN(p$iso), " countries, ", uniqueN(p$adm1_code), " ADM1s")

# Tercile cells with too few ADM1s to cluster on are skipped
if (uniqueN(p$adm1_code) < 10) {
  message("fewer than 10 ADM1s, skipped")
  quit(save = "no")
}

if (run$kind == "interacted") {
  fit <- fit_reg(p, interacted = TRUE)
  nm <- grep("^agegroup::[123]:X[IC]?[1-4]$", names(coef(fit)), value = TRUE)
  saveRDS(list(b = coef(fit)[nm], V = vcov(fit)[nm, nm], n = fit$nobs, n_adm1 = uniqueN(p$adm1_code),
               sample = run$sample, model = MODEL),
          file.path(OUT, paste0("interacted_", run$sample, SUFFIX, ".rds")))
  message("wrote interacted_", run$sample, SUFFIX, ".rds")
} else {
  out <- response(fit_reg(p, interacted = FALSE))
  out[, `:=`(kind = run$kind, sample = run$sample, inc_t = run$inc_t, clim_t = run$clim_t, iso = run$iso,
             n_adm1 = uniqueN(p$adm1_code), model = MODEL)]
  f <- if (run$kind == "bins") paste0("bin_", run$sample, "_i", run$inc_t, "_c", run$clim_t, SUFFIX, ".csv") else paste0("alone_", run$iso, SUFFIX, ".csv")
  fwrite(out, file.path(OUT, f))
  message("wrote ", f)
}
