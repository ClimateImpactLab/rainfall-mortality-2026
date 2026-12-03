# ==============================================================================
# 01_temperature_response.R
#
# The temperature response by age group, on the Carleton sample and on
# our full panel, with Carleton FE and with saturated FE, in Poisson (our
# model) and in OLS (Carleton's model). One run per array task.
#
# Reg: deaths on a polynomial of daily temperature summed over the year (4th
# order as in Carleton), by age group.

# The precip cubic and wind by age group are also in the reg.
# SEs clustered by ADM1.

#  - Poisson: deaths with a log(pop) offset, effect in % change in deaths
#  - OLS: deaths per 100,000, winsorized at the top 1% within country x age
#    group, weighted by population, as in Carleton (prep_data.do)

# FE: Carleton = admin unit x age, country x year x age
# Saturated = Carleton plus ADM1 x year x age.

# Samples: 
#    - Carleton = their countries through 2010 (the panel's old ows, and Brazil up to 2010)
#    - Full = every admin unit-year of our panel
# 
# Temperature is ERA5-Land in both. 
# Response: effect of one day at T vs one day at 20 C, T from -15 to 45 C.
#
# Options (--order): see "Options" below.
#
# Input:  the extreme precip reg panel (deaths, ids, precip cubic, wind) and
#         the full panel (ERA5-Land temperature polynomial)
# Output: output/data/temperature_response/, one curve csv per model, sample
#         and FE
#
# Run on a compute node, one task per model x sample x FE (8 in all):
#   sbatch run_01_temperature_response.sbatch
#   sbatch run_01_temperature_response.sbatch --order=3
# ==============================================================================

# -------------
# Packages
# -------------

library(data.table)
library(fixest)

# One thread, one run per array task
setFixest_nthreads(1)


# --------------
# Paths
# --------------

# The reg panel and the full panel (paths of the extreme precip regs)
paths <- new.env()
source("../../extreme_precip/global_annual/paths.R", local = paths)
OUT <- "../../../output/data/temperature_response"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)


# ------------------
# Runs and options
# ------------------

# The 8 runs: model x sample x FE, picked by the array task (task 0 when run outside Slurm)
RUNS <- CJ(model = c("poisson", "ols"), sample = c("carleton", "full"), fe = c("carleton", "saturated"), sorted = FALSE)
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))
run <- RUNS[task + 1]

# Options
# Order of the temperature polynomial (--order), 4 by default as in Carleton
# for ex --order=3 gives the 3rd order (files end in _p3)
ORDER <- as.integer(sub("--order=", "", grep("^--order=", commandArgs(trailingOnly = TRUE), value = TRUE)[1]))
if (is.na(ORDER)) ORDER <- 4
SUFFIX <- if (ORDER == 4) "" else paste0("_p", ORDER)
# The 2 FE sets
CARLETON_FE <- "admin_code^agegroup + iso^year^agegroup"
FES <- c(carleton = CARLETON_FE, saturated = paste(CARLETON_FE, "+ fe_adm1^year^agegroup"))

# Carleton's countries, the European ones as in the panel
CARLETON_ISO <- c("AUT", "BEL", "BGR", "CHE", "CHL", "CHN", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "FRA",
                  "GBR", "GRC", "HRV", "HUN", "IND", "IRL", "ISL", "ITA", "JPN", "LIE", "LTU", "LUX", "LVA", "MEX",
                  "MKD", "MLT", "MNE", "NLD", "NOR", "POL", "PRT", "ROU", "SVK", "SVN", "SWE", "TUR", "USA", "BRA")

# Temperature grid for the response, relative to a 20 C day
T_GRID <- -15:45
T_REF <- 20


# --------------
# Panel
# --------------

# Deaths, ids and controls from the reg panel, the temperature polynomial from the full panel.
# tavg_poly_k = sum over the year's days of T^k, rescaled to (T / 10)^k / 365 per day so the 4th-order terms stay well scaled
load_panel <- function() {
  p <- as.data.table(readRDS(paths$het_panel_file))
  p <- p[, .(iso, admin_id, admin_code, adm1_code, fe_adm1, year, agegroup, deaths, population,
             prcp_poly_1, prcp_poly_2, prcp_poly_3, windmax, winddays)]
  p[, agegroup := as.integer(as.character(agegroup))]
  tcols <- paste0("tavg_poly_", 1:ORDER, "_ERA5LAND")
  f <- as.data.table(readRDS(paths$panel_file))[, c("iso", "admin_id", "year", "agegroup", tcols), with = FALSE]
  f[, agegroup := as.integer(as.character(agegroup))]
  stopifnot(!anyDuplicated(f, by = c("iso", "admin_id", "year", "agegroup")))
  p <- merge(p, f, by = c("iso", "admin_id", "year", "agegroup"))
  for (k in 1:ORDER) set(p, j = paste0("X", k), value = p[[tcols[k]]] / 365 / 10^k)
  
  # OLS outcome: deaths per 100,000, top 1% winsorized within country x age group
  p[, rate := deaths / population * 1e5]
  p[, rate := pmin(rate, quantile(rate, 0.99, na.rm = TRUE)), by = .(iso, agegroup)]
  p[complete.cases(p[, c(paste0("X", 1:ORDER), "prcp_poly_1", "prcp_poly_2", "prcp_poly_3", "windmax", "winddays"), with = FALSE])]
}


# ----------------------------
# Regression and response
# ----------------------------

# The temperature polynomial, precip cubic and wind, each by age group
# OLS on the death rate weighted by population, or Poisson on deaths with the log(pop) offset
fit_reg <- function(p) {
  terms <- c(paste0("i(agegroup, X", 1:ORDER, ")"), paste0("i(agegroup, prcp_poly_", 1:3, ")"),
             "i(agegroup, windmax)", "i(agegroup, winddays)")
  if (run$model == "ols") {
    f <- as.formula(paste("rate ~", paste(terms, collapse = " + "), "|", FES[[run$fe]]))
    return(feols(f, data = p, weights = ~population, cluster = ~adm1_code, notes = FALSE))
  }
  f <- as.formula(paste("deaths ~", paste(terms, collapse = " + "), "|", FES[[run$fe]]))
  fepois(f, data = p, offset = ~log(population), cluster = ~adm1_code, notes = FALSE)
}

# One day at T vs one day at 20 C, per age group, with SE from the vcov
# Poisson: x100, about the % change in deaths. OLS: deaths per 100,000
response <- function(fit) {
  sc <- if (run$model == "ols") 1 else 100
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

# The panel, cut to Carleton's countries and years for their sample
p <- load_panel()
if (run$sample == "carleton") p <- p[iso %in% CARLETON_ISO & year <= 2010]
message(run$model, ", ", run$sample, " sample, ", run$fe, " FE: ", nrow(p), " rows, ", uniqueN(p$iso), " countries")

# The reg and its response curve, saved with the run's labels and its rows
fit <- fit_reg(p)
out <- response(fit)[, `:=`(model = run$model, sample = run$sample, fe = run$fe, n = fit$nobs)]
out[, order := ORDER]
fwrite(out, file.path(OUT, paste0("curve_", run$model, "_", run$sample, "_", run$fe, SUFFIX, ".csv")))
message("wrote curve_", run$model, "_", run$sample, "_", run$fe, SUFFIX, ".csv")
