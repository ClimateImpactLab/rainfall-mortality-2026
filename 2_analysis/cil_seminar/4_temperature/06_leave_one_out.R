# ==============================================================================
# 06_leave_one_out.R
#
# Which countries drive the gap between the full panel and the Carleton
# sample: the OLS temperature response with Carleton FE on the full panel,
# leaving one country out at a time. One country per array task, task 0
# leaves none out (the orange curve of 05).
#
# Model, panel and response as in 01 (OLS, deaths per 100,000 winsorized
# within country x age group, population weighted, 4th-order ERA5-Land
# temperature polynomial, precip cubic and wind by age group, FE admin unit x
# age and country x year x age, SEs clustered by ADM1).
# Saved: the effect of one day at 35 C vs a 20 C day, by age group.
#
# Input:  the extreme precip reg panel and the full panel (as in 01)
# Output: output/data/temperature_response/loo/loo_<iso>.csv (loo_none.csv
#         for task 0)
#
# Run on a compute node, one task per country (53) plus none:
#   sbatch run_06_leave_one_out.sbatch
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
OUT <- "../../../output/data/temperature_response/loo"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)


# ------------------
# Options
# ------------------

ORDER <- 4
CARLETON_FE <- "admin_code^agegroup + iso^year^agegroup"
T_AT <- 35
T_REF <- 20


# --------------
# Panel (as in 01)
# --------------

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
  p[, rate := deaths / population * 1e5]
  p[, rate := pmin(rate, quantile(rate, 0.99, na.rm = TRUE)), by = .(iso, agegroup)]
  p[complete.cases(p[, c(paste0("X", 1:ORDER), "prcp_poly_1", "prcp_poly_2", "prcp_poly_3", "windmax", "winddays"), with = FALSE])]
}


# ------------
# Run
# ------------

# Task 0 leaves no country out, task k the k-th country in alphabetical order
p <- load_panel()
countries <- sort(unique(p$iso))
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))
if (task > length(countries)) stop("task ", task, " but only ", length(countries), " countries")
drop <- if (task == 0) "none" else countries[task]
p <- p[iso != drop]
message("leaving out ", drop, ": ", nrow(p), " rows, ", uniqueN(p$iso), " countries")

# The reg as in 01 (OLS, Carleton FE)
terms <- c(paste0("i(agegroup, X", 1:ORDER, ")"), paste0("i(agegroup, prcp_poly_", 1:3, ")"),
           "i(agegroup, windmax)", "i(agegroup, winddays)")
fit <- feols(as.formula(paste("rate ~", paste(terms, collapse = " + "), "|", CARLETON_FE)),
             data = p, weights = ~population, cluster = ~adm1_code, notes = FALSE)

# One day at 35 C vs a 20 C day, per age group
w <- ((T_AT / 10)^(1:ORDER) - (T_REF / 10)^(1:ORDER)) / 365
out <- rbindlist(lapply(1:3, function(a) {
  nm <- paste0("agegroup::", a, ":X", 1:ORDER)
  data.table(agegroup = a, est = sum(w * coef(fit)[nm]), se = sqrt(drop(t(w) %*% vcov(fit)[nm, nm] %*% w)))
}))
out[, `:=`(dropped = drop, temp = T_AT, n = fit$nobs)]
fwrite(out, file.path(OUT, paste0("loo_", drop, ".csv")))
message("wrote loo_", drop, ".csv")
