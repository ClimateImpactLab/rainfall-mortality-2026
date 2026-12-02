#========================================================================================#
#' Step 3: heterogeneity in the drought effect, one variable at a time
#'
#' Our main step-2 spec (D = spi12_dry at t and t-1, no lead; temp + precip poly at t, t-1;
#' FE admin x age, country x year x age, ADM1 x year x age; offset log pop; SEs by ADM1),
#' with D interacted with one variable's signed percentile rank r (higher = more vulnerable,
#' VARS$dir in _common.R), ranked over all reg-sample units ("all") or within country group.
#'
#'   linear   D + D x (r - 0.5), by age: effect at the median unit, and the slope
#'            (change in the effect from the least to the most vulnerable unit, r 0 -> 1)
#'   bins5    a separate D effect in each fifth of r, by age (ties kept in one bin)
#'   bins10   same, tenths
#' Windows: t, t-1, avg = average of t and t-1 (in %).
#'
#' One task = one var x cut x spec (8 x 2 x 3 = 48), --task=0..47
#' Outputs: SCRATCH/step3/<var>_<cut>_<spec>.csv
#' Run: sbatch 2_analysis/index/slurm/3_het_one_variable.sbatch
#'
#' Step 4 reuses this with --set=index: r = a step-4 index (additive, bundle, weakest, pca_vars,
#' pca_concepts; already a signed percentile rank, from 41_build_indices.R), 5 x 2 x 3 = 30 tasks,
#' outputs SCRATCH/step4/<index>_<cut>_<spec>.csv. Run: sbatch 2_analysis/index/slurm/42_het_by_index.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

args <- commandArgs(trailingOnly = TRUE)
SET <- sub("^--set=", "", grep("^--set=", args, value = TRUE))
if (!length(SET)) SET <- "vars"
stopifnot(SET %in% c("vars", "index"))
RANKED <- if (SET == "vars") VARS$var else c("additive", "bundle", "weakest", "pca_vars", "pca_concepts")
TASKS <- expand_grid(spec = c("linear", "bins5", "bins10"), cut = c("all", "within"), var = RANKED)
task <- as.integer(sub("^--task=", "", grep("^--task=", args, value = TRUE)))
if (!length(task)) task <- 0L
VAR <- TASKS$var[task + 1]; CUT <- TASKS$cut[task + 1]; SPEC <- TASKS$spec[task + 1]
message("set ", SET, ", task ", task, ": ", VAR, ", cut ", CUT, ", ", SPEC)

PANEL_FILE <- file.path("/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual",
                        "panel_update/reg_panels/drought_het_panel.rds")
OUT <- file.path(SCRATCH, if (SET == "vars") "step3" else "step4")
dir.create(OUT, showWarnings = FALSE)

AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
WHEN <- c(t = "", `t-1` = "_lag1")
WINDOWS <- list(t = "t", `t-1` = "t-1", avg = c("t", "t-1"))
POLY <- as.vector(outer(paste0("prcp_poly_", 1:3), WHEN, paste0))
FE <- "admin_code^agegroup + iso^year^agegroup + fe_adm1^year^agegroup"

# ---------------------------------------------------------------------------
# Signed rank of the variable, over reg-sample units that have it
# ---------------------------------------------------------------------------
if (SET == "vars") {
  units <- readRDS(UNITS_FILE) |>
    filter(in_sample, !is.na(.data[[VAR]])) |>
    mutate(x = VARS$dir[VARS$var == VAR] * .data[[VAR]])
  units$r <- if (CUT == "all") pct_rank(units$x) else ave(units$x, units$country_group, FUN = pct_rank)
} else {
  # the step-4 index for this cut (already a signed percentile rank)
  units <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |>
    filter(cut == CUT) |>
    mutate(r = .data[[VAR]])
}

t0 <- Sys.time()
panel <- readRDS(PANEL_FILE) |>
  filter(if_all(all_of(c(paste0("spi12_dry", WHEN), POLY, "tavg_1", "tavg_2")), \(x) !is.na(x))) |>
  inner_join(select(units, admin_code, r), by = "admin_code")
message(nrow(panel), " rows, ", n_distinct(panel$admin_code), " units")

# ---------------------------------------------------------------------------
# Regression
# ---------------------------------------------------------------------------
controls <- paste0("i(agegroup, ", c("tavg_1", "tavg_2", POLY), ")")
if (SPEC == "linear") {
  for (w in WHEN) panel[[paste0("Dr", w)]] <- panel[[paste0("spi12_dry", w)]] * (panel$r - 0.5)
  drought <- c(paste0("i(agegroup, spi12_dry", WHEN, ")"), paste0("i(agegroup, Dr", WHEN, ")"))
} else {
  n <- if (SPEC == "bins5") 5 else 10
  # Bins cut at the unique quantiles of r over units (as Marine's cut_n): units with tied ranks
  # (e.g. the 39% with no urban population) stay in one bin, so there are no empty or sliver
  # bins; a variable with a big tied block gets fewer than n bins. Each bin is plotted at the
  # mean rank of its units (bin_r).
  u <- distinct(panel, admin_code, r)
  u$bin <- cut(u$r, unique(quantile(u$r, 0:n / n)), include.lowest = TRUE, labels = FALSE)
  panel <- left_join(panel, select(u, admin_code, bin), by = "admin_code")
  panel$cell <- paste(panel$agegroup, panel$bin, sep = "_")
  drought <- paste0("i(cell, spi12_dry", WHEN, ")")
}
f <- as.formula(paste("deaths ~", paste(c(controls, drought), collapse = " + "), "|", FE))
model <- fepois(f, data = panel, offset = ~log(population), cluster = ~adm1_code)
message("fit in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; nobs ", nobs(model))

# Average of a window's coefs (x 100 = %), SE from vcov
coef_avg <- function(names) {
  b <- coef(model)
  if (!all(names %in% names(b))) return(tibble(est = NA_real_, se = NA_real_))
  a <- setNames(0 * b, names(b)); a[names] <- 1 / length(names)
  tibble(est = 100 * sum(a * b), se = 100 * sqrt(as.numeric(t(a) %*% vcov(model) %*% a)))
}

if (SPEC == "linear") {
  grid <- expand_grid(agegroup = names(AGES), term = c("median", "slope"), window = names(WINDOWS)) |>
    mutate(names = pmap(list(agegroup, term, window), \(a, tm, w) {
      v <- if (tm == "median") "spi12_dry" else "Dr"
      paste0("agegroup::", a, ":", v, WHEN[WINDOWS[[w]]])
    }))
} else {
  bins_used <- sort(unique(panel$bin))
  grid <- expand_grid(agegroup = names(AGES), term = as.character(bins_used), window = names(WINDOWS)) |>
    mutate(names = pmap(list(agegroup, term, window), \(a, b, w) paste0("cell::", a, "_", b, ":spi12_dry", WHEN[WINDOWS[[w]]])))
  bin_units <- u |> group_by(bin) |> summarise(bin_units = n(), bin_r = mean(r))
}
res <- grid |>
  mutate(r = map(names, coef_avg)) |>
  unnest(r) |>
  select(-names) |>
  mutate(var = VAR, cut = CUT, spec = SPEC, age = AGES[agegroup], p = 2 * pnorm(-abs(est / se)),
         n_obs = nobs(model), n_units = n_distinct(panel$admin_code))
if (SPEC != "linear") res <- left_join(res, mutate(bin_units, term = as.character(bin)) |> select(-bin), by = "term")

write_csv(res, file.path(OUT, paste0(VAR, "_", CUT, "_", SPEC, ".csv")))
print(filter(res, window == "avg") |> select(age, term, est, se, p), n = Inf)
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
