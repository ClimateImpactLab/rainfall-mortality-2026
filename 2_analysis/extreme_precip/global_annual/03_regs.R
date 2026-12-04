# ============================================================================
# 03_regs.R
#
# Estimates how mortality responds to heavy precip, for all admin units
# together or separately by group (terciles, rank, a subsample profile), with
# one precip cubic per age group and group (see reg_functions.R)
# 
# Precip at t, with options for leads (t+1 as a placebo), lags and
# admin-unit trends (see reg_functions.R).
#
# --groups sets the groups of places:
#  - pooled (with --check_splits for the product checks)
#  - terciles of each het var
#  - rank on each het var
#  - a subsample profile vs the rest
#
# Options: see "Options" in reg_functions.R.
#
# Input: the panel from 01, and the profiles from 02 for --groups=subsample.
# Output, in output/data/extreme_precip/global-annual/, one file per run
# named by its options: the effect of one day of 50 to 300 mm vs a 0 mm day,
# with its SE and the joint placebo test, plus the coefs and vcov
#
# Run from this folder: sbatch --array=7 run_regs.sbatch
# ============================================================================

# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# The panel with the precip of the chosen product and sample
panel <- load_panel()

# The het vars to run: all of them, or the ones passed with --vars
run_vars <- if (ONLY_VARS == "") HET_VARS else strsplit(ONLY_VARS, ",")[[1]]


# -------------------------------------
# Rank interaction (--groups=rank)
# -------------------------------------

# The het vars of the rank reg, the ranks the effect is read at, and the
# day size (mm)
RANK_VARS <- c("urban_share", "pop_density", "landscan_pop_density", "built_share_pop", "log_gdppc")
RANKS <- c(0.1, 0.3, 0.5, 0.7, 0.9)
RANK_MM <- 200

# One reg for one het var: the precip cubic at t and the other periods of the run (t+1 unless --leads=0), plus the same cubic multiplied by each admin unit's
# rank on the var (and by rank squared with  --shape=quadratic), so the response can change along the rank
# Effect at rank r = a + b r (+ c r^2), r from 0 (lowest) to 1 (highest, across countries)
# Returns the effect at each rank and the gradient 
run_rank <- function(v) {
  message("het var: ", v)
  
  # Each admin unit's percentile rank on the var
  ranks <- distinct(panel, admin_code, across(all_of(v))) %>%
    filter(!is.na(.data[[v]])) %>% mutate(r = percent_rank(.data[[v]])) %>% select(admin_code, r)
  df <- inner_join(panel, ranks, by = "admin_code")
  
  # The cubic times the rank (and its square), as extra terms
  parts <- c("", "_r1", if (SHAPE == "quadratic") "_r2")
  for (term in POLY) {
    df[[paste0(term, "_r1")]] <- df[[term]] * df$r
    if (SHAPE == "quadratic") df[[paste0(term, "_r2")]] <- df[[term]] * df$r^2
  }
  
  # Same reg as the others, with every part by age group
  rain <- unlist(lapply(parts, function(s) paste0("i(agegroup, ", POLY, s, ")")))
  f <- as.formula(paste("deaths ~", paste(c(paste0("i(agegroup, ", CONTROLS, ")"), rain), collapse = " + "), "|", FE))
  model <- fepois(f, data = df, offset = ~log(population), cluster = ~adm1_code)
  fit <- list(b = coef(model), V = vcov(model))

  # Multipliers on the coefs for one 200 mm day, one age group and year:
  # the effect at rank r takes: 
  #   - the plain cubic x 1,
  #   - the cubic x rank x r and
  #   - (quadratic) the cubic x rank^2 x r^2
  
  # The gradient (rank 0.9 minus rank 0.1) only takes the rank parts,
  # sincethe plain cubic is the same at both ranks and cancels out
  weights <- function(age, period, rank_weight, use) {
    w <- c()
    for (k in 1:3) for (s in parts[use]) {
      w[paste0("agegroup::", age, ":prcp_poly_", k, WHEN[[period]], s)] <- (RANK_MM / 100)^k * rank_weight(s)
    }
    w
  }
  at_rank <- function(age, period, r) wsum(fit, weights(age, period, function(s) switch(s, "_r1" = r, "_r2" = r^2, 1), TRUE))
  gap <- function(age, period) wsum(fit, weights(age, period, function(s) switch(s, "_r1" = 0.8, "_r2" = 0.9^2 - 0.1^2), parts != ""))

  # Effect at each rank and the gradient, by age group, at each period
  out <- expand.grid(agegroup = c("1", "2", "3"), window = names(WINDOWS), rank = c(RANKS, NA), stringsAsFactors = FALSE)
  vals <- t(mapply(function(a, w, r) if (is.na(r)) gap(a, w) else at_rank(a, w, r), out$agegroup, out$window, out$rank))
  n_obs <- nobs(model)
  as_tibble(out) %>%
    mutate(what = ifelse(is.na(rank), "gradient 0.9 - 0.1", "effect at rank"),
           est = vals[, "est"], se = vals[, "se"], p = 2 * pnorm(-abs(est / se)), het_var = v, n_obs = n_obs)
}


# -----------------------------------
# Pooled response and its checks
# -----------------------------------

# One reg with every admin unit together
# or split by country, Andes or ratio with --check_splits (the checks go to pooled/tests/)
if (GROUPS == "pooled") {
  groups <- if (CHECK_SPLITS == "") one_group(panel) else if (CHECK_SPLITS == "country") country_groups(panel) else check_groups(panel)
  out_dir <- if (TEST_RUN) file.path(pooled_dir, "tests") else pooled_dir
  dir.create(out_dir, showWarnings = FALSE)
  write_results(list(pooled = run_groups(panel, groups)), out_dir, run_name("pooled"))
}


# ------------------------
# Terciles by het var
# ------------------------

# One reg per het var, all saved in one file
if (GROUPS == "terciles") {
  results <- setNames(lapply(run_vars, function(v) {
    message("het var: ", v)
    run_groups(panel, bin_groups(panel, v))
  }), run_vars)
  write_results(results, het_dir, run_name("het"))
}


# -----------------------
# Subsample profiles
# -----------------------

# The profile's response minus the comparison's, at every day size and period, from the same reg
add_difference <- function(res) {
  d <- expand.grid(agegroup = c("1", "2", "3"), day_mm = DAYS_MM, window = names(WINDOWS), stringsAsFactors = FALSE)
  sums <- t(mapply(function(age, x, w) {
    wp <- coef_weights(paste(age, "profile", sep = "_"), x, WINDOWS[[w]])
    wc <- coef_weights(paste(age, "comparison", sep = "_"), x, WINDOWS[[w]])
    wsum(res$coefs, c(wp, -wc))
  }, d$agegroup, d$day_mm, d$window))
  diff <- as_tibble(d) %>% mutate(group = "difference", est = sums[, "est"], se = sums[, "se"],
                                  p = 2 * pnorm(-abs(est / se)), n_obs = res$coefs$n_obs, placebo_joint_p = NA_real_)
  res$effects <- bind_rows(res$effects, diff)
  res
}

# One reg per profile of the chosen version (or the one profile of --profile):
# its admin units vs every other admin unit
if (GROUPS == "subsample") {
  members <- read_csv(file.path(subsample_dir, "profiles.csv"), show_col_types = FALSE) %>% filter(version == VERSION)
  profile_ids <- sort(unique(members$profile))
  if (PROFILE != "") profile_ids <- as.integer(PROFILE)
  results <- setNames(lapply(profile_ids, function(k) {
    m <- filter(members, profile == k)
    message("version ", VERSION, ", profile ", k, ": ", sum(m$in_profile), " admin units")
    groups <- transmute(m, admin_code, group = if_else(in_profile, "profile", "comparison"))
    add_difference(run_groups(panel, groups))
  }), paste0("profile_", profile_ids))
  write_results(results, subsample_dir, run_name("subsample"))
}


# -------------------
# Rank gradients
# -------------------

# The rank reg of each het var that has one, in one file
if (GROUPS == "rank") {
  res <- bind_rows(lapply(intersect(run_vars, RANK_VARS), run_rank))
  write_csv(res, file.path(gradient_dir, paste0(run_name("gradient"), ".csv")))
  message("wrote ", file.path(gradient_dir, paste0(run_name("gradient"), ".csv")))
}
