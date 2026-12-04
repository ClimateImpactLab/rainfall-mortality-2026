
# ============================================================================
# checks/04_randomization.R
#
# Randomization test of the placebo in the pooled response: how large does a
# placebo get by chance, without relying on the ADM1 SEs?
#
# Each draw keeps everything as it is but replaces next year's rainfall by
# the admin unit's own rainfall from randomly drawn years, and reruns the
# pooled regression. All admin units of a block get the same reshuffle, so
# the rainfall of nearby places stays correlated, as it really is:
#  - ADM1 blocks: one reshuffle per ADM1
#  - country blocks: one per country, the more cautious version
# The p-value is the share of draws with a placebo at least as far from 0 as
# the real one, at each day size and for the whole curve.
#
# Options (--part, --level, --seed, and --fe, --product, --sample as in
# 03_regs.R): see "Options and paths" below.
#
# Output: one csv per draw in checks/randomization/, the figure of all draws
# at 200 mm in figures/, and the p-values table in tables/
# (output/data/extreme_precip/global-annual/)
#
# Run from the global_annual folder:
#   sbatch --array=1-2000 checks/run_checks.sbatch randomization
#   Rscript checks/04_randomization.R --part=combine   (on a compute node)
# ============================================================================


# -----------------------------
# Packages
# -----------------------------

library(ggplot2)


# -----------------------------
# Options and paths
# -----------------------------

# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# Options, default first:
#  - part = draw | combine
#      draw runs one reshuffle, combine compares all of them with the real placebo
#  - level = adm1 | country
#      reshuffle years by ADM1 or by country
#  - seed = a number
#      which draw, so each one can be rerun exactly
PART <- get_arg("part", "draw")
LEVEL <- get_arg("level", "adm1")
SEED <- as.integer(get_arg("seed", "1"))
stopifnot(PART %in% c("draw", "combine"), LEVEL %in% c("adm1", "country"), SEED >= 1)

# Where the draws are saved, one csv each
rand_dir <- file.path(results_dir, "checks", "randomization")
dir.create(rand_dir, recursive = TRUE, showWarnings = FALSE)


# -----------------------------
# Placebo of one fit
# -----------------------------

# The placebo of one day of x mm (100 to 250 mm) by age group, and the joint
# statistic of the whole placebo curve (chi2, 3 df: the 3 t+1 coefs all 0)
placebo_of <- function(f) {
  out <- expand.grid(agegroup = names(ages), day_mm = c(100, 150, 200, 250), stringsAsFactors = FALSE)
  sums <- t(mapply(function(age, x) wsum(f, coef_weights(paste(age, "all", sep = "_"), x, "t+1")),
                   out$agegroup, out$day_mm))
  chi2 <- sapply(names(ages), function(age) {
    nm <- paste0("cell::", age, "_all:prcp_poly_", 1:3, "_lead1")
    as.numeric(t(f$b[nm]) %*% solve(f$V[nm, nm]) %*% f$b[nm])
  })
  as_tibble(out) %>% mutate(est = sums[, "est"], se = sums[, "se"], chi2 = chi2[agegroup])
}


# -----------------------------
# One draw
# -----------------------------

# Next year's rainfall replaced by the admin unit's rainfall from reshuffled years, then the pooled regression
one_draw <- function() {
  
  # The panel of the pooled regression, and each admin unit's block
  panel <- load_panel()
  panel$block <- if (LEVEL == "adm1") panel$adm1_code else panel$iso

  # Each admin unit's rainfall terms at t, one row per year
  rain_now <- distinct(panel, admin_code, block, year, prcp_poly_1, prcp_poly_2, prcp_poly_3)

  # One random number per block and year.
  # A unit's years sorted by them give its reshuffled order, so the units of
  # a block with the same years get the same reshuffle
  set.seed(SEED)
  draws <- rain_now %>% distinct(block, year) %>% mutate(u = runif(n()))
  fake <- rain_now %>%
    left_join(draws, by = c("block", "year")) %>%
    group_by(admin_code) %>%
    mutate(from_year = year[order(u)]) %>%
    ungroup() %>%
    select(admin_code, year, from_year) %>%
    left_join(select(rain_now, admin_code, from_year = year, prcp_poly_1_lead1 = prcp_poly_1,
                     prcp_poly_2_lead1 = prcp_poly_2, prcp_poly_3_lead1 = prcp_poly_3),
              by = c("admin_code", "from_year")) %>%
    select(-from_year)

  # The real rainfall at t+1 swapped for the reshuffled one
  panel <- panel %>%
    select(-prcp_poly_1_lead1, -prcp_poly_2_lead1, -prcp_poly_3_lead1) %>%
    left_join(fake, by = c("admin_code", "year"))
  stopifnot(!anyNA(panel$prcp_poly_1_lead1))


  # The pooled regression on the reshuffled data, and its placebo
  out <- placebo_of(run_groups(panel, one_group(panel))$coefs) %>%
    mutate(level = LEVEL, seed = SEED, fe = FE_SET, product = PRODUCT, sample = SAMPLE)
  out_file <- file.path(rand_dir, paste0("draw_", LEVEL, "_", FE_SET, "_", PRODUCT, "_", SEED, ".csv"))
  write_csv(out, out_file)
  message("wrote ", out_file)
}


# ----------------------------------
# All draws vs the real placebo
# ----------------------------------

# p-values, figure and table from all draws
combine <- function() {
  # Real placebo from the main pooled runs (ERA5-Land, full panel)
  real <- bind_rows(lapply(c("main", "saturated"), function(fe) {
    f <- readRDS(file.path(pooled_dir, paste0("pooled_new_", fe, "_coefs.rds")))[["pooled"]]
    placebo_of(f) %>% mutate(fe = fe)
  })) %>% rename(real_est = est, real_se = se, real_chi2 = chi2)


  # The placebos of all draws, ERA5-Land
  fake <- bind_rows(lapply(list.files(rand_dir, pattern = "^draw_.*_era5land_[0-9]+\\.csv$", full.names = TRUE),
                           read_csv, show_col_types = FALSE,
                           col_types = cols(agegroup = col_character(), .default = col_guess())))
  message(nrow(distinct(fake, level, fe, seed)), " draws read")


  # Share of draws at least as far from 0 as the real placebo
  rand_p <- fake %>%
    left_join(real, by = c("fe", "agegroup", "day_mm")) %>%
    group_by(level, fe, agegroup, day_mm) %>%
    summarize(p_size = mean(abs(est) >= abs(first(real_est))), p_joint = mean(chi2 >= first(real_chi2)),
              .groups = "drop")


  # Figure: placebos of all draws at 200 mm (gray), the real one (red)
  d <- fake %>%
    filter(day_mm == 200) %>%
    mutate(age = factor(ages[agegroup], levels = ages),
           col = factor(paste0(fe_names[fe], ", ", ifelse(level == "adm1", "ADM1", "country"), " blocks"),
                        levels = c("main FE, ADM1 blocks", "main FE, country blocks",
                                   "saturated FE, ADM1 blocks", "saturated FE, country blocks")))
  lines_real <- d %>%
    distinct(col, fe) %>%
    left_join(real %>% filter(day_mm == 200) %>% mutate(age = factor(ages[agegroup], levels = ages)),
              by = "fe", relationship = "many-to-many")
  p <- ggplot(d, aes(x = est)) +
    geom_histogram(bins = 40, fill = "#8a8a85", color = NA) +
    geom_vline(data = lines_real, aes(xintercept = real_est), color = "#c0392b", linewidth = 0.7) +
    facet_grid(age ~ col, scales = "free") +
    labs(x = "placebo at 200 mm (% change in annual deaths): reshuffled next-year rain (gray), real (red)", y = "draws") +
    theme_minimal(base_size = 8) +
    theme(panel.grid.minor = element_blank(), axis.text = element_text(color = ink), strip.text = element_text(face = "bold"))
  ggsave(file.path(figures_dir, "checks_randomization.pdf"), p, width = 8, height = 5.5)


  # Table rows: FE x age x (200 and 250 mm, whole curve
  # Columns: the real placebo, its p-value from the ADM1 SEs, from randomization with ADM1 blocks and with country blocks
  p_txt <- function(p) if (length(p) != 1 || is.na(p)) "" else if (p < 0.001) "$<$0.001" else formatC(p, format = "f", digits = 3)
  lines <- c()
  for (fe_ in c("main", "saturated")) {
    for (age in names(ages)) {
      for (x in c(200, 250, NA)) {
        r <- real %>% filter(fe == fe_, agegroup == age, day_mm == if (is.na(x)) 200 else x)
        if (is.na(x)) {
          est_txt <- ""
          p_se <- pchisq(r$real_chi2, df = 3, lower.tail = FALSE)
          rp <- function(lv) rand_p$p_joint[rand_p$fe == fe_ & rand_p$agegroup == age & rand_p$level == lv & rand_p$day_mm == 200]
        } else {
          est_txt <- formatC(r$real_est, format = "f", digits = 2)
          p_se <- 2 * pnorm(-abs(r$real_est / r$real_se))
          rp <- function(lv) rand_p$p_size[rand_p$fe == fe_ & rand_p$agegroup == age & rand_p$level == lv & rand_p$day_mm == x]
        }
        lead <- paste0(if (age == "1" && identical(x, 200)) fe_names[[fe_]] else "", " & ",
                       if (identical(x, 200)) ages[[age]] else "", " & ", if (is.na(x)) "joint" else paste(x, "mm"))
        lines <- c(lines, paste0(paste(lead, est_txt, p_txt(p_se), p_txt(rp("adm1")), p_txt(rp("country")), sep = " & "), " \\\\"))
      }
      if (!(fe_ == "saturated" && age == "3")) lines <- c(lines, "\\midrule")
    }
  }
  writeLines(lines, file.path(tables_dir, "checks_placebo_p.tex"))
  message("wrote figures/checks_randomization.pdf and tables/checks_placebo_p.tex")
}


# -----------------------------
# Run
# -----------------------------

# One draw, or all draws together
if (PART == "draw") one_draw() else combine()
