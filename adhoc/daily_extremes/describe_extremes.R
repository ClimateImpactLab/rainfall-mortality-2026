#========================================================================================#
#' Ad hoc: describe the locally extreme rain-day measures for the precip_rel deck
#' (ERA5-LAND-GLOBAL/combined/daily_rain_extremes/, built by 07_daily_rain_extremes.R).
#' Regression-sample units and unit-years only (the precip_rel panel).
#'
#'   extremes_thresholds_by_country.pdf  each unit's 99th-percentile and 1-in-10-year day (mm),
#'                                       by country: median and 10th-90th pct over units
#'   extremes_counts.pdf                 mean days per year above each threshold, by country
#'   tables/tab_extremes_measures.tex    the measures: mean days/yr, share of unit-years with
#'                                       any, SD within unit, corr with the main measure and
#'                                       with the annual rain total
#'   tables/tab_extremes_country_shares.tex  each country's share of the identifying variation
#'                                       (residual after the FE and controls, weighted by
#'                                       deaths), new measures vs the cubic (one 50-mm day)
#' Run on a login node: VI_HAZARD=precip_rel Rscript adhoc/daily_extremes/describe_extremes.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
stopifnot(HAZARD == "precip_rel")
suppressPackageStartupMessages(library(fixest))

DIR <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL/combined/daily_rain_extremes"
MEAS <- c(days_gt_p95_f20 = "> p95, 20 mm", days_gt_p99_f20 = "> p99, 20 mm (main)",
          days_gt_p999_f20 = "> p99.9, 20 mm", days_gt_p99 = "> p99, no floor",
          days_gt_rl2 = "> 1-in-2-yr day", days_gt_rl5 = "> 1-in-5-yr day", days_gt_rl10 = "> 1-in-10-yr day")

uy <- load_panel() |>
  group_by(admin_code, iso, fe_adm1, year) |>
  summarise(across(c(all_of(names(MEAS)), prcp_poly_1, prcp_poly_2, prcp_poly_3, spi12_dry, spi12_dry_lag1,
                     tavg_1, tavg_2), first),
            w = sum(deaths, na.rm = TRUE), .groups = "drop") |>
  mutate(cubic50 = 50 * prcp_poly_1 + 50^2 * prcp_poly_2 + 50^3 * prcp_poly_3)
units <- unique(uy$admin_code)
message(nrow(uy), " unit-years, ", length(units), " units")

# --- thresholds by country
thr <- data.table::fread(file.path(DIR, "era5land_daily_rain_extremes_thresholds.csv")) |>
  as_tibble() |> filter(admin_code %in% units) |>
  group_by(admin_code) |> summarise(across(c(p99_mm, rl10_mm), mean)) |>
  mutate(iso = sub("_.*", "", admin_code)) |>
  pivot_longer(c(p99_mm, rl10_mm), names_to = "thr", values_to = "mm") |>
  mutate(thr = recode(thr, p99_mm = "99th percentile day", rl10_mm = "1-in-10-year day"))
tc <- thr |> group_by(iso, thr) |>
  summarise(med = median(mm), lo = quantile(mm, 0.1), hi = quantile(mm, 0.9), n = n(), .groups = "drop")
ord <- tc |> filter(thr == "99th percentile day") |> arrange(med) |> pull(iso)
p <- ggplot(tc, aes(med, factor(iso, ord), colour = thr)) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.2) +
  scale_colour_manual(values = c(`99th percentile day` = CORAL, `1-in-10-year day` = BLUE), name = NULL) +
  labs(x = "unit's own threshold, daily rain (mm): median over units, 10th-90th percentile", y = NULL) +
  theme_deck(9) + theme(legend.position = "top")
save_pdf(p, "extremes_thresholds_by_country.pdf", w = 10, h = 6.4)

# --- mean days per year above each threshold, by country
cnt <- uy |> group_by(iso) |>
  summarise(across(c(days_gt_p95_f20, days_gt_p99_f20, days_gt_p999_f20, days_gt_rl10), mean), .groups = "drop") |>
  pivot_longer(-iso, names_to = "m", values_to = "days") |> mutate(m = factor(MEAS[m], MEAS))
p <- ggplot(cnt, aes(days, factor(iso, ord), colour = m)) +
  geom_point(size = 1.6) +
  scale_x_continuous(trans = "sqrt", breaks = c(0.1, 0.5, 1, 2, 4, 8, 16)) +
  scale_colour_manual(values = setNames(c("grey60", CORAL, BLUE, INK), MEAS[c(1, 2, 3, 7)]), name = NULL) +
  labs(x = "mean days per year (square-root scale)", y = NULL) +
  theme_deck(9) + theme(legend.position = "top")
save_pdf(p, "extremes_counts.pdf", w = 10, h = 6.4)

# --- the measures, summarised
wsd <- function(v) sd(uy[[v]] - ave(uy[[v]], uy$admin_code))
tab <- tibble(Measure = unname(MEAS),
              `Days / yr` = map_dbl(names(MEAS), \(v) mean(uy[[v]])),
              `Share of unit-yrs with any` = map_dbl(names(MEAS), \(v) mean(uy[[v]] > 0)),
              `SD within unit` = map_dbl(names(MEAS), wsd),
              `Corr with main` = map_dbl(names(MEAS), \(v) cor(uy[[v]], uy$days_gt_p99_f20)),
              `Corr with annual total` = map_dbl(names(MEAS), \(v) cor(uy[[v]], uy$prcp_poly_1)))
write_tex(tab, "tab_extremes_measures.tex", digits = 2)
print(tab)

# --- which countries identify: share of the residual variation, weighted by deaths
share <- function(v) {
  m <- feols(as.formula(paste(v, "~ spi12_dry + spi12_dry_lag1 + tavg_1 + tavg_2 | admin_code + iso^year + fe_adm1^year")),
             uy, weights = ~w, notes = FALSE)
  d <- uy[obs(m), ]; d$res <- resid(m)
  d |> group_by(iso) |> summarise(ss = sum(w * res^2)) |> transmute(iso, !!v := ss / sum(ss))
}
vs <- c("cubic50", "days_gt_p99_f20", "days_gt_p999_f20", "days_gt_rl10")
sh <- uy |> group_by(iso) |> summarise(deaths = sum(w)) |> mutate(deaths = deaths / sum(deaths)) |>
  left_join(reduce(map(vs, share), full_join, by = "iso"), by = "iso") |> arrange(desc(days_gt_p99_f20))
n80 <- map_int(c("deaths", vs), \(v) which(cumsum(sort(sh[[v]], decreasing = TRUE)) > 0.8)[1])
top <- c("COL", "ECU", "PHL", head(setdiff(sh$iso, c("COL", "ECU", "PHL")), 6))
rows <- sh |> filter(iso %in% top) |> arrange(desc(days_gt_p99_f20))
fmt <- \(x) sprintf("%.1f", 100 * x)
tex <- c("\\begin{tabular}{lrrrrr}", "\\toprule",
         "Country & Deaths & Cubic, 50 mm & $>$ p99 (main) & $>$ p99.9 & $>$ 1-in-10-yr\\\\", "\\midrule",
         sprintf("%s & %s & %s & %s & %s & %s\\\\", rows$iso, fmt(rows$deaths), fmt(rows$cubic50),
                 fmt(rows$days_gt_p99_f20), fmt(rows$days_gt_p999_f20), fmt(rows$days_gt_rl10)),
         "\\midrule", sprintf("Countries for 80\\%% & %s\\\\", paste(n80, collapse = " & ")),
         "\\bottomrule", "\\end{tabular}")
writeLines(tex, file.path(TAB_DIR, "tab_extremes_country_shares.tex"))
message("wrote tables/tab_extremes_country_shares.tex")
print(mutate(sh, across(-iso, \(x) round(100 * x, 1))), n = 15)
print(n80)
