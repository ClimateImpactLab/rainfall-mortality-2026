#========================================================================================#
#' Ad hoc: figures for the urban-share diagnostics (diag_urban.R; SCRATCH/diag_urban/)
#'
#'   diag_vars_placebo.pdf    (when run for all variables, diag_urban.R --var=) each variable's slope
#'                            at t+1 (placebo) and t + t-1, with and without unit-specific trends
#'   diag_urban_lags.pdf      urban slope (headline summary) at t+1, t, t-1: all units, without the
#'                            Philippines, with unit-specific linear trends
#'   diag_urban_specs.pdf     urban slope (t + t-1) under each one-at-a-time change
#'   diag_urban_phl_rates.pdf Philippines: death rate by urban group and year (what unit trends absorb)
#'   diag_urban_quad_lags.pdf urban slope at t+1, t, t-1: cubic vs quadratic, with and without
#'                            ADM1 x year x urban-group FE
#'   diag_pooled_lags.pdf     pooled effect (no heterogeneity) at t+1 ... t-2: cubic vs quadratic
#'   tables/tab_diag_country_shares.tex  each country's share of the identifying variation (FE- and
#'                            control-residualised exposure, weighted by deaths), by exposure
#' Run on a login node: VI_HAZARD=precip Rscript adhoc/precip_urban/diag_urban_figures.R
#' (VI_HAZARD=precip_rel: figure 1 only, from its own SCRATCH/diag_urban/)
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "diag_urban")
d0 <- map(list.files(IN, "csv$", full.names = TRUE),
          \(x) read_csv(x, show_col_types = FALSE, col_types = cols(window = "c", agegroup = "c"))) |>
  bind_rows()
d <- d0 |>
  filter(summary == HEADLINE, term == "slope") |>
  mutate(age = factor(age, AGES), lo = est - 1.96 * se, hi = est + 1.96 * se)

# --- 1. slope by lag (the placebo specs: t+1, t, t-1)
lag_specs <- c(placebo = "all units", drop_PHL_placebo = "without the Philippines",
               unit_trend_placebo = "unit-specific linear trends")
l <- d |> filter(spec %in% names(lag_specs), window %in% c("t+1", "t", "t-1")) |>
  mutate(spec = factor(lag_specs[spec], lag_specs), window = factor(window, c("t+1", "t", "t-1")))
p <- ggplot(l, aes(window, est, colour = spec)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.3) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = setNames(c(CORAL, BLUE, "grey40"), lag_specs), name = NULL) +
  labs(x = "rain in year (t+1 = next year: a placebo)",
       y = paste0("urban slope: most minus least urban unit\n(% change in deaths ", EFFECT_SHORT, ", 95% CI)")) +
  theme_deck(10) + theme(legend.position = "top")
save_pdf(p, "diag_urban_lags.pdf", w = 10, h = 4.2)

# --- all variables: slope at t+1 (placebo) and t + t-1, current FE vs unit-specific trends
vf <- list.files(IN, "^(placebo|unit_trend_placebo)(__.*)?\\.csv$", full.names = TRUE)
if (length(vf) > 2) {
  v <- map(vf, \(x) read_csv(x, show_col_types = FALSE, col_types = cols(window = "c", agegroup = "c")) |>
             mutate(var = if ("var" %in% names(pick(everything()))) var else "urban_share")) |>
    bind_rows() |>
    filter(summary == HEADLINE, term == "slope", window %in% c("t+1", "sum")) |>
    left_join(select(VARS, var, name), by = "var") |>
    mutate(age = factor(age, AGES), name = factor(name, rev(VARS$name)),
           fe = factor(ifelse(spec == "placebo", "current FE", "unit-specific trends"), c("current FE", "unit-specific trends")),
           window = factor(ifelse(window == "sum", "t + t-1 (the effect)", "t+1 (placebo)"),
                           c("t + t-1 (the effect)", "t+1 (placebo)")),
           lo = est - 1.96 * se, hi = est + 1.96 * se)
  p <- ggplot(v, aes(est, name, colour = window)) +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = -0.55), size = 0.2) +
    facet_grid(fe ~ age, scales = "free_x") +
    scale_colour_manual(values = c(`t + t-1 (the effect)` = CORAL, `t+1 (placebo)` = "grey45"), name = NULL) +
    labs(x = paste0("slope: most minus least vulnerable unit (% change in deaths ", EFFECT_SHORT, ", 95% CI)"), y = NULL) +
    theme_deck(8) + theme(legend.position = "top", panel.grid.major.y = element_blank())
  save_pdf(p, "diag_vars_placebo.pdf", w = 10, h = 6)
  print(v |> mutate(e = sprintf("%.2f (%.2f)", est, se)) |> select(fe, var, age, window, e) |>
          pivot_wider(names_from = c(window), values_from = e) |> arrange(fe, var, age), n = Inf)
}

if (HAZARD == "precip") {
# --- 2. slope (t + t-1) under each change
groups <- list(
  `Baseline` = c(base = "step 3 spec"),
  `Lags` = c(t_only = "t only", lag2 = "t, t-1, t-2 (t + t-1 shown)"),
  `Functional form` = c(linear_only = "annual total only (P)", days100 = "days > 100 mm (per day)",
                        chirps = "CHIRPS polynomial"),
  `FE and trends` = c(fe_country_year = "country x year FE only", fe_urban_cy = "+ urban group x country x year FE",
                      trend_r = "+ urban x linear year trend", unit_trend = "+ unit-specific linear trends"),
  `Weights / model` = c(pois_unitw = "Poisson, units weighted equally", ols_popw = "OLS rate, pop-weighted",
                        ols_unw = "OLS rate, unweighted"),
  `Drought control` = c(drought_nohet = "drought not x urban", no_drought = "no drought control"),
  `Sample` = c(from_1990 = "from 1990", no_covid = "without 2020-22", drop_USA = "without USA",
               drop_JPN = "without Japan", drop_BRA = "without Brazil", drop_MEX = "without Mexico",
               drop_COL_ECU = "without COL, ECU", drop_PHL = "without the Philippines", only_PHL = "Philippines only")
)
lab <- unlist(unname(groups)); grp <- rep(names(groups), lengths(groups)); names(grp) <- names(lab)
s <- d |> filter(spec %in% names(lab), window == "sum") |>
  mutate(group = factor(grp[spec], names(groups)), label = factor(lab[spec], rev(lab)),
         hl = spec %in% c("drop_PHL", "unit_trend", "only_PHL"))
p <- ggplot(s, aes(est, label, colour = hl)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25) +
  facet_grid(group ~ age, scales = "free", space = "free_y") +
  scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = CORAL), guide = "none") +
  coord_cartesian(xlim = c(-1.6, 1.2)) +
  labs(x = "urban slope, one 50-mm day, t + t-1 (% of annual deaths, 95% CI; Philippines only: off the scale for some ages)",
       y = NULL) +
  theme_deck(8) + theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_pdf(p, "diag_urban_specs.pdf", w = 10, h = 6.2)

# --- 3. Philippines: death rates by urban group over time
u <- readRDS(UNITS_FILE) |> filter(in_sample, !is.na(urban_share)) |> mutate(r = pct_rank(urban_share))
ph <- readRDS(PANEL_FILE) |> filter(iso == "PHL") |> inner_join(select(u, admin_code, r), by = "admin_code") |>
  mutate(group = case_when(r == min(u$r) ~ "no urban population",
                           r < median(r[r > min(u$r)]) ~ "less urban half", TRUE ~ "more urban half")) |>
  group_by(year, agegroup, group) |>
  summarise(rate = 1e5 * sum(deaths, na.rm = TRUE) / sum(population[!is.na(deaths)]), .groups = "drop") |>
  mutate(age = factor(AGES[as.character(agegroup)], AGES))
p <- ggplot(ph, aes(year, rate, colour = group)) +
  geom_line(linewidth = 0.8) + geom_point(size = 0.8) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c(`no urban population` = CORAL, `less urban half` = "grey50", `more urban half` = BLUE),
                      name = "Philippine municipalities:") +
  labs(x = NULL, y = "deaths per 100,000") +
  theme_deck(10) + theme(legend.position = "top")
save_pdf(p, "diag_urban_phl_rates.pdf", w = 10, h = 4)

# --- 4. urban slope by lag: cubic vs quadratic, current FE vs + ADM1 x year x urban group
q_specs <- c(placebo = "cubic", quad_placebo = "quadratic",
             adm1_urban_placebo = "cubic + ADM1 x year x urban group FE",
             quad_adm1_urban_placebo = "quadratic + ADM1 x year x urban group FE")
q <- d |> filter(spec %in% names(q_specs), window %in% c("t+1", "t", "t-1")) |>
  mutate(spec = factor(q_specs[spec], q_specs), window = factor(window, c("t+1", "t", "t-1")))
QCOL <- setNames(c(CORAL, BLUE, "#F4A3AF", "#9DBFF7"), q_specs)
p <- ggplot(q, aes(window, est, colour = spec)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = QCOL, name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = "rain in year (t+1 = next year: a placebo)",
       y = paste0("urban slope: most minus least urban unit\n(% change in deaths ", EFFECT_SHORT, ", 95% CI)")) +
  theme_deck(10) + theme(legend.position = "top")
save_pdf(p, "diag_urban_quad_lags.pdf", w = 10, h = 4.4)

# --- 5. pooled effect by lag (no heterogeneity): cubic vs quadratic, t+1 ... t-2
pl_specs <- c(pooled_cubic_event = "cubic", pooled_quad_event = "quadratic")
pl <- d0 |> filter(spec %in% names(pl_specs), term == "median", window %in% c("t+1", "t", "t-1", "t-2"),
                   summary %in% c("x50", "x100")) |>
  mutate(spec = factor(pl_specs[spec], pl_specs), window = factor(window, c("t+1", "t", "t-1", "t-2")),
         summary = factor(SUMMARY_LAB[summary], SUMMARY_LAB), age = factor(age, AGES),
         lo = est - 1.96 * se, hi = est + 1.96 * se)
p <- ggplot(pl, aes(window, est, colour = spec)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.3) +
  facet_grid(summary ~ age, scales = "free_y") +
  scale_colour_manual(values = c(cubic = CORAL, quadratic = BLUE), name = NULL) +
  labs(x = "rain in year (t+1 = next year: a placebo)",
       y = "% change in annual deaths (95% CI)") +
  theme_deck(10) + theme(legend.position = "top")
save_pdf(p, "diag_pooled_lags.pdf", w = 10, h = 5)

# --- 6. which countries identify the response: share of the residual exposure variation
suppressPackageStartupMessages(library(fixest))
uy <- load_panel() |>
  group_by(admin_code, iso, fe_adm1, year) |>
  summarise(across(c(prcp_poly_1, prcp_poly_2, prcp_poly_3, spi12_dry, spi12_dry_lag1, tavg_1, tavg_2), first),
            w = sum(deaths, na.rm = TRUE), .groups = "drop") |>
  mutate(cubic = 50 * prcp_poly_1 + 50^2 * prcp_poly_2 + 50^3 * prcp_poly_3,
         quad = 50 * prcp_poly_1 + 50^2 * prcp_poly_2, total = prcp_poly_1) |>
  group_by(admin_code) |> mutate(z = (cubic - mean(cubic)) / sd(cubic)) |> ungroup()
share <- function(v) {
  m <- feols(as.formula(paste(v, "~ spi12_dry + spi12_dry_lag1 + tavg_1 + tavg_2 | admin_code + iso^year + fe_adm1^year")),
             filter(uy, is.finite(.data[[v]])), weights = ~w, notes = FALSE)
  dd <- filter(uy, is.finite(.data[[v]]))[obs(m), ]; dd$res <- resid(m)
  dd |> group_by(iso) |> summarise(ss = sum(w * res^2)) |> transmute(iso, !!v := ss / sum(ss))
}
sh <- uy |> group_by(iso) |> summarise(deaths = sum(w)) |> mutate(deaths = deaths / sum(deaths)) |>
  left_join(reduce(map(c("cubic", "quad", "total", "z"), share), full_join, by = "iso"), by = "iso") |>
  arrange(desc(cubic))
n80 <- map_int(c("deaths", "cubic", "quad", "total", "z"), \(v) which(cumsum(sort(sh[[v]], decreasing = TRUE)) > 0.8)[1])
top <- bind_rows(head(sh, 8) |> mutate(across(-iso, \(x) sprintf("%.1f", 100 * x))),
                 tibble(iso = "Countries for 80\\%", !!!setNames(as.list(as.character(n80)), c("deaths", "cubic", "quad", "total", "z"))))
tex <- c("\\begin{tabular}{lrrrrr}", "\\toprule",
         "Country & Deaths & Cubic, 50 mm & Quadratic, 50 mm & Annual total & Cubic, z within unit\\\\", "\\midrule",
         sprintf("%s & %s & %s & %s & %s & %s\\\\", top$iso, top$deaths, top$cubic, top$quad, top$total, top$z)[1:8],
         "\\midrule",
         sprintf("%s & %s & %s & %s & %s & %s\\\\", top$iso, top$deaths, top$cubic, top$quad, top$total, top$z)[9],
         "\\bottomrule", "\\end{tabular}")
writeLines(tex, file.path(TAB_DIR, "tab_diag_country_shares.tex"))
message("wrote tables/tab_diag_country_shares.tex")
print(top)

}
