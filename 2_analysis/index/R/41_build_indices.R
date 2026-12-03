#========================================================================================#
#' Step 4a: the drought vulnerability indices for step 4: 5 concepts, 6 variables: poor (income),
#' rural (urban share), farming (cropland, rainfed cropland), unirrigated (irrigated share), hot
#' (mean temperature). Dry and erratic are dropped (Tom, 2026-12-02).
#'
#' Same construction as 12_candidate_indices.R: signed percentile ranks, concept scores
#' (farming = PC1 of its two ranks, countries weighted equally, re-ranked), then
#'   additive  mean of the 5 concept ranks
#'   bundle    geometric mean
#'   weakest   minimum
#'   pca_vars, pca_concepts   PC1 of the 6 variable ranks / of the 5 concept ranks
#' each re-ranked to a percentile, over all units ("all") or within country group ("within").
#'
#' Outputs: SCRATCH/indices_step4.rds (used by every later step);
#'          output/figures/drought_vi/map_indices_step4_<cut>.png,
#'          tables/tab_step4_pca_all.tex, tab_step4_cor_all.tex
#' Run: sbatch 2_analysis/index/slurm/41_build_indices.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")

STEP4_VARS <- c("log_gdppc", "urban_share", "cropland_share", "rainfed_share_land", "irrigated_share", "tavg_mean")   # + hot (Tom, 2026-12-02); dry, erratic dropped
V4 <- filter(VARS, var %in% STEP4_VARS)
CONCEPTS4 <- unique(V4$concept)
SCHEMES4 <- c(additive = "Concepts: additive", bundle = "Concepts: bundle (geo. mean)",
              weakest = "Concepts: weakest link (min)",
              pca_vars = "PCA: 6 variables", pca_concepts = "PCA: 5 concepts")
# PCA (added 2026-12-02, Tom): PC1 of the 5 variable ranks (farming counted twice), and PC1 of the
# 4 concept ranks (farming = one concept); countries weighted equally; sign set so loadings sum > 0
pca_load <- list()

units <- readRDS(UNITS_FILE) |> filter(in_sample, if_all(all_of(STEP4_VARS), \(x) !is.na(x)))
w <- country_weights(units$country_group)
message("units: ", nrow(units), "; concepts: ", paste(CONCEPTS4, collapse = ", "))

rank_by <- function(x, cut) if (cut == "all") pct_rank(x) else ave(x, units$country_group, FUN = pct_rank)

build <- function(cut) {
  R <- map(set_names(V4$var), \(v) rank_by(V4$dir[V4$var == v] * units[[v]], cut)) |> as_tibble()
  farm <- pc1(R[c("cropland_share", "rainfed_share_land")], w)
  C <- map(set_names(CONCEPTS4), \(k) {
    vs <- V4$var[V4$concept == k]
    if (length(vs) == 1) R[[vs]] else rank_by(farm$score, cut)
  }) |> as_tibble()
  pv <- pc1(R, w)
  pc <- pc1(C, w)
  pca_load[[cut]] <<- bind_rows(
    tibble(index = "PCA: 6 variables", cut = cut, term = names(pv$loadings), loading = pv$loadings, var_share = pv$var_share),
    tibble(index = "PCA: 5 concepts", cut = cut, term = names(pc$loadings), loading = pc$loadings, var_share = pc$var_share))
  bind_cols(
    select(units, admin_code, iso, country_group),
    rename_with(C, \(x) paste0("c_", tolower(x))),
    tibble(additive = rank_by(rowMeans(C), cut),
           bundle = rank_by(exp(rowMeans(log(C))), cut),
           weakest = rank_by(do.call(pmin, C), cut),
           pca_vars = rank_by(pv$score, cut),
           pca_concepts = rank_by(pc$score, cut))
  ) |> mutate(cut = cut)
}
idx <- bind_rows(build("all"), build("within"))
saveRDS(idx, file.path(SCRATCH, "indices_step4.rds"))
message("wrote ", file.path(SCRATCH, "indices_step4.rds"))
loads <- bind_rows(pca_load)
print(loads, n = Inf)
# PCA loadings table: one block per PCA (header row with the variance share), midrule between them
LAB <- c(log_gdppc = "Poor: income", urban_share = "Rural: urban share", cropland_share = "Farming: cropland",
         rainfed_share_land = "Farming: rainfed", irrigated_share = "Unirrigated: irrigated share",
         tavg_mean = "Hot: temperature", Poor = "Poor", Rural = "Rural", Farming = "Farming",
         Unirrigated = "Unirrigated", Hot = "Hot")
for (k in "all") {
  lt <- filter(loads, cut == k)
  block <- function(ix, title) {
    d <- filter(lt, index == ix)
    c(sprintf("\\multicolumn{2}{@{}l}{\\textit{%s (PC1 explains %d\\%%)}}\\\\", title, round(100 * d$var_share[1])),
      sprintf("\\quad %s & %.2f\\\\", LAB[d$term], d$loading))
  }
  tex <- c("\\begin{tabular}{@{}lr@{}}", "\\toprule", " & Loading\\\\", "\\midrule",
           block("PCA: 6 variables", "PCA of the 6 variables"), "\\midrule",
           block("PCA: 5 concepts", "PCA of the 5 concepts"), "\\bottomrule", "\\end{tabular}")
  writeLines(tex, file.path(TAB_DIR, paste0("tab_step4_pca_", k, ".tex")))
}

# How the schemes relate to each other and to the rural rank (Spearman, countries weighted equally)
cors <- map(c("all", "within"), \(k) {
  d <- filter(idx, cut == k)
  C <- wcor(d[c(names(SCHEMES4), "c_rural", "c_poor")], w)
  as_tibble(C, rownames = "x") |> mutate(cut = k)
}) |> bind_rows()
print(cors, width = Inf)
tab <- cors |> filter(x %in% names(SCHEMES4)) |>
  transmute(Index = SCHEMES4[x], Cut = ifelse(cut == "all", "all units", "within country"),
            `vs additive` = additive, `vs bundle` = bundle, `vs weakest` = weakest,
            `vs PCA vars` = pca_vars, `vs PCA concepts` = pca_concepts,
            `vs rural` = c_rural, `vs poor` = c_poor)
write_tex(filter(tab, Cut == "all units") |> select(-Cut), "tab_step4_cor_all.tex")

# Maps: one figure per cut (main slides: all units; appendix: within country), 3 schemes side by side
m <- read_map(units$admin_code)
for (k in c("all", "within")) {
  mk <- left_join(m, filter(idx, cut == k), by = "admin_code")
  panels <- map(names(SCHEMES4), \(s) map_panel(
    mk, s, title = SCHEMES4[[s]],
    breaks = c(0.1, 0.5, 0.9), labels = c("p10", "p50", "p90"), legend = "index rank\n(darker = more\nvulnerable)"))
  p <- wrap_plots(panels, ncol = 3) + plot_layout(guides = "collect") +
    plot_annotation(title = ifelse(k == "all", "Ranks over all units", "Ranks within country"),
                    theme = theme(plot.title = element_text(colour = INK, size = 12)))
  save_png(p, paste0("map_indices_step4_", k, ".png"), w = 12, h = 5.4)
}
