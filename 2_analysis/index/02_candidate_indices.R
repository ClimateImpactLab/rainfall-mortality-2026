#========================================================================================#
#' Step 1c: candidate drought vulnerability indices
#'
#' Units: reg-sample units with all 7 variables. Every scheme is built on the
#' oriented percentile ranks (higher = more vulnerable), once with ranks over all
#' units ("all") and once with ranks inside each country group ("within").
#' Continuous indices are turned back into percentile ranks (same cut) at the end.
#'
#'   equal         mean of the 7 ranks
#'   pca           PC1 of the 7 ranks (countries weighted equally)
#'   additive      concept scores (farming = PC1 of cropland, rainfed; the other
#'                 concepts are one variable each) -> rank -> mean
#'   bundle        same, geometric mean (CES rho = 0)
#'   weakest       same, minimum (rho = -Inf)
#'   flags         number of the 6 concepts in their top tercile (0-6)
#'
#' Outputs:
#'   SCRATCH/indices.rds                    every rank, concept score and index, both cuts
#'   output/figures/drought_vi/
#'     scheme_cor.pdf                       Spearman between schemes, both cuts
#'     top_quintile_by_country.pdf          share of each country's units in the top quintile (all-units cut)
#'     map_indices_all.png, map_indices_within.png
#'     tables/tab_pca_loadings.tex, tab_scheme_cor_*.tex, tab_all_vs_within.tex
#'
#' Run: sbatch 2_analysis/index/01_step1.sbatch
#========================================================================================#

source("/project/cil/home_dirs/tbearpark/rainfall/rainfall-mortality-2026/2_analysis/index/_common.R")

SCHEMES <- c(equal = "Equal average", pca = "PCA, one level", additive = "Concepts: additive",
             bundle = "Concepts: bundle (geo. mean)", weakest = "Concepts: weakest link (min)",
             flags = "Count of flags (0-6)")

units <- readRDS(UNITS_FILE) |>
  filter(in_sample, if_all(all_of(VARS$var), \(x) !is.na(x)))
w <- country_weights(units$country_group)
message("units: ", nrow(units), " in ", n_distinct(units$country_group), " country groups")

# Percentile rank over all units, or within country group
rank_by <- function(x, cut) {
  if (cut == "all") pct_rank(x) else ave(x, units$country_group, FUN = pct_rank)
}

# ---------------------------------------------------------------------------
# Build every scheme for one cut
# ---------------------------------------------------------------------------
build <- function(cut) {
  R <- map(set_names(VARS$var), \(v) rank_by(VARS$dir[VARS$var == v] * units[[v]], cut)) |> as_tibble()

  # One level
  equal <- rowMeans(R)
  pca <- pc1(R, w)

  # Within concept: farming has two variables -> PC1, the rest one each
  farm <- pc1(R[c("cropland_share", "rainfed_share_land")], w)
  C <- map(set_names(CONCEPTS), \(k) {
    vs <- VARS$var[VARS$concept == k]
    if (length(vs) == 1) R[[vs]] else rank_by(farm$score, cut)
  }) |> as_tibble()

  idx <- tibble(
    equal = rank_by(equal, cut),
    pca = rank_by(pca$score, cut),
    additive = rank_by(rowMeans(C), cut),
    bundle = rank_by(exp(rowMeans(log(C))), cut),
    weakest = rank_by(do.call(pmin, C), cut),
    flags = rowSums(C > 2 / 3)
  )

  list(
    data = bind_cols(
      select(units, admin_code, iso, country_group),
      rename_with(R, \(x) paste0("r_", x)),
      rename_with(C, \(x) paste0("c_", tolower(x))),
      idx
    ) |> mutate(cut = cut),
    loadings = tibble(var = names(pca$loadings), loading = pca$loadings, cut = cut),
    var_share = pca$var_share,
    farm_loadings = farm$loadings, farm_var_share = farm$var_share
  )
}

res <- map(c(all = "all", within = "within"), build)
indices <- bind_rows(map(res, "data"))
saveRDS(indices, file.path(SCRATCH, "indices.rds"))
message("wrote ", file.path(SCRATCH, "indices.rds"))

# ---------------------------------------------------------------------------
# PC1 loadings and variance share
# ---------------------------------------------------------------------------
load_tab <- bind_rows(map(res, "loadings")) |>
  left_join(select(VARS, var, name), by = "var") |>
  select(Variable = name, cut, loading) |>
  pivot_wider(names_from = cut, values_from = loading) |>
  bind_rows(tibble(Variable = "Variance share of PC1",
                   all = res$all$var_share, within = res$within$var_share)) |>
  rename(`All units` = all, `Within country` = within)
write_tex(load_tab, "tab_pca_loadings.tex")
message("\nPC1 of the 7 ranks:"); print(load_tab)
for (k in names(res)) {
  message(sprintf("farming PC1 (%s): loadings %s, var share %.2f", k,
                  paste(sprintf("%.2f", res[[k]]$farm_loadings), collapse = ", "), res[[k]]$farm_var_share))
}

# ---------------------------------------------------------------------------
# How much the schemes agree
# ---------------------------------------------------------------------------
scheme_cor <- function(k) {
  d <- filter(indices, cut == k)
  C <- wcor(d[names(SCHEMES)], w)
  dimnames(C) <- list(SCHEMES, SCHEMES)
  C
}
SC <- map(c(all = "all", within = "within"), scheme_cor)
write_tex(as_tibble(SC$all, rownames = " "), "tab_scheme_cor_all.tex")
write_tex(as_tibble(SC$within, rownames = " "), "tab_scheme_cor_within.tex")
message("\nSpearman between schemes (all units):"); print(round(SC$all, 2))

sl <- imap(SC, \(C, k) {
  as.data.frame(as.table(C)) |> setNames(c("a", "b", "rho")) |>
    mutate(i = match(a, SCHEMES), j = match(b, SCHEMES),
           cut = if (k == "all") "Ranks across all units" else "Ranks within country") |>
    filter(i > j)
}) |> bind_rows() |>
  mutate(a = factor(a, SCHEMES), b = factor(b, rev(SCHEMES)))
p <- ggplot(sl, aes(a, b, fill = rho)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", rho), colour = abs(rho) > 0.55), size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white")) +
  scale_fill_gradientn(colours = COR_RAMP, limits = c(-1, 1), name = "Spearman") +
  facet_wrap(~cut) +
  labs(x = NULL, y = NULL) +
  theme_deck(10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
save_pdf(p, "scheme_cor.pdf", w = 10, h = 5)

# Same scheme, all-units cut vs within-country cut
avw <- map(names(SCHEMES), \(s) {
  tibble(Scheme = SCHEMES[[s]],
         Spearman = wcor(cbind(indices[[s]][indices$cut == "all"], indices[[s]][indices$cut == "within"]), w)[1, 2])
}) |> bind_rows()
write_tex(avw, "tab_all_vs_within.tex")
message("\nall-units vs within-country cut, same scheme:"); print(avw)

# ---------------------------------------------------------------------------
# Top quintile by country (all-units cut): share of each country's units in it
# (flags: 4 or more of 6)
# ---------------------------------------------------------------------------
tq <- indices |>
  filter(cut == "all") |>
  mutate(across(all_of(setdiff(names(SCHEMES), "flags")), \(x) x > 0.8), flags = flags >= 4) |>
  group_by(country_group) |>
  summarise(units = n(), across(all_of(names(SCHEMES)), mean), .groups = "drop") |>
  arrange(desc(equal))
tq_long <- tq |>
  pivot_longer(all_of(names(SCHEMES)), names_to = "scheme", values_to = "share") |>
  mutate(scheme = factor(SCHEMES[scheme], SCHEMES),
         country = factor(paste0(country_group, " (", units, ")"), rev(paste0(tq$country_group, " (", tq$units, ")"))))
p <- ggplot(tq_long, aes(scheme, country, fill = share)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = scales::percent(share, 1), colour = share > 0.5), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white")) +
  scale_fill_gradientn(colours = VULN_RAMP, limits = c(0, 1), labels = scales::label_percent(),
                       name = "share of the\ncountry's units\nin the top\nquintile") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_deck(10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 0), panel.grid = element_blank())
save_pdf(p, "top_quintile_by_country.pdf", w = 9, h = 6.2)

# ---------------------------------------------------------------------------
# Maps of the indices: 2 x 3 grid, one per cut
# ---------------------------------------------------------------------------
m <- read_map(units$admin_code)
for (k in c("all", "within")) {
  mk <- left_join(m, filter(indices, cut == k), by = "admin_code")
  panels <- imap(SCHEMES, \(title, s) {
    if (s == "flags") {
      map_panel(mk, s, title = title, limits = c(0, 6), breaks = c(0, 3, 6), legend = "flags")
    } else {
      map_panel(mk, s, title = title, breaks = c(0.1, 0.5, 0.9), labels = c("p10", "p50", "p90"),
                legend = "index rank\n(darker = more\nvulnerable)")
    }
  })
  p <- wrap_plots(panels, ncol = 3) + plot_layout(guides = "collect") +
    plot_annotation(title = if (k == "all") "Ranks across all units" else "Ranks within country",
                    theme = theme(plot.title = element_text(colour = INK, size = 12)))
  save_png(p, paste0("map_indices_", k, ".png"), w = 12, h = 5.4)
}
message("done")
