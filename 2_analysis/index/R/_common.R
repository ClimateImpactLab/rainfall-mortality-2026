#========================================================================================#
#' Shared set-up for the vulnerability index scripts (every hazard)
#'
#'   the hazard config (VI_HAZARD = drought | precip -> hazards/<hazard>.R: panel, treatment,
#'   controls, reported summaries, step-2 specs, index variables), paths, percentile ranks,
#'   country-weighted correlations and PCA, regression helpers, map and figure helpers
#'
#' "Country" = Marine's country_group (the EU is one group), as in her --cut=within.
#========================================================================================#

# Run every script from the repo root (Slurm jobs start in the directory they were submitted from)
if (!file.exists("2_analysis/index/R/_common.R")) stop("run from the repo root, e.g. Rscript 2_analysis/index/R/<script>.R")

# conda R envs don't always find their PROJ database (no EPSG codes without it): point at this env's
proj <- normalizePath(file.path(R.home(), "..", "..", "share", "proj"), mustWork = FALSE)
if (dir.exists(proj) && !nzchar(Sys.getenv("PROJ_DATA"))) Sys.setenv(PROJ_DATA = proj)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(purrr)
  library(ggplot2); library(patchwork); library(sf)
})

# ---------------------------------------------------------------------------
# Hazard and paths
# ---------------------------------------------------------------------------
HAZARD <- Sys.getenv("VI_HAZARD", "drought")
REPO <- normalizePath(".")
# Intermediate results (regression output, unit ranks); set VI_SCRATCH to put them elsewhere
SCRATCH <- Sys.getenv("VI_SCRATCH", file.path("/scratch/midway3", Sys.getenv("USER"), "vulnerability_index", HAZARD))
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
UNITS_FILE <- file.path(SCRATCH, "units.rds")
MAP_FILE <- "/project/cil/gcp/estimation/rainfall-mortality/admin_shapefiles/admin_units_simplified.gpkg"

# Figures and tables for the deck (2_analysis/index/<hazard>_vulnerability_index.tex);
# set VI_FIGDIR to put them elsewhere
FIG_DIR <- Sys.getenv("VI_FIGDIR", file.path(REPO, "output/figures", paste0(HAZARD, "_vi")))
TAB_DIR <- file.path(FIG_DIR, "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

# The hazard config: panel, treatment, controls, summaries, specs, index variables
HAZ_FILE <- file.path("2_analysis/index/R/hazards", paste0(HAZARD, ".R"))
if (!file.exists(HAZ_FILE)) stop("no hazard config ", HAZ_FILE)
source(HAZ_FILE)

# Figures for a summary other than the headline (e.g. VI_SUMMARY=x150 for precip): the figure
# scripts then report that summary and add "_<summary>" to every figure and table they write.
# For figure scripts only; the regression scripts compute every summary in SUMMARIES anyway.
FIG_SUFFIX <- ""
if (nzchar(Sys.getenv("VI_SUMMARY"))) {
  HEADLINE <- Sys.getenv("VI_SUMMARY")
  if (!HEADLINE %in% names(SUMMARIES)) stop("VI_SUMMARY must be one of ", paste(names(SUMMARIES), collapse = ", "))
  EFFECT_SHORT <- paste("from", SUMMARY_LAB[[HEADLINE]])
  FIG_SUFFIX <- paste0("_", HEADLINE)
}
add_suffix <- function(file) sub("(\\.[A-Za-z]+)$", paste0(FIG_SUFFIX, "\\1"), file)

# Index variables (from the hazard config): name = "<Concept>: <label>"
VARS <- VARS |> mutate(name = paste0(concept, ": ", sub("^(.)", "\\L\\1", label, perl = TRUE)))
CONCEPTS <- unique(VARS$concept)
# Labels of the five step-4 indices (built from STEP4_VARS)
IDX_LAB <- c(additive = "INDEX: additive", bundle = "INDEX: bundle", weakest = "INDEX: weakest link",
             pca_concepts = paste0("INDEX: PCA, ", length(unique(VARS$concept[VARS$var %in% STEP4_VARS])), " concepts"),
             pca_vars = paste0("INDEX: PCA, ", length(STEP4_VARS), " variables"))

# ---------------------------------------------------------------------------
# Ranks, weights, correlations, PCA
# ---------------------------------------------------------------------------

# Percentile rank in (0, 1), ties averaged, NA kept
pct_rank <- function(x) (rank(x, ties.method = "average", na.last = "keep") - 0.5) / sum(!is.na(x))

# Weights that give every country the same total weight
country_weights <- function(country) {
  w <- 1 / table(country)[country]
  as.numeric(w / sum(w))
}

# Weighted Pearson correlation matrix (on ranks = Spearman)
wcor <- function(X, w) cov.wt(as.matrix(X), wt = w / sum(w), cor = TRUE)$cor

# First principal component of the columns of X (standardised, weighted).
# Sign set so the loadings sum to > 0 (higher score = more vulnerable).
pc1 <- function(X, w) {
  X <- as.matrix(X)
  cw <- cov.wt(X, wt = w / sum(w), cor = TRUE)
  e <- eigen(cw$cor, symmetric = TRUE)
  load <- e$vectors[, 1] * sign(sum(e$vectors[, 1]))
  names(load) <- colnames(X)
  z <- sweep(sweep(X, 2, cw$center), 2, sqrt(diag(cw$cov)), "/")
  list(score = as.numeric(z %*% load), loadings = load, var_share = e$values[1] / ncol(X))
}

# ---------------------------------------------------------------------------
# Colours (Bearpark beamer theme: Coral DE3E56, Blue 3B82F6, Ink 2B2D42)
# ---------------------------------------------------------------------------
INK <- "#2B2D42"
CORAL <- "#DE3E56"
BLUE <- "#3B82F6"
NA_FILL <- "grey82"
# Sequential, one hue: light = less vulnerable, dark coral = more vulnerable
# (the light end stays visibly pink so low-vulnerability units don't vanish into the white page)
VULN_RAMP <- colorspace::sequential_hcl(9, h = 5, c = c(95, 22), l = c(24, 89), power = 0.9, rev = TRUE)
# Diverging for correlations: blue (negative) - grey - coral (positive)
COR_RAMP <- c("#1F5FC4", "#7FA6E8", "#F0EFEC", "#EE8F9D", "#B4233A")

theme_deck <- function(base = 11) {
  theme_minimal(base_size = base) +
    theme(text = element_text(colour = INK), plot.title = element_text(size = base + 1),
          panel.grid.minor = element_blank())
}

# ---------------------------------------------------------------------------
# Maps
# ---------------------------------------------------------------------------
ROBINSON <- "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"

# Admin polygons for the given admin codes. A few shapes in the simplified file
# are invalid or GEOMETRYCOLLECTIONs (they break drawing): repair, keep polygons only.
read_map <- function(codes) {
  m <- st_read(MAP_FILE, quiet = TRUE) |> filter(admin_code %in% codes)
  sf_use_s2(FALSE)
  m <- st_make_valid(m)
  gc_rows <- st_geometry_type(m) == "GEOMETRYCOLLECTION"
  for (i in which(gc_rows)) {
    st_geometry(m)[i] <- st_union(st_collection_extract(st_geometry(m)[i], "POLYGON"))
  }
  m <- st_cast(m, "MULTIPOLYGON")
  message("map: ", nrow(m), " of ", length(unique(codes)), " units matched; ",
          sum(gc_rows), " geometry collections reduced to polygons")
  m
}

# One map; `fill` is a column of m on 0-1 (or a count with limits)
map_panel <- function(m, fill, title = NULL, crs = ROBINSON, limits = c(0, 1),
                      breaks = waiver(), labels = waiver(), legend = NULL) {
  ggplot(m) +
    geom_sf(aes(fill = .data[[fill]]), colour = NA) +
    coord_sf(crs = crs, datum = NA, expand = FALSE) +
    scale_fill_gradientn(colours = VULN_RAMP, limits = limits, breaks = breaks, labels = labels,
                         na.value = NA_FILL, name = legend,
                         guide = guide_colourbar(barwidth = 0.6, barheight = 6)) +
    labs(title = title) +
    theme_void(base_size = 10) +
    theme(text = element_text(colour = INK), plot.title = element_text(size = 10, hjust = 0.5))
}

# Same, binned: `fill` is a factor (e.g. quintile 1-5); one colour per level, light -> dark
map_panel_bins <- function(m, fill, title = NULL, crs = ROBINSON, legend = NULL) {
  lv <- levels(m[[fill]])
  cols <- setNames(VULN_RAMP[round(seq(1, length(VULN_RAMP), length.out = length(lv)))], lv)
  ggplot(m) +
    geom_sf(aes(fill = .data[[fill]]), colour = NA) +
    coord_sf(crs = crs, datum = NA, expand = FALSE) +
    scale_fill_manual(values = cols, na.value = NA_FILL, name = legend, drop = FALSE) +
    labs(title = title) +
    theme_void(base_size = 10) +
    theme(text = element_text(colour = INK), plot.title = element_text(size = 10, hjust = 0.5))
}

save_png <- function(p, file, w = 10, h = 5.6) {
  ggsave(file.path(FIG_DIR, add_suffix(file)), p, width = w, height = h, dpi = 250, bg = "white")
  message("wrote ", file)
}
save_pdf <- function(p, file, w = 10, h = 5.6) {
  ggsave(file.path(FIG_DIR, add_suffix(file)), p, width = w, height = h, device = cairo_pdf)
  message("wrote ", file)
}

# Booktabs table fragment for \input{} in the deck
# LaTeX text mode prints "<" and ">" as inverted "!" and "?": put them in math mode (kable doesn't
# escape them)
tex_lt <- function(x) gsub("([<>])", "$\\1$", x)
write_tex <- function(df, file, digits = 2, align = NULL) {
  tex <- knitr::kable(df, format = "latex", booktabs = TRUE, digits = digits, align = align,
                      linesep = "", escape = TRUE)
  writeLines(tex_lt(tex), file.path(TAB_DIR, add_suffix(file)))
  message("wrote tables/", file)
}

# Concept scores from signed variable ranks R (one column per variable): a one-variable concept
# is that rank; a multi-variable concept is the PC1 of its ranks (countries weighted by w),
# re-ranked with rerank(). Returns the scores and each multi-variable concept's PC1.
concept_scores <- function(R, vars_tab, w, rerank) {
  pcs <- list()
  C <- map(set_names(unique(vars_tab$concept)), \(k) {
    vs <- vars_tab$var[vars_tab$concept == k]
    if (length(vs) == 1) return(R[[vs]])
    pc <- pc1(R[vs], w); pcs[[k]] <<- pc
    rerank(pc$score)
  }) |> as_tibble()
  list(C = C, pcs = pcs)
}

if (!exists("%||%")) `%||%` <- function(x, y) if (is.null(x)) y else x

# ---------------------------------------------------------------------------
# Regression helpers (shared by every hazard)
#   The treatment is one or more columns per year (drought: spi12_dry; precip: the daily-rain
#   polynomial), at t and t-1. Reported numbers are fixed linear combinations of its coefficients
#   (SUMMARIES, in the hazard config), with t and t-1 combined by LAG_COMBINE.
# ---------------------------------------------------------------------------
AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
LAGS <- c(t = "", `t-1` = "_lag1")
LEAD <- c(`t+1` = "_lead1")
COMB <- LAG_COMBINE   # name of the combined window: "avg" or "sum"
COMB_LAB <- if (COMB == "avg") "average of t, t-1" else "sum of t, t-1"
# Results rows for the figures: the combined window and the HEADLINE summary
headline <- function(d) {
  d <- filter(d, window == COMB)
  if ("summary" %in% names(d)) d <- filter(d, is.na(summary) | summary == HEADLINE)
  d
}
SLOPE_XLAB <- paste0("slope: change in the ", HAZARD_NAME, " effect from the least to the most vulnerable unit\n(% change in deaths ",
                     EFFECT_SHORT, ", ", COMB_LAB, ", 95% CI)")
FE_AGE <- "admin_code^agegroup + iso^year^agegroup + fe_adm1^year^agegroup"

# Windows reported: t, t-1, the two combined, and t+1 when there is a lead
windows_for <- function(lead = FALSE) {
  w <- list(t = "t", `t-1` = "t-1"); w[[COMB]] <- c("t", "t-1")
  if (lead) w[["t+1"]] <- "t+1"
  w
}

# The panel, after the hazard's prep, with every needed term non-missing
#   lags: suffixes of the lagged terms; prep: an extra spec-specific step before the filter
load_panel <- function(lags = LAGS, treat = TREAT, lagged_controls = LAGGED_CONTROLS, temps = TEMPS,
                       prep = NULL, extra = character()) {
  p <- prep_panel(readRDS(PANEL_FILE))
  if (!is.null(prep)) p <- prep(p)
  need <- c(as.vector(outer(c(treat, lagged_controls), lags, paste0)), temps, extra)
  filter(p, if_all(all_of(need), \(x) !is.na(x)))
}

# Divide the treatment columns (at every lag) by their SD if the hazard asks for it.
# Returns the panel and the SD of each treatment column (1 if not standardised).
standardise_treat <- function(p, treat = TREAT, lags = LAGS) {
  sd <- setNames(rep(1, length(treat)), treat)
  if (STANDARDISE_TREAT) {
    for (k in seq_along(treat)) {
      sd[k] <- sd(p[[treat[k]]])
      for (l in lags) p[[paste0(treat[k], l)]] <- p[[paste0(treat[k], l)]] / sd[k]
    }
  }
  list(panel = p, sd = sd)
}

# 100 x a'b and its SE, for weights a named by coefficient (NA if a term is missing)
lincomb <- function(b, V, a) {
  if (!all(names(a) %in% names(b))) return(tibble(est = NA_real_, se = NA_real_))
  tibble(est = 100 * sum(a * b[names(a)]),
         se = 100 * sqrt(as.numeric(t(a) %*% V[names(a), names(a), drop = FALSE] %*% a)))
}

# Reported summaries of a treatment block: one row per summary (term) x window
#   coef_name(col, lag_suffix): the coefficient name of treatment column `col` at that lag
#   cols: the block's columns, in the order of the summary weights; sd: what each was divided by
treat_summary <- function(b, V, coef_name, cols = TREAT, summaries = SUMMARIES, windows = windows_for(),
                          sd = rep(1, length(cols)), lag_suffix = c(LAGS, LEAD)) {
  expand_grid(term = names(summaries), window = names(windows)) |>
    mutate(r = map2(term, window, \(s, w) {
      ls <- windows[[w]]
      k <- if (length(ls) > 1 && LAG_COMBINE == "avg") 1 / length(ls) else 1
      nm <- as.vector(outer(cols, lag_suffix[ls], coef_name))
      lincomb(b, V, setNames(rep(unname(summaries[[s]]) / unname(sd), length(ls)) * k, nm))
    })) |>
    unnest(r)
}
