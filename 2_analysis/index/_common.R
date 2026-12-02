#========================================================================================#
#' Shared set-up for the drought vulnerability index scripts
#'
#'   paths, the index variables (concept, direction, how to show them),
#'   percentile ranks, country-weighted correlations and PCA, map helpers
#'
#' "Country" = Marine's country_group (the EU is one group), as in her --cut=within.
#========================================================================================#

# Marine's env doesn't find its PROJ database on its own (no EPSG codes without this)
Sys.setenv(PROJ_DATA = "/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/share/proj")

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(purrr)
  library(ggplot2); library(patchwork); library(sf)
})

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO <- "/project/cil/home_dirs/tbearpark/rainfall/rainfall-mortality-2026"
SCRATCH <- "/scratch/midway3/tbearpark/vulnerability_index/drought"
UNITS_FILE <- file.path(SCRATCH, "units.rds")
MAP_FILE <- "/project/cil/gcp/estimation/rainfall-mortality/admin_shapefiles/admin_units_simplified.gpkg"

# Figures and tables for the deck (output/slides/drought_vulnerability_index.tex)
FIG_DIR <- file.path(REPO, "output/figures/drought_vi")
TAB_DIR <- file.path(FIG_DIR, "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Index variables
#   dir: +1 if higher raw value = more vulnerable to drought, -1 otherwise
#   show: raw value -> number shown on legends; unit: its unit
# ---------------------------------------------------------------------------
VARS <- tribble(
  ~var,                 ~concept,      ~label,                   ~source,                  ~dir, ~unit,
  "log_gdppc",          "Poor",        "Income",                 "Kummu, 2000-2010 avg",   -1,   "US$ GDP pc",
  "urban_share",        "Rural",       "Urban share",            "GHSL, ~2000",            -1,   "%",
  "baseline_prcp_mm",   "Dry",         "Annual rainfall",        "ERA5-Land, 1981-2010",   -1,   "mm",
  "baseline_prcp_cv",   "Erratic",     "Rainfall CV",            "ERA5-Land, 1981-2010",   +1,   "%",
  "cropland_share",     "Farming",     "Cropland share",         "EarthStat, 2000",        +1,   "% of land",
  "rainfed_share_land", "Farming",     "Rainfed cropland",       "SPAM, 2005",             +1,   "% of land",
  "irrigated_share",    "Unirrigated", "Irrigated share",        "HID, 2000",              -1,   "% of cropland"
) |>
  mutate(name = paste0(concept, ": ", sub("^(.)", "\\L\\1", label, perl = TRUE)))

CONCEPTS <- unique(VARS$concept)

# Raw value as shown to people (income back to dollars, shares to %)
show_value <- function(var, x) {
  switch(var,
    log_gdppc = exp(x),
    urban_share = x,
    baseline_prcp_mm = x,
    x * 100)
}
fmt_value <- function(var, x) {
  v <- show_value(var, x)
  unit <- VARS$unit[VARS$var == var]
  if (var == "log_gdppc") paste0("$", scales::comma(v, accuracy = 100))
  else if (var == "baseline_prcp_mm") paste(scales::comma(v, accuracy = 10), "mm")
  else paste0(scales::number(v, accuracy = if (max(abs(v)) < 10) 0.1 else 1), "%")
}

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

# Zooms where admin units are small; crs chosen per country
ZOOMS <- list(
  BRA = list(title = "Brazil", crs = 5880, filter = \(m) m$iso == "BRA"),
  MEX = list(title = "Mexico", crs = 6372, filter = \(m) m$iso == "MEX"),
  USA = list(title = "United States (lower 48)", crs = 5070,
             filter = \(m) m$iso == "USA" & !substr(m$admin_code, 5, 6) %in% c("02", "15"))
)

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

# World map plus the three zooms, legend shared
map_with_zooms <- function(m, fill, legend = NULL, breaks = waiver(), labels = waiver(), limits = c(0, 1)) {
  world <- map_panel(m, fill, limits = limits, breaks = breaks, labels = labels, legend = legend)
  zooms <- map(ZOOMS, \(z) map_panel(m[z$filter(m), ], fill, title = z$title, crs = z$crs,
                                     limits = limits, breaks = breaks, labels = labels, legend = legend))
  (world / wrap_plots(zooms, nrow = 1)) + plot_layout(heights = c(1.7, 1), guides = "collect")
}

save_png <- function(p, file, w = 10, h = 5.6) {
  ggsave(file.path(FIG_DIR, file), p, width = w, height = h, dpi = 250, bg = "white")
  message("wrote ", file)
}
save_pdf <- function(p, file, w = 10, h = 5.6) {
  ggsave(file.path(FIG_DIR, file), p, width = w, height = h, device = cairo_pdf)
  message("wrote ", file)
}

# Booktabs table fragment for \input{} in the deck
write_tex <- function(df, file, digits = 2, align = NULL) {
  tex <- knitr::kable(df, format = "latex", booktabs = TRUE, digits = digits, align = align,
                      linesep = "", escape = TRUE)
  writeLines(tex, file.path(TAB_DIR, file))
  message("wrote tables/", file)
}
