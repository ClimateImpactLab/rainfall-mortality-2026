# ============================================================================
# 04_plot_het_distributions.R
#
# The heterogeneity variables across admin units, grouped as on the seminar
# slide: used for both drought and extreme precip, for extreme precip only,
# and for drought only, one histogram per variable.
#
# Inputs:
#  - precip_het_panel.rds (extreme_precip/global_annual/01_build_panel.R):
#    income, urban share, density, building cover, low-lying land (below 10 m,
#    and less than 5 m above the nearest river, HAND), baseline rainfall,
#    typical wettest day
#  - drought_het_panel.rds (drought/global_annual/01_build_heterogeneity_panel.R):
#    cropland and irrigated share, rainfed area (SPAM 2005)
# Output: het_distributions.pdf (see --out below)
#
# Run from this folder on a compute node (reads two 1.3M-row panels, 24G):
#   Rscript 04_plot_het_distributions.R
# ============================================================================


# --------------
# Packages
# --------------


library(data.table)
library(ggplot2)
library(patchwork)



# ------------------
# Paths and colours
# ------------------

# Heterogeneity panels for extreme precip and drought
PRECIP_HET <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND/precip_heterogeneity/precip_het_panel.rds"
DROUGHT_HET <- "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND/drought/global_annual/drought_het_panel.rds"
# Output folder (see ../paths.R)
source("../paths.R")
FIGS <- out_dir("descriptives")
# One muted blue for every histogram
BAR_COL <- "#5B7FA3"


# ---------------------------
# Heterogeneity variables
# ---------------------------

# One row per variable: label, panel, log axis or not, a scale factor so
# shares read in %, and whether many units sit at 0
VARS <- rbindlist(list(
  list("gdppc", "Income (GDP pc, US$)", "Both", TRUE, 1, FALSE),
  list("urban_share", "Urban share (%)", "Both", FALSE, 1, TRUE),
  list("baseline_prcp_mm", "Annual rainfall (mm)", "Both", TRUE, 1, FALSE),
  list("rarity_max_mm", "Typical wettest day (mm)", "Extreme precipitation", TRUE, 1, FALSE),
  list("pop_density", "Density (people/km²)", "Extreme precipitation", TRUE, 1, FALSE),
  list("built_share_pop", "Building cover (%)", "Extreme precipitation", FALSE, 1, FALSE),
  list("share_pop_elev_lt_10m", "Population below 10 m (%)", "Extreme precipitation", FALSE, 100, TRUE),
  list("hand_pop_lt_5m", "<5 m above river (%)", "Extreme precipitation", FALSE, 100, FALSE),
  list("baseline_prcp_cv", "Rainfall variability (CV, %)", "Drought", FALSE, 100, FALSE),
  list("cropland_share", "Cropland share (%)", "Drought", FALSE, 100, FALSE),
  list("irrigated_share", "Irrigated share (%)", "Drought", FALSE, 100, TRUE),
  list("rainfed_share_land", "Rainfed area (% of land)", "Drought", FALSE, 100, FALSE)
))
setnames(VARS, c("var", "label", "panel", "log", "scale", "zero_mass"))
# The three groups, as on the overview slide
PANELS <- c("Both", "Extreme precipitation", "Drought")


# ---------------------
# Admin unit data
# --------------------

# One row per admin unit with every heterogeneity variable
load_units <- function() {
  # The variables are fixed in time, so the first row of each admin unit
  # carries them
  p <- as.data.table(readRDS(PRECIP_HET))[, .SD[1], by = admin_code,
    .SDcols = c("iso", "log_gdppc", "urban_share", "pop_density", "built_share_pop",
                "share_pop_elev_lt_10m", "hand_pop_lt_5m", "baseline_prcp_mm", "baseline_prcp_cv", "rarity_max_mm")]
  d <- as.data.table(readRDS(DROUGHT_HET))[, .SD[1], by = admin_code, .SDcols = c("cropland_share", "irrigated_share", "rainfed_share_land")]
  u <- merge(p, d, by = "admin_code", all.x = TRUE)
  # Income back from logs to dollars
  u[, gdppc := exp(log_gdppc)]
  # Shares stored as 0-1 to %
  for (k in seq_len(nrow(VARS))) set(u, j = VARS$var[k], value = u[[VARS$var[k]]] * VARS$scale[k])
  u
}

# Panel title strip, in the italic accent style of the slides
panel_title <- function(txt) {
  ggplot() + annotate("text", x = 0, y = 0.45, label = txt, hjust = 0, vjust = 0.5, fontface = "italic", colour = "#163A57", size = 6.4) +
    xlim(0, 1) + ylim(0, 1) + theme_void()
}

# Three rows of panels (Both, Extreme precipitation, Drought), five slots
# each, with an optional extra plot (the key) in the empty drought slots
grouped_layout <- function(make_panel, extra = NULL) {
  rows <- lapply(PANELS, function(pn) {
    vs <- VARS[panel == pn]
    plots <- lapply(seq_len(nrow(vs)), function(k) make_panel(vs[k], first = k == 1))
    if (pn == "Drought" && !is.null(extra)) plots <- c(plots, list(extra))
    while (length(plots) < 5) plots <- c(plots, list(plot_spacer()))
    panel_title(pn) / wrap_plots(plots, nrow = 1) + plot_layout(heights = c(0.24, 1))
  })
  wrap_plots(rows, ncol = 1)
}

# Shared look of every panel
theme_panel <- function() {
  theme_minimal(base_size = 13) +
    theme(plot.title = element_text(size = 13, colour = "grey15"), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank())
}


# -----------------
# Histograms
# -----------------

# For variables where many units sit at 0, the first bar (0 to 1/40 of the
# range) shows the units at exactly 0 in dark, labelled with their share.
# When it is much taller than the other bars it is cut, and the label says
# so, so it does not flatten the rest

# Dark navy for the units at 0
ZERO_COL <- "#163A57"

# One histogram
hist_panel <- function(v, first = FALSE) {
  # Non-missing values and the share at 0, units above 0 only on log axes
  x <- u[[v$var]]
  x <- x[!is.na(x)]
  at_zero <- mean(x == 0)
  if (v$log) x <- x[x > 0]
  # Rainfed area: a few small admin units (smaller than a SPAM cell) get more
  # harvested area than land, so shares above 100% are not drawn but counted on the panel
  over <- if (v$var == "rainfed_share_land") sum(x > 100) else 0
  if (over > 0) x <- x[x <= 100]
  p <- ggplot(data.table(x = x), aes(x = x))
  if (v$zero_mass) {
    # 40 bars from 0, the first split into units at 0 (dark) and just above 0
    w <- max(x) / 40
    h <- hist(x, breaks = seq(0, max(x) + w, by = w), plot = FALSE, right = FALSE)
    bars <- data.table(xmin = head(h$breaks, -1), xmax = tail(h$breaks, -1), n = h$counts)
    n0 <- sum(x == 0)
    # The first bar is cut at 1.3 x the tallest other bar
    top <- 1.3 * max(bars$n[-1])
    cut <- bars$n[1] > top
    first_bar <- bars[1][, `:=`(n0 = min(n0, top), n = min(n, top))]
    p <- ggplot() +
      geom_rect(data = bars[-1], aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = n), fill = BAR_COL, colour = "white", linewidth = 0.15) +
      geom_rect(data = first_bar, aes(xmin = xmin, xmax = xmax, ymin = n0, ymax = n), fill = BAR_COL, colour = "white", linewidth = 0.15) +
      geom_rect(data = first_bar, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = n0), fill = ZERO_COL, colour = "white", linewidth = 0.15) +
      annotate("text", x = first_bar$xmax + 0.5 * w, y = first_bar$n, hjust = 0, vjust = 1, size = 3.8, colour = ZERO_COL,
               label = sprintf("%.0f%% at 0%s", 100 * at_zero, if (cut) " (bar cut)" else ""))
  } else {
    p <- p + geom_histogram(bins = 40, fill = BAR_COL, colour = "white", linewidth = 0.15)
  }
  if (over > 0) p <- p + annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3.4, colour = "grey30",
                                   label = sprintf("%d admin units above 100%%\nnot shown", over))
  p <- p +
    # Units on a second line, so titles do not run into each other
    labs(title = sub(" (", "\n(", v$label, fixed = TRUE), x = NULL, y = NULL) +
    theme_panel() + theme(axis.text.y = element_blank())
  if (v$log) p + scale_x_log10(labels = scales::label_comma()) else p
}


# -----------
# Main
# -----------

# Every admin unit
u <- load_units()
message("admin units: ", nrow(u))

# The histograms
ggsave(file.path(FIGS, "het_distributions.pdf"), grouped_layout(hist_panel), width = 11, height = 6.6)

message("created ", FIGS, "/het_distributions.pdf")
