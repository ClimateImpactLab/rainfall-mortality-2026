# ============================================================================
# 03_plot_precip_descriptives.R
#
# How much it rains across the sample, by country: the annual rainfall total
# and the wettest day of the year, ERA5-Land, over all admin unit-years
# 1981-2010 (no averaging over admin units or years)
#
# One row per country, rows ordered by median annual rainfall:
#  - thick line: 25th to 75th percentile, white dot: median
#  - thinner line with ticks: 5th to 95th percentile
#  - thin faint line: 1st to 99th percentile, and a still thinner line on to
#    the min and max
# Carleton et al. countries in blue, new countries in orange
# Both axes on log scale (long right-tail)
#
# Input: each year's total and wettest day per admin unit, from
# 02_build_admin_rainfall.R (admin units with both products every year)
#
# Output: precip_by_country_min_max.pdf (see --out below)
#
# Run from this folder:
#   Rscript 03_plot_precip_descriptives.R
# ============================================================================


# --------------
# Packages
# --------------

library(data.table)
library(ggplot2)
library(patchwork)


# ---------------------------
# Paths, countries, colours
# ---------------------------

# Yearly values per admin unit from 02
DATA <- "../../../output/data/descriptives/precip"

# Output folder (see ../paths.R)
source("../paths.R")
FIGS <- out_dir("descriptives")

# Carleton et al. countries, as named in the rainfall files (Europe as EU)
CARLETON <- c("BRA_STABLE", "CHL", "CHN", "EU", "FRA", "IND", "JPN", "MEX", "USA")
GROUP_COL <- c("Carleton et al. sample" = "#2059A6", "New countries" = "#E6862B")

# Country names on the rows
NAMES <- c(ARG = "Argentina", AUS = "Australia", BRA_STABLE = "Brazil", BWA = "Botswana", CHL = "Chile",
           CHN = "China", COL = "Colombia", CPV = "Cabo Verde", CRI = "Costa Rica", ECU = "Ecuador",
           EU = "Europe", FRA = "France", IND = "India", JPN = "Japan", KOR = "Korea", MEX = "Mexico",
           PER = "Peru", PHL = "Philippines", THA = "Thailand", USA = "USA")

# The ranges drawn, from thin to thick, with their line width and opacity
# The thinnest line continues from the 1st-99th to the min and max
WIDTH <- c("min-max" = 0.6, "1st-99th" = 1.05, "5th-95th" = 1.85, "25th-75th" = 3.7)
ALPHA <- c("min-max" = 0.35, "1st-99th" = 0.5, "5th-95th" = 0.75, "25th-75th" = 1)


# ---------------------------------
# Percentiles by country
# ---------------------------------

# Every admin unit-year, ERA5-Land, each admin unit's country group
d <- rbindlist(lapply(list.files(DATA, "^precip_unit_year_.*\\.csv$", full.names = TRUE), fread))
d[, group := factor(ifelse(country %in% CARLETON, names(GROUP_COL)[1], names(GROUP_COL)[2]), levels = names(GROUP_COL))]

# Per country and variable: min, 1st, 5th, 25th, 50th, 75th, 95th, 99th
# percentile and max, over all its admin unit-years
pct <- function(x) as.list(quantile(x, c(0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1)))
summ <- rbind(d[, c(var = "total", pct(era5_total)), by = .(country, group)],
              d[, c(var = "wettest", pct(era5_wettest)), by = .(country, group)])
setnames(summ, c("country", "group", "var", "p00", "p01", "p05", "p25", "p50", "p75", "p95", "p99", "p100"))

# Rows ordered by the median annual rainfall, wettest at the top
summ[, name := factor(NAMES[country], levels = summ[var == "total"][order(p50), NAMES[country]])]

# The ranges as separate lines, so each width gets its own legend entry
segs <- rbind(summ[, .(var, name, group, range = "min-max", lo = p00, hi = p100)],
              summ[, .(var, name, group, range = "1st-99th", lo = p01, hi = p99)],
              summ[, .(var, name, group, range = "5th-95th", lo = p05, hi = p95)],
              summ[, .(var, name, group, range = "25th-75th", lo = p25, hi = p75)])
segs[, range := factor(range, levels = names(WIDTH))]

# Ticks at the 5th and 95th percentile
ticks <- summ[, .(var, name, group, mark = "5th and 95th", x = c(p05, p95))]


# -----------------------------
# Figure
# -----------------------------

# Axis labels on the log scale, 10000 and up as 10k, 30k so they fit
axis_labels <- function(x) {
  ifelse(x >= 10000, paste0(x / 1000, "k"), scales::label_comma(drop0trailing = TRUE)(x))
}

# One panel: a row per country, the ranges, ticks and median.
# The axis starts at its first label, so the lowest values sit inside it
panel <- function(v, title, breaks, show_names) {
  ggplot(mapping = aes(y = name, colour = group)) +
    geom_segment(data = transform(segs[var == v], ttl = title), aes(x = lo, xend = hi, linewidth = range, alpha = range)) +
    geom_point(data = transform(ticks[var == v], ttl = title), aes(x = x, shape = mark), size = 4.7) +
    geom_point(data = transform(summ[var == v], ttl = title), aes(x = p50), shape = 21, fill = "white", size = 2.1, stroke = 0.85,
               show.legend = FALSE) +
    scale_linewidth_manual(values = WIDTH, name = NULL) +
    scale_alpha_manual(values = ALPHA, name = NULL) +
    scale_shape_manual(values = c("5th and 95th" = 124), name = NULL) +
    scale_colour_manual(values = GROUP_COL, name = NULL) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.2))) +
    scale_x_log10(breaks = breaks, labels = axis_labels) +
    expand_limits(x = min(breaks)) +
    # The title as a strip on top of the panel, below the legend
    facet_wrap(~ ttl) +
    labs(x = "mm, log scale", y = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 2.4, linewidth = 1.4, alpha = 1)),
           linewidth = guide_legend(order = 2, override.aes = list(colour = "grey30")), alpha = guide_legend(order = 2),
           shape = guide_legend(order = 3, override.aes = list(colour = "grey30"))) +
    theme_minimal(base_size = 18) +
    # Each panel on its own light background with its title on top, so the
    # 2 axes don't read as one
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#E8E9EB", linewidth = 0.5),
          panel.background = element_rect(fill = "#FAFAFB", colour = NA),
          strip.text = element_text(face = "bold", size = 19, margin = margin(b = 4)),
          axis.title.x = element_text(size = 15, colour = "grey30"),
          axis.text.y = if (show_names) element_text(colour = "grey15") else element_blank())
}

# Axis labels: wide, since the min and max reach far out on both sides
total_breaks <- c(1, 10, 100, 1000, 10000, 30000)
wettest_breaks <- c(0.1, 1, 10, 100, 300, 600)

# Annual rainfall on the left (with the country names), wettest day on the right
# the legend on top in 3 rows: groups, ranges, ticks
p <- (panel("total", "Annual rainfall", total_breaks, TRUE) + theme(plot.margin = margin(2, 12, 2, 2))) +
  panel("wettest", "Wettest day of the year", wettest_breaks, FALSE) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(5, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, "pt"), legend.key.height = unit(14, "pt"),
        legend.key.width = unit(26, "pt"), legend.text = element_text(size = 17))
out_file <- file.path(FIGS, "precip_by_country_min_max.pdf")
ggsave(out_file, p, width = 13, height = 6.4)
message("wrote ", out_file)
