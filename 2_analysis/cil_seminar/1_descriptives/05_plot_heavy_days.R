# ============================================================================
# 05_plot_heavy_days.R
#
# Where the heavy rainfall days are: each country's share of all 100+ and
# 200+ mm days in the sample, in ERA5-Land and in CHIRPS:
# one bar per product, split into countries (sum = 100%), one panel per
# threshold.
#
# Heavy days: admin unit-days with at least 100 (200) mm of daily
# rainfall, population-weighted over the admin unit, counted in each admin
# unit-year (extreme_precip/global_annual/01_build_panel.R part 2)

# Sample: new panel, admin unit-years with both rainfall products
# The 8 countries with the most heavy days get their own colour, the others
# are grouped ("rest").
#
# Options (--products, --mm): see "Options" below.
#
# Output: heavy_days_shares_bars.pdf, and heavy_days_shares_bars_era5land.pdf
# with --products=era5land (see --out below)
#
# Run from this folder, on a compute node:
#   Rscript 05_plot_heavy_days.R
#   Rscript 05_plot_heavy_days.R --products=era5land --mm=100,200
# ============================================================================


# --------------
# Packages
# --------------

library(dplyr)
library(tidyr)
library(ggplot2)


# -------------
#  Options
# -------------

# Each option is passed as --name=value, for ex --products=era5land
# Run without options, you get the 2 figures of the slides
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) {
  value <- sub(".*=", "", grep(paste0("^--", name, "="), args, value = TRUE))
  if (length(value) == 0) default else value
}

# The options, default first:
#  - products = both | era5land
#      both products side by side, or ERA5-Land only (then one bar per threshold)
#  - mm = 100,200 | 100 | 200
#      which heavy-day thresholds to show
PRODUCTS <- get_arg("products", "both")
MM <- as.integer(strsplit(get_arg("mm", "100,200"), ",")[[1]])
stopifnot(PRODUCTS %in% c("both", "era5land"), all(MM %in% c(100, 200)))

# File names get a suffix when the options differ from the default, so the
# slides' figures are not overwritten, for ex
# heavy_days_shares_bars_era5land_100_200.pdf
SUFFIX <- paste0(if (PRODUCTS == "era5land") "_era5land",
                 if (!identical(MM, c(100L, 200L))) paste0("_", paste(MM, collapse = "_")))


# ---------------------------------
# Paths and colours
# ---------------------------------

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("descriptives")
# The panel path (het_panel_file) lives with the extreme precip code
setwd("../../extreme_precip/global_annual")
source("paths.R")

# Countries: 8 colours in fixed order (checked for colour-blind separation),
# gray for the rest.
# Products: as in the other slide figures
country_palette <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#7A5195", "#A6761D")
product_colours <- c("ERA5-Land" = "#6A3D9A", "CHIRPS" = "#2E8B57")
ink <- "#3A3A3A"


# -----------------------------
# Shares by country
# -----------------------------

# Heavy days per country, each product and threshold, summed over admin
# unit-years (one row per admin unit-year: climate doesn't vary by age)
days <- readRDS(het_panel_file) %>%
  filter(!is.na(prcp_poly_3), !is.na(prcp_poly_3_CHIRPS), !is.na(era5_days100), !is.na(chirps_days100)) %>%
  distinct(iso, admin_code, year, across(matches("^(era5|chirps)_days(100|200)$"))) %>%
  group_by(iso) %>%
  summarize(across(matches("_days"), sum), .groups = "drop") %>%
  pivot_longer(-iso, names_to = c("product", "mm"), names_pattern = "(era5|chirps)_days(\\d+)", values_to = "days") %>%
  mutate(product = recode(product, era5 = "ERA5-Land", chirps = "CHIRPS")) %>%
  # Only the products and thresholds asked for
  filter(as.integer(mm) %in% MM, PRODUCTS == "both" | product == "ERA5-Land")

# The 8 countries with the most heavy days in ERA5-Land over the thresholds shown (each weighted equally), the rest grouped
# Ranked on ERA5-Land only, so a country keeps its colour in every version
top <- days %>% filter(product == "ERA5-Land") %>% group_by(product, mm) %>% mutate(share = days / sum(days)) %>%
  group_by(iso) %>% summarize(share = mean(share)) %>% arrange(desc(share)) %>% head(8) %>% pull(iso)
shares <- days %>%
  mutate(iso = ifelse(iso %in% top, iso, "rest")) %>%
  group_by(product, mm, iso) %>% summarize(days = sum(days), .groups = "drop") %>%
  group_by(product, mm) %>% mutate(share = 100 * days / sum(days)) %>% ungroup() %>%
  mutate(iso = factor(iso, levels = c(top, "rest")),
         product = factor(product, levels = c("ERA5-Land", "CHIRPS")),
         mm = factor(paste0(mm, "+ mm days"), levels = paste0(MM, "+ mm days")))
# The shares
print(shares %>% select(mm, product, iso, share) %>% pivot_wider(names_from = iso, values_from = share) %>% as.data.frame(), digits = 2)

# Shared look of both figures
theme_deck <- theme_minimal(base_size = 12) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink),
        panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 12),
        axis.title.x = element_text(face = "bold", size = 13, margin = margin(t = 8)),
        axis.text.y = element_text(face = "bold", size = 11), legend.text = element_text(face = "bold", size = 11),
        legend.position = "bottom", legend.justification = "center", plot.margin = margin(6, 14, 6, 6))


# -----------------------------
# Stacked bars
# -----------------------------

# Each segment labelled with its country and share when it is wide enough
bars <- shares %>% mutate(label = case_when(share >= 9 ~ paste0(iso, "\n", round(share), "%"),
                                            share >= 5 ~ as.character(iso), TRUE ~ ""),
                          product = factor(product, levels = c("CHIRPS", "ERA5-Land")))

# One panel per threshold, its name on top, a bar per product
# ERA5-Land only: a single bar per panel, without the product name
one_product <- PRODUCTS == "era5land"
p_bars <- ggplot(bars, aes(x = share, y = product, fill = iso)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.8, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5, reverse = TRUE),
            colour = "white", size = 4.4, lineheight = 0.85) +
  facet_wrap(~ mm, ncol = 1) +
  scale_fill_manual(values = c(setNames(country_palette, top), rest = "#BDBDBD"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.01)), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%")) +
  labs(x = "share of the sample's heavy days", y = NULL) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(colour = NA))) +
  theme_deck +
  theme(panel.grid = element_blank(), panel.spacing = unit(0.6, "lines"), legend.text = element_text(face = "plain", size = 11))

# Big text for the slides, the thresholds a bit bigger than the rest
# ERA5-Land only: no product name on the single bar
p_bars <- p_bars + theme(axis.text.x = element_text(size = 14),
                         axis.text.y = if (one_product) element_blank() else element_text(face = "bold", size = 14),
                         axis.title.x = element_text(face = "bold", size = 17, margin = margin(t = 8)),
                         legend.text = element_text(size = 14), strip.text = element_text(face = "bold", hjust = 0, size = 18),
                         plot.margin = margin(6, 18, 6, 16))
ggsave(file.path(OUT, paste0("heavy_days_shares_bars", SUFFIX, ".pdf")), p_bars, width = 9,
       height = 1.6 + (if (one_product) 1.3 else 2.1) * length(MM))


message("wrote the heavy days figures", SUFFIX, " in ", OUT)
