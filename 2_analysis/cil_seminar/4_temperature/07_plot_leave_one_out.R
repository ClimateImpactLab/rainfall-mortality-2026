# ==============================================================================
# 07_plot_leave_one_out.R
#
# Leave one country out (06): the effect of one day at 35 C vs a 20 C day on
# the full panel, OLS with Carleton FE, as each country is left out, with
# 95% error bars, sorted by the estimate. Points are coloured by whether the
# country is in the Carleton et al. sample. Horizontal lines: the Carleton
# sample estimate (blue, from 01) and the full panel with no country left out
# (orange).
#
# Options: --age=3 (1 = 0-4, 2 = 5-64, 3 = 65+), --out (see ../paths.R)
#
# Input:  output/data/temperature_response/loo/loo_*.csv (06) and
#         curve_ols_carleton_carleton.csv (01)
# Output: temperature_loo_35C_age<age>.pdf
#
# Run from this folder:
#   Rscript 07_plot_leave_one_out.R
# ==============================================================================

library(data.table)
library(ggplot2)

CURVES <- "../../../output/data/temperature_response"
source("../paths.R")
OUT <- out_dir("temperature")

AGE <- as.integer(sub("--age=", "", grep("^--age=", commandArgs(trailingOnly = TRUE), value = TRUE)[1]))
if (is.na(AGE)) AGE <- 3
AGE_LAB <- c("0-4", "5-64", "65+")[AGE]
T_AT <- 35

# Carleton's countries, as in 01
CARLETON_ISO <- c("AUT", "BEL", "BGR", "CHE", "CHL", "CHN", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "FRA",
                  "GBR", "GRC", "HRV", "HUN", "IND", "IRL", "ISL", "ITA", "JPN", "LIE", "LTU", "LUX", "LVA", "MEX",
                  "MKD", "MLT", "MNE", "NLD", "NOR", "POL", "PRT", "ROU", "SVK", "SVN", "SWE", "TUR", "USA", "BRA")


# --------------
# Estimates
# --------------

loo <- rbindlist(lapply(list.files(file.path(CURVES, "loo"), "^loo_.*\\.csv$", full.names = TRUE), fread))[agegroup == AGE]
full <- loo[dropped == "none"]
loo <- loo[dropped != "none"]
carleton <- fread(file.path(CURVES, "curve_ols_carleton_carleton.csv"))[agegroup == AGE & temp == T_AT]
stopifnot(nrow(full) == 1, nrow(carleton) == 1)
message(nrow(loo), " countries left out one at a time")

# Countries sorted by the estimate without them; Brazil counted as Carleton (its pre-2011 years are)
loo[, group := fifelse(dropped %in% CARLETON_ISO, "Carleton et al. country", "new country")]
loo[, dropped := factor(dropped, levels = dropped[order(est)])]


# --------------
# Figure
# --------------

LINES <- data.table(y = c(carleton$est, full$est), what = c("Carleton et al. sample", "full panel, no country left out"))
COL <- c(`Carleton et al. country` = "#2072b1", `new country` = "#f4821d",
         `Carleton et al. sample` = "#2072b1", `full panel, no country left out` = "#f4821d")

p <- ggplot(loo, aes(x = dropped, y = est)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_hline(data = LINES, aes(yintercept = y, colour = what, linetype = what), linewidth = 0.9) +
  geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se, colour = group), width = 0, linewidth = 0.7) +
  geom_point(aes(colour = group), size = 2.5) +
  scale_colour_manual(values = COL, breaks = names(COL), name = NULL) +
  scale_linetype_manual(values = c(`Carleton et al. sample` = "solid", `full panel, no country left out` = "22"), guide = "none") +
  guides(colour = guide_legend(override.aes = list(linetype = c("blank", "blank", "solid", "22"),
                                                   shape = c(16, 16, NA, NA)))) +
  labs(x = "country left out", y = paste0("deaths per 100,000, age ", AGE_LAB, "\n(one day at ", T_AT, " °C vs a 20 °C day)")) +
  theme_minimal(base_size = 15) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 10), legend.position = "bottom")

f <- file.path(OUT, paste0("temperature_loo_", T_AT, "C_age", AGE, ".pdf"))
ggsave(f, p, width = 13, height = 6)
message("wrote ", f)
