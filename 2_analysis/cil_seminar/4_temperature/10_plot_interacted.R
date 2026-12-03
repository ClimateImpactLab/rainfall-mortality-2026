# ==============================================================================
# 10_plot_interacted.R
#
# The temperature response by income and climate (08, 09), OLS with Carleton
# FE, for one age group (65+ by default):
#
#  1. temperature_het_grid: income x climate terciles (3 x 3, as in Carleton's
#     Figure I), the interacted response at each cell's mean income and
#     climate, from the Carleton sample (blue), the full panel (orange) and
#     the published Carleton et al. model (black dashed). Each cell says how
#     many ADM1s of each sample it has.
#  2. temperature_het_bins: the same grid, our interacted curves (solid) vs
#     the uninteracted model run on the cell alone (dashed), per sample.
#  3. temperature_het_35C: the effect of a 35 C day along income (climate at
#     the median ADM1) and along climate (income at the median ADM1), each
#     sample's line drawn over its own ADM1s' 5th-95th percentile range.
#  4. temperature_het_col: Colombia's own response (08, alone) vs the
#     interacted models at Colombia's population-weighted income and climate,
#     all 3 age groups.
#
# Terciles and cell means are over the full panel's ADM1s, unweighted (08).
# The published model's long-run temperature is GMFD, ours ERA5-Land: it is
# evaluated at our values, so it is a close but not exact comparison.
#
# Options: --age=3 (1 = 0-4, 2 = 5-64, 3 = 65+), --out (see ../paths.R)
#
# Input:  output/data/temperature_response/interacted/ (08 and 09)
# Output: the 4 figures above, ending in _age<age>.pdf (4: _col.pdf)
#
# Run from this folder:
#   Rscript 10_plot_interacted.R
# ==============================================================================

library(data.table)
library(ggplot2)
library(patchwork)

IN <- "../../../output/data/temperature_response/interacted"
source("../paths.R")
OUT <- out_dir("temperature")

AGE <- as.integer(sub("--age=", "", grep("^--age=", commandArgs(trailingOnly = TRUE), value = TRUE)[1]))
if (is.na(AGE)) AGE <- 3
ages_lab <- c("0-4", "5-64", "65+")
ORDER <- 4
T_REF <- 20
T_GRID <- -10:40

SAMPLE_LAB <- c(carleton = "Carleton et al. sample", full = "new full panel", published = "Carleton et al. (2022), published")
SAMPLE_COL <- setNames(c("#2072b1", "#f4821d", "black"), SAMPLE_LAB)
SAMPLE_LTY <- setNames(c("solid", "solid", "22"), SAMPLE_LAB)
Y_LAB <- "deaths per 100,000\n(one day at T vs a 20 °C day)"


# --------------
# Models
# --------------

# Ours: coefficients on X_k, X_k x income, X_k x climate (X_k = (T/10)^k / 365 summed over days)
ours <- lapply(c(carleton = "carleton", full = "full"), function(s) readRDS(file.path(IN, paste0("interacted_", s, ".rds"))))

# Published: coefficients on sum of T^k, x income, x climate; the name gives the age, order and covariate
pub_raw <- fread(file.path(IN, "carleton_published_interacted.csv"))
pub_names <- with(pub_raw, paste0("agegroup::", substr(name, 1, 1), ":X",
                                  fifelse(grepl("loggdppc", name), "I", fifelse(grepl("lr_tavg", name), "C", "")),
                                  sub(".*tavg_poly_([1-4]).*", "\\1", name)))
pub <- list(b = setNames(pub_raw$b, pub_names),
            V = matrix(as.matrix(pub_raw[, paste0("v", 1:36), with = FALSE]), 36, 36, dimnames = list(pub_names, pub_names)))

# One day at T vs a 20 C day at income inc and climate clim, with the delta-method SE.
# w_k is (T/10)^k - 2^k over 365 for ours, T^k - 20^k for the published model
predict_het <- function(m, a, inc, clim, temps, published = FALSE) {
  nm <- c(paste0("agegroup::", a, ":X", 1:ORDER), paste0("agegroup::", a, ":XI", 1:ORDER), paste0("agegroup::", a, ":XC", 1:ORDER))
  b <- m$b[nm]; V <- m$V[nm, nm]
  rbindlist(lapply(temps, function(T) {
    w <- if (published) T^(1:ORDER) - T_REF^(1:ORDER) else ((T / 10)^(1:ORDER) - (T_REF / 10)^(1:ORDER)) / 365
    g <- c(w, w * inc, w * clim)
    data.table(temp = T, est = sum(g * b), se = sqrt(drop(t(g) %*% V %*% g)))
  }))
}

# The 3 models at one point
predict_all <- function(a, inc, clim, temps) {
  rbind(predict_het(ours$carleton, a, inc, clim, temps)[, sample := "carleton"],
        predict_het(ours$full, a, inc, clim, temps)[, sample := "full"],
        predict_het(pub, a, inc, clim, temps, published = TRUE)[, sample := "published"])
}


# --------------
# Cells
# --------------

adm1 <- fread(file.path(IN, "adm1_covariates.csv"))
cells <- adm1[, .(inc = mean(inc), clim = mean(clim), n_full = .N, n_carleton = sum(in_carleton)), by = .(inc_t, clim_t)]
INC_LAB <- c("low income", "middle income", "high income")
CLIM_LAB <- c("cold", "temperate", "hot")
# Labels with the tercile's mean over its ADM1s (cells differ a little within a tercile); rich on top, cold on the left
cells[, inc_lab := paste0(INC_LAB[inc_t], "\n(log GDPpc ", sprintf("%.1f", adm1[inc_t == .BY$inc_t, mean(inc)]), ")"), by = inc_t]
cells[, clim_lab := paste0(CLIM_LAB[clim_t], " (", sprintf("%.0f", adm1[clim_t == .BY$clim_t, mean(clim)]), " °C)"), by = clim_t]
cells[, inc_lab := factor(inc_lab, levels = unique(inc_lab[order(-inc_t)]))]
cells[, clim_lab := factor(clim_lab, levels = unique(clim_lab[order(clim_t)]))]
cells[, n_text := sprintf("ADM1s: %d full / %d Carleton", n_full, n_carleton)]

grid <- rbindlist(lapply(seq_len(nrow(cells)), function(i) {
  predict_all(AGE, cells$inc[i], cells$clim[i], T_GRID)[, `:=`(inc_t = cells$inc_t[i], clim_t = cells$clim_t[i])]
}))
grid <- merge(grid, cells[, .(inc_t, clim_t, inc_lab, clim_lab)], by = c("inc_t", "clim_t"))
grid[, sample := factor(SAMPLE_LAB[sample], levels = SAMPLE_LAB)]

theme_het <- theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom",
        legend.key.width = unit(1.5, "cm"), panel.border = element_rect(colour = "grey85", fill = NA))


# --------------
# 1. Grid
# --------------

p1 <- ggplot(grid, aes(x = temp, y = est, colour = sample, fill = sample, linetype = sample)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = NA, alpha = 0.1) +
  geom_line(linewidth = 1) +
  geom_text(data = cells, aes(x = -9, y = Inf, label = n_text), inherit.aes = FALSE, hjust = 0, vjust = 1.5, size = 3.3, colour = "grey30") +
  scale_colour_manual(values = SAMPLE_COL, name = NULL) +
  scale_fill_manual(values = SAMPLE_COL, name = NULL) +
  scale_linetype_manual(values = SAMPLE_LTY, name = NULL) +
  facet_grid(inc_lab ~ clim_lab) +
  labs(x = "daily mean temperature (°C)", y = Y_LAB, title = paste("age", ages_lab[AGE])) +
  theme_het
ggsave(file.path(OUT, paste0("temperature_het_grid_age", AGE, ".pdf")), p1, width = 13, height = 10)


# --------------
# 2. Interacted vs the cell alone
# --------------

bin_files <- list.files(IN, "^bin_(carleton|full)_i[1-3]_c[1-3]\\.csv$", full.names = TRUE)
bins <- rbindlist(lapply(bin_files, fread))[agegroup == AGE & temp %in% T_GRID]
bins <- merge(bins, cells[, .(inc_t, clim_t, inc_lab, clim_lab)], by = c("inc_t", "clim_t"))
bins[, `:=`(sample = factor(SAMPLE_LAB[sample], levels = SAMPLE_LAB), what = "cell alone")]
g2 <- grid[sample != SAMPLE_LAB["published"]][, what := "interacted"]
both <- rbind(g2[, .(temp, est, se, sample, inc_lab, clim_lab, what)], bins[, .(temp, est, se, sample, inc_lab, clim_lab, what)])

p2 <- ggplot(both, aes(x = temp, y = est, colour = sample, linetype = what)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_ribbon(data = both[what == "cell alone"], aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se, fill = sample),
              colour = NA, alpha = 0.08) +
  geom_line(linewidth = 1) +
  geom_text(data = cells, aes(x = -9, y = Inf, label = n_text), inherit.aes = FALSE, hjust = 0, vjust = 1.5, size = 3.3, colour = "grey30") +
  scale_colour_manual(values = SAMPLE_COL[1:2], name = NULL) +
  scale_fill_manual(values = SAMPLE_COL[1:2], guide = "none") +
  scale_linetype_manual(values = c(interacted = "solid", `cell alone` = "22"), name = NULL) +
  facet_grid(inc_lab ~ clim_lab) +
  # the cells alone are wild where a cell has no days (cold days in hot cells): y cut to the interacted curves' range
  coord_cartesian(ylim = range(grid$est) + c(-10, 10)) +
  labs(x = "daily mean temperature (°C)", y = Y_LAB, title = paste("age", ages_lab[AGE], "- interacted model vs the cell alone")) +
  theme_het
ggsave(file.path(OUT, paste0("temperature_het_bins_age", AGE, ".pdf")), p2, width = 13, height = 10)


# --------------
# 3. A 35 C day along income and along climate
# --------------

# Each sample's ADM1s and their 5th-95th percentile range (the published model over the Carleton sample's)
support <- function(s, v) {
  x <- if (s == "full") adm1[[v]] else adm1[in_carleton == TRUE][[v]]
  quantile(x, c(0.05, 0.95))
}
med <- adm1[, .(inc = median(inc), clim = median(clim))]
along <- function(v) {
  rbindlist(lapply(names(SAMPLE_LAB), function(s) {
    r <- support(if (s == "published") "carleton" else s, v)
    xs <- seq(r[1], r[2], length.out = 60)
    m <- switch(s, carleton = ours$carleton, full = ours$full, published = pub)
    rbindlist(lapply(xs, function(x) {
      inc <- if (v == "inc") x else med$inc; clim <- if (v == "clim") x else med$clim
      predict_het(m, AGE, inc, clim, 35, published = s == "published")[, `:=`(x = x, sample = s)]
    }))
  }))[, `:=`(along = v, sample = factor(SAMPLE_LAB[sample], levels = SAMPLE_LAB))]
}
marg_plot <- function(d, x_lab, first) {
  ggplot(d, aes(x = x, y = est, colour = sample, fill = sample, linetype = sample)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = NA, alpha = 0.1) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = SAMPLE_COL, name = NULL) +
    scale_fill_manual(values = SAMPLE_COL, name = NULL) +
    scale_linetype_manual(values = SAMPLE_LTY, name = NULL) +
    labs(x = x_lab, y = if (first) paste0("deaths per 100,000, age ", ages_lab[AGE], "\n(one day at 35 °C vs a 20 °C day)") else NULL) +
    theme_minimal(base_size = 15) + theme(panel.grid.minor = element_blank())
}
p3 <- (marg_plot(along("inc"), sprintf("log GDP per capita (ADM1 average)\nclimate at the median ADM1, %.0f °C", med$clim), TRUE) |
       marg_plot(along("clim"), sprintf("long-run mean temperature (°C)\nincome at the median ADM1, log GDPpc %.1f", med$inc), FALSE)) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.key.width = unit(1.5, "cm"))
ggsave(file.path(OUT, paste0("temperature_het_35C_age", AGE, ".pdf")), p3, width = 13, height = 6)


# --------------
# 4. Colombia alone vs the interacted prediction at its income and climate
# --------------

col_f <- file.path(IN, "alone_COL.csv")
if (file.exists(col_f)) {
  col_pt <- adm1[iso == "COL", .(inc = weighted.mean(inc, pop65), clim = weighted.mean(clim, pop65))]
  # from 5 C up: Colombia has almost no colder days, and its own curve explodes below
  T_COL <- 5:40
  pred <- rbindlist(lapply(1:3, function(a) predict_all(a, col_pt$inc, col_pt$clim, T_COL)[, agegroup := a]))
  pred[, sample := paste("interacted,", SAMPLE_LAB[sample])]
  col <- fread(col_f)[temp %in% T_COL][, sample := "Colombia alone"]
  d4 <- rbind(pred, col[, .(temp, est, se, sample, agegroup)])
  d4[, age := factor(ages_lab[agegroup], levels = ages_lab)]
  COL4 <- setNames(c("#c0392b", SAMPLE_COL), c("Colombia alone", paste("interacted,", SAMPLE_LAB)))
  LTY4 <- setNames(c("solid", SAMPLE_LTY), names(COL4))
  d4[, sample := factor(sample, levels = names(COL4))]
  p4 <- ggplot(d4, aes(x = temp, y = est, colour = sample, fill = sample, linetype = sample)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = NA, alpha = 0.1) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = COL4, name = NULL) +
    scale_fill_manual(values = COL4, name = NULL) +
    scale_linetype_manual(values = LTY4, name = NULL) +
    facet_wrap(~age, scales = "free_y") +
    labs(x = "daily mean temperature (°C)", y = Y_LAB,
         title = sprintf("Colombia: own response vs the interacted models at its income (log GDPpc %.1f) and climate (%.1f °C)",
                         col_pt$inc, col_pt$clim)) +
    guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
    theme_het
  ggsave(file.path(OUT, "temperature_het_col.pdf"), p4, width = 14, height = 6)
}

message("wrote temperature_het_{grid,bins,35C}_age", AGE, ".pdf and temperature_het_col.pdf in ", OUT)
