#========================================================================================#
#' Step 5, Model L: interpreting the LASSO (pairwise, lambda.min) - no new regressions.
#' Uses the post-LASSO coefficients (SCRATCH/step5/lasso/pairwise_selected.csv, % per 1 SD drier
#' year per unit of the term) and the unit ranks (same construction as 57_lasso.R).
#'
#'   lasso_coef_heatmap.pdf   5 x 5 per age: diagonal = main effect, upper triangle = pairwise term,
#'                            right-hand column = square; blank = dropped by the LASSO (appendix)
#'   lasso_entry_bars.pdf     strongest penalty each term survives (SCRATCH/step5/lasso/pairwise_entry.csv)
#'   lasso_pdp.pdf            partial dependence: average learned extra drought effect as one
#'                            variable's rank moves 0 -> 1, the others at their actual values
#'   lasso_surface.pdf        2-D partial dependence for 4 pairs x 3 ages; grey where < 25 units
#'                            have that combination of the two ranks (extrapolation)
#'
#' Run on a login node: Rscript 2_analysis/index/R/59_lasso_visuals.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step5", "lasso")
AGE_LV <- c("0-4", "5-64", "65+")
K <- c("poor", "rural", "farming", "unirrig", "hot")   # the 5 step-4 concepts (as model 0)

sel <- read_csv(file.path(IN, "pairwise_selected.csv"), show_col_types = FALSE) |>
  filter(rule == "lambda.min") |> mutate(age = factor(age, AGE_LV))

# Unit concept ranks, centred (same as 57_lasso.R)
u4 <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == "all")
Z <- tibble(poor = u4$c_poor, rural = u4$c_rural, farming = u4$c_farming, unirrig = u4$c_unirrigated, hot = u4$c_hot) |>
  mutate(across(everything(), \(x) x - 0.5))

# Learned extra effect for rows of z (data frame with the 8 centred ranks), age a
S_of <- function(z, a) {
  cf <- filter(sel, age == a)
  out <- numeric(nrow(z))
  for (j in seq_len(nrow(cf))) {
    t <- cf$term[j]
    x <- if (grepl(" x ", t)) { p <- strsplit(t, " x ")[[1]]; z[[p[1]]] * z[[p[2]]] }
         else if (grepl("\\^2$", t)) z[[sub("\\^2$", "", t)]]^2
         else z[[t]]
    out <- out + cf$post_pct[j] * x
  }
  out
}

# ---------------------------------------------------------------------------
# 1. Coefficient heatmap
# ---------------------------------------------------------------------------
cells <- sel |>
  mutate(type = case_when(grepl(" x ", term) ~ "pair", grepl("\\^2$", term) ~ "square", TRUE ~ "main"),
         a = case_when(type == "pair" ~ sub(" x .*", "", term), type == "square" ~ sub("\\^2$", "", term), TRUE ~ term),
         b = case_when(type == "pair" ~ sub(".* x ", "", term), type == "square" ~ "(square)", TRUE ~ term))
# put each pair in the upper triangle (row earlier in K than column)
cells <- cells |> mutate(swap = type == "pair" & match(a, K) > match(b, K),
                         a2 = ifelse(swap, b, a), b2 = ifelse(swap, a, b)) |>
  mutate(row = factor(a2, rev(K)), col = factor(b2, c(K, "(square)")))
lim <- max(abs(cells$post_pct))
p <- ggplot(cells, aes(col, row, fill = post_pct)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f", post_pct)), size = 2.4, colour = INK) +
  facet_wrap(~age, nrow = 1) +
  scale_fill_gradientn(colours = COR_RAMP, limits = c(-lim, lim), name = "% per 1 SD\ndrier year") +
  scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL,
       title = "LASSO terms kept (lambda.min): diagonal = main effect, above = interaction, right = square") +
  theme_deck(9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
save_pdf(p, "lasso_coef_heatmap.pdf", w = 10, h = 3.6)

# ---------------------------------------------------------------------------
# 1b. Order of entry along the LASSO path: bar length = the strongest penalty at which the term is
#     still in the model, relative to lambda.min (log scale). Longer = more support in the data.
#     Dashed: lambda.1se (the conservative choice); a term is kept there only if its bar crosses it.
# ---------------------------------------------------------------------------
ent <- read_csv(file.path(IN, "pairwise_entry.csv"), show_col_types = FALSE) |> mutate(age = factor(age, AGE_LV))
SIGN_LAB <- c(`1` = "raises the effect (+)", `-1` = "lowers the effect (-)", `0` = "dropped at lambda.min")
bars <- ent |>
  filter(entry_lambda > 0) |>
  mutate(rel = entry_lambda / lambda_min, sign = factor(SIGN_LAB[as.character(sign_at_min)], SIGN_LAB),
         term_pretty = gsub("unirrig", "unirrigated", gsub("\\^2", "\u00b2", term)),
         key = paste(age, term_pretty, sep = "___")) |>
  group_by(age) |> mutate(key = reorder(key, rel)) |> ungroup()
ref <- distinct(ent, age, lambda_min, lambda_1se) |> mutate(rel_1se = lambda_1se / lambda_min, age = factor(age, AGE_LV))
p <- ggplot(bars, aes(rel, key)) +
  geom_segment(aes(x = 0.3, xend = rel, y = key, yend = key, colour = sign), linewidth = 3.2) +
  geom_vline(data = ref, aes(xintercept = rel_1se), linetype = 2, colour = INK, linewidth = 0.5) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300), labels = c("1\n(lambda.min)", "3", "10", "30", "100", "300"), limits = c(0.3, 600)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.4) +
  scale_y_discrete(labels = \(x) sub("^.*___", "", x)) +
  scale_colour_manual(values = setNames(c(CORAL, BLUE, "grey70"), SIGN_LAB), name = NULL, drop = FALSE) +
  labs(x = "strongest penalty at which the term is still in the model (relative to lambda.min, log scale); dashed: lambda.1se", y = NULL) +
  theme_deck(9) + theme(legend.position = "top", panel.grid.major.y = element_blank())
save_pdf(p, "lasso_entry_bars.pdf", w = 10, h = 4.6)
print(ent |> filter(entry_rank <= 5) |> arrange(age, entry_rank) |> select(age, entry_rank, term, sign_at_min), n = 30)

# ---------------------------------------------------------------------------
# 2. Partial dependence on each variable (others at their actual values)
# ---------------------------------------------------------------------------
grid <- seq(-0.5, 0.5, by = 0.05)
pdp <- expand_grid(age = AGE_LV, var = K, g = grid) |>
  mutate(pd = pmap_dbl(list(age, var, g), \(a, v, g) { z <- Z; z[[v]] <- g; mean(S_of(z, a)) })) |>
  group_by(age, var) |> mutate(pd = pd - pd[g == 0]) |> ungroup() |>   # 0 at the median rank
  mutate(age = factor(age, AGE_LV), var = factor(var, K), rank = g + 0.5)
p <- ggplot(pdp, aes(rank, pd, colour = age)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~var, nrow = 1) +
  scale_colour_manual(values = c(`0-4` = CORAL, `5-64` = BLUE, `65+` = "grey45"), name = NULL) +
  scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1)) +
  labs(x = "rank on the variable (higher = more vulnerable)",
       y = "learned extra drought effect\n(% per 1 SD drier year, vs median rank)") +
  theme_deck(10) + theme(legend.position = "top")
save_pdf(p, "lasso_pdp.pdf", w = 10, h = 3.8)

# ---------------------------------------------------------------------------
# 3. 2-D partial dependence for key pairs, masked where data are thin
# ---------------------------------------------------------------------------
PAIRS <- list(c("rural", "poor"), c("rural", "farming"), c("poor", "unirrig"), c("poor", "hot"))
g10 <- seq(-0.45, 0.45, by = 0.1)
surf <- map(PAIRS, \(pr) {
  dens <- tibble(x = pmin(floor((Z[[pr[1]]] + 0.5) * 10), 9), y = pmin(floor((Z[[pr[2]]] + 0.5) * 10), 9)) |> count(x, y)
  expand_grid(age = AGE_LV, gx = g10, gy = g10) |>
    mutate(pd = pmap_dbl(list(age, gx, gy), \(a, gx, gy) { z <- Z; z[[pr[1]]] <- gx; z[[pr[2]]] <- gy; mean(S_of(z, a)) }),
           x = round((gx + 0.5) * 10 - 0.5), y = round((gy + 0.5) * 10 - 0.5),
           pair = paste(pr[1], "(x) by", pr[2], "(y)")) |>
    left_join(dens, by = c("x", "y")) |> mutate(n = replace_na(n, 0))
}) |> bind_rows() |>
  group_by(age) |> mutate(pd = pd - median(pd)) |> ungroup() |>
  mutate(age = factor(age, AGE_LV), pair = factor(pair, unique(pair)), pd_show = ifelse(n >= 25, pd, NA))
lim <- quantile(abs(surf$pd_show), 0.98, na.rm = TRUE)
p <- ggplot(surf, aes(gx + 0.5, gy + 0.5, fill = pmax(pmin(pd_show, lim), -lim))) +
  geom_tile() +
  facet_grid(age ~ pair) +
  scale_fill_gradientn(colours = COR_RAMP, limits = c(-lim, lim), na.value = "grey88",
                       name = "learned extra\ndrought effect\n(%, vs median)") +
  scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1)) +
  scale_y_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1)) +
  coord_equal() +
  labs(x = "rank on the first variable", y = "rank on the second variable",
       title = "Grey: fewer than 25 units with that combination (the model is extrapolating)") +
  theme_deck(9) + theme(panel.grid = element_blank())
save_pdf(p, "lasso_surface.pdf", w = 10, h = 6.4)

print(pdp |> group_by(age, var) |> summarise(top_minus_bottom = pd[rank == 1] - pd[rank == 0], .groups = "drop") |>
        pivot_wider(names_from = age, values_from = top_minus_bottom) |> mutate(across(where(is.numeric), \(x) round(x, 2))))
