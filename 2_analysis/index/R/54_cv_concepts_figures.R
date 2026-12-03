#========================================================================================#
#' Figures and table for the CV choice of concepts (53_cv_concepts.R; SCRATCH/step5/cv_subsets/)
#'
#'   cv_subsets_rank.pdf        all 26 models per age, sorted by CV gain over "none" (+/- 1 SE of the
#'                              paired difference with none), coloured by type; chosen ones marked
#'   cv_subsets_lines.pdf       drought effect of each age's chosen model (best CV) vs the first concept,
#'                              at the 10th / 50th / 90th pct of the second; 95% CI
#'   tables/tab_cv_subsets.tex  coefficients of the chosen models (% per 1 SD drier year), CV gain, N
#'
#' Run on a login node: Rscript 2_analysis/index/R/54_cv_concepts_figures.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
IN <- file.path(SCRATCH, "step5", "cv_subsets")
AGE_LV <- c("0-4", "5-64", "65+")
TYPE_LV <- c("none", "one concept", "two, additive", "two + interaction")
TYPE_COL <- setNames(c("grey55", "#9DBFF7", BLUE, CORAL), TYPE_LV)
s <- read_csv(file.path(IN, "cv_summary.csv"), show_col_types = FALSE)
co <- read_csv(file.path(IN, "chosen_coefs.csv"), show_col_types = FALSE)
if ("summary" %in% names(co)) co <- filter(co, summary == HEADLINE)
pretty <- function(m) gsub(" \\* ", " × ", m)   # a * b = a + b + a x b

# --- ranking plot
rk <- s |>
  mutate(type = factor(type, TYPE_LV), age = factor(age, AGE_LV), lab = pretty(model),
         key = paste(age, lab, sep = "___"),
         mark = case_when(chosen_best & chosen_1se ~ "chosen (best and 1-SE)", chosen_best ~ "chosen: best",
                          chosen_1se ~ "chosen: 1-SE rule", TRUE ~ NA_character_)) |>
  group_by(age) |> mutate(key = reorder(key, gain)) |> ungroup()
thr <- s |> filter(chosen_best) |> transmute(age = factor(age, AGE_LV), cut = gain)
p <- ggplot(rk, aes(gain, key, colour = type)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = gain - se_vs_none, xmax = gain + se_vs_none), height = 0, linewidth = 0.5, alpha = 0.6) +
  geom_point(size = 1.7) +
  geom_point(data = filter(rk, !is.na(mark)), aes(shape = mark), size = 3.6, colour = INK, stroke = 0.8) +
  facet_wrap(~age, nrow = 1, scales = "free_y") +
  scale_y_discrete(labels = \(x) sub("^.*___", "", x)) +
  scale_colour_manual(values = TYPE_COL, name = NULL) +
  scale_shape_manual(values = c(`chosen (best and 1-SE)` = 1, `chosen: best` = 0, `chosen: 1-SE rule` = 5), name = NULL) +
  labs(x = "out-of-fold MSE, % improvement over no heterogeneity (mean of 20 repeats; bars: +/- 1 SE)", y = NULL) +
  theme_deck(8.5) + theme(legend.position = "top", panel.grid.major.y = element_blank(),
                          legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
save_pdf(p, "cv_subsets_rank.pdf", w = 10, h = 5)

# --- coefficient table: one column per chosen model (best; plus 1-SE where different)
cols <- co |> distinct(age, rule, model) |>
  group_by(age, model) |> summarise(rule = paste(sort(rule, decreasing = TRUE), collapse = " = "), .groups = "drop") |>
  mutate(age = factor(age, AGE_LV)) |> arrange(age, desc(grepl("best", rule)))
K4 <- tolower(unique(VARS$concept[VARS$var %in% STEP4_VARS]))
ROW <- c(D = sprintf("$%s$ (median unit)", TREAT_SYM), setNames(sprintf("$%s \\times$ %s", TREAT_SYM, K4), paste0("L_", K4)))
inter <- unique(co$term[grepl("^P_", co$term)])
ROW <- c(ROW, setNames(map_chr(inter, \(t) { p <- strsplit(sub("^P_", "", t), "_")[[1]]; sprintf("$%s \\times$ %s $\\times$ %s", TREAT_SYM, p[1], p[2]) }), inter))
ROW <- ROW[names(ROW) %in% co$term]
cell <- function(x) {
  if (!nrow(x)) return(c("", ""))
  st <- ifelse(x$p < 0.01, "^{***}", ifelse(x$p < 0.05, "^{**}", ifelse(x$p < 0.1, "^{*}", "")))
  c(sprintf("$%.2f%s$", x$est, st), sprintf("(%.2f)", x$se))
}
body <- character()
for (r in names(ROW)) {
  cc <- map(seq_len(nrow(cols)), \(j) cell(filter(co, age == cols$age[j], model == cols$model[j], term == r) |> slice(1)))
  body <- c(body, paste(c(ROW[[r]], map_chr(cc, 1)), collapse = " & "), paste(c("", map_chr(cc, 2)), collapse = " & "))
}
one <- function(f) map_chr(seq_len(nrow(cols)), \(j) f(cols$age[j], cols$model[j]))
gain_row <- one(\(a, m) sprintf("%.3f", filter(s, age == a, model == m)$gain))
se_row <- one(\(a, m) sprintf("(%.3f)", filter(s, age == a, model == m)$se_vs_none))
r2_row <- one(\(a, m) sprintf("%.2f", 1e4 * filter(co, age == a, model == m)$wr2[1]))
n_row <- one(\(a, m) format(filter(co, age == a, model == m)$n_obs[1], big.mark = ","))
head1 <- paste(c("", as.character(cols$age)), collapse = " & ")
head2 <- paste(c("", sprintf("\\footnotesize %s", gsub(" \\* ", " $\\\\times$ ", cols$model))), collapse = " & ")
head3 <- paste(c("", sprintf("\\footnotesize (%s)", sub("1se", "1-SE", cols$rule))), collapse = " & ")
tex <- c(sprintf("\\begin{tabular}{l%s}", strrep("c", nrow(cols))), "\\toprule",
         paste0(head1, " \\\\"), paste0(head2, " \\\\"), paste0(head3, " \\\\"), "\\midrule",
         paste0(body, " \\\\"), "\\midrule",
         paste0(paste(c("CV gain over none (\\%)", gain_row), collapse = " & "), " \\\\"),
         paste0(paste(c("", se_row), collapse = " & "), " \\\\"),
         paste0(paste(c("Within $R^2$ ($\\times10^4$)", r2_row), collapse = " & "), " \\\\"),
         paste0(paste(c("Observations", n_row), collapse = " & "), " \\\\"),
         "\\bottomrule", "\\end{tabular}")
writeLines(tex, file.path(TAB_DIR, add_suffix("tab_cv_subsets.tex")))
message("wrote tables/tab_cv_subsets.tex")

# --- effect lines for each age's best model: x = first concept, lines = second concept at its
# 10th / 50th / 90th percentile. A one-concept model has one line; "none" is flat over x in [0, 1].
u4 <- readRDS(file.path(SCRATCH, "indices_step4.rds")) |> filter(cut == "all") |>
  select(all_of(paste0("c_", K4))) |> rename_with(\(x) sub("^c_", "", x))
M <- map(AGE_LV, \(a) readRDS(file.path(IN, paste0("chosen_", a, "_best.rds")))) |> set_names(AGE_LV)
# b, V of the summary being plotted (the rds keeps every summary; b, V are the headline's)
M <- map(M, \(m) { s <- m$summaries[[HEADLINE]]; if (!is.null(s)) { m$b <- s$b; m$V <- s$V }; m })
concepts_of <- function(m) sub("^L_", "", grep("^L_", m$terms, value = TRUE))
eff <- function(m, r1, r2) {
  nk <- length(concepts_of(m))
  X <- cbind(1, if (nk >= 1) r1 - 0.5, if (nk >= 2) r2 - 0.5)
  if (any(grepl("^P_", m$terms))) X <- cbind(X, (r1 - 0.5) * (r2 - 0.5))
  tibble(r1 = r1, est = as.vector(X %*% m$b), se = sqrt(rowSums((X %*% m$V) * X)))
}
LEV <- c(low = 0.1, median = 0.5, high = 0.9)
LEV_LAB <- c(low = "low (10th pct)", median = "median", high = "high (90th pct)")
strip <- map_chr(M, \(m) { k <- concepts_of(m)
  sprintf("%s: %s%s", m$age, pretty(m$model),
          switch(as.character(length(k)), `0` = "", `1` = sprintf("  (x = %s)", k[1]),
                 sprintf("  (x = %s, lines = %s)", k[1], k[2]))) })
ln <- map(AGE_LV, \(a) {
  m <- M[[a]]; k <- concepts_of(m)
  x1 <- if (length(k)) u4[[k[1]]] else c(0, 1)
  lev <- if (length(k) == 2) seq_along(LEV) else 2   # one line (median) unless there is a second concept
  q2 <- if (length(k) == 2) quantile(u4[[k[2]]], LEV, type = 1) else rep(0.5, 3)
  map(lev, \(i) eff(m, seq(min(x1), max(x1), length.out = 60), q2[[i]]) |> mutate(level = LEV_LAB[[i]])) |>
    bind_rows() |> mutate(age = a)
}) |> bind_rows() |> mutate(panel = factor(strip[age], strip), level = factor(level, LEV_LAB))
LCOL <- setNames(c("#9DBFF7", BLUE, "#1F2A44"), LEV_LAB)
p <- ggplot(ln, aes(r1, est, colour = level, fill = level)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.10, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~panel, nrow = 1) +
  scale_colour_manual(values = LCOL, name = "rank on the second concept (lines)") +
  scale_fill_manual(values = LCOL, name = "rank on the second concept (lines)") +
  labs(x = "rank on the first concept (x): 0 = least, 1 = most vulnerable",
       y = paste0("% change in deaths ", EFFECT_SHORT, "\n(", COMB_LAB, "), 95% CI")) +
  theme_deck(9) + theme(legend.position = "top")
save_pdf(p, "cv_subsets_lines.pdf", w = 10, h = 4)

for (a in AGE_LV) {
  m <- M[[a]]; k <- concepts_of(m)
  if (length(k) < 2) next
  q1 <- quantile(u4[[k[1]]], c(0.1, 0.9), type = 1); q2 <- quantile(u4[[k[2]]], c(0.1, 0.9), type = 1)
  e <- bind_rows(eff(m, q1, q2[1]) |> mutate(r2 = q2[1]), eff(m, q1, q2[2]) |> mutate(r2 = q2[2]))
  message(a, " ", m$model, ": ", paste(sprintf("(%.2f,%.2f) %.2f [%.2f]", e$r1, e$r2, e$est, e$se), collapse = "; "))
}
