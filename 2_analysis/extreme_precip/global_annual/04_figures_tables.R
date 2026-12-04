# ============================================================================
# 04_figures_tables.R
#
# Figures and tables of the precip cubic regs (03_regs.R):
#  - the heterogeneity terciles, for every het var
#  - which countries make up each tercile
#  - where the pooled response comes from: by country, Andes vs the rest, by
#    ERA5-Land / CHIRPS ratio, and leaving each big country out
#
# Every number: 100 x log change in annual deaths from one day of x mm vs a
# 0 mm day (about %), at 100, 150 and 200 mm (up to 250 mm in the pooled
# table, where days that heavy are frequent enough).
#
# Input: the runs of 03_regs.R with precip at t and the t+1 placebo.
#
# Output: tables/ and figures/ in output/data/extreme_precip/global-annual/,
# plus het_summary_200mm.csv and het_composition.csv in heterogeneity/
#
# Run from this folder, on a compute node: Rscript 04_figures_tables.R
# ============================================================================


# ------------
# Settings
# ------------

library(ggplot2)

# Options, panel, groups and regression functions shared by this folder
source("reg_functions.R")

# Day sizes in the het tables
TABLE_MM <- c(100, 150, 200)

# The 3 precip versions and the suffix of their output files (see run_name)
# The 2 CHIRPS sample versions keep only admin unit-years with both products
rains <- c(era5land = "", era5land_chirpsample = "_chirpsample", chirps = "_chirps")
rain_labels <- c(era5land = "ERA5-Land, full panel", era5land_chirpsample = "ERA5-Land, CHIRPS sample",
                 chirps = "CHIRPS, CHIRPS sample")


# ---------------------------------
# Heterogeneity: the saved fits
# ---------------------------------

# Saved fits: precip version x trends x FE, each a list with one fit per het var
# A missing run gives NULL, and its tables are skipped
read_fit <- function(fe, trends, rain) {
  f <- file.path(het_dir, paste0("het_k3_", fe, if (trends == "yes") "_trends", rains[[rain]], "_coefs.rds"))
  if (file.exists(f)) readRDS(f) else NULL
}
fits <- lapply(setNames(names(rains), names(rains)), function(rain)
  lapply(c(no = "no", yes = "yes"), function(tr) lapply(c(main = "main", saturated = "saturated"), function(fe) read_fit(fe, tr, rain))))

# One tercile's effect: het var, precip version, trends, FE, age, tercile, day size, period
effect <- function(v, rain, tr, fe, age, grp, x, per) {
  f <- fits[[rain]][[tr]][[fe]][[v]]
  if (is.null(f)) return(c(est = NA, se = NA))
  wsum(f, coef_weights(paste(age, grp, sep = "_"), x, per))
}


# ------------------------------------------------------------
# Heterogeneity tables: one per het var and precip version
# ------------------------------------------------------------

# Columns: tercile x FE x (t, placebo), rows: age group x day size, SE below
for (rain in names(rains)) for (v in vars$model) {
  if (is.null(fits[[rain]]$no$saturated)) next
  info <- filter(vars, model == v)
  terciles <- c(info$low, "middle", info$high)
  g <- fits[[rain]]$no$saturated[[v]]$groups
  
  # Columns: tercile x FE x period
  cols <- expand.grid(per = c("t", "t+1"), fe = c("main", "saturated"), grp = g, stringsAsFactors = FALSE)
  pl_cols <- which(cols$per == "t+1")

  # Table head: terciles, then FE, then period
  lines <- c(paste0("\\begin{tabular}{ll", strrep("rrrr", 3), "}"), "\\toprule",
             paste0(" & & ", paste0("\\multicolumn{4}{c}{", terciles, " tercile}", collapse = " & "), " \\\\"),
             paste0(paste0("\\cmidrule(lr){", 3 + 4 * (0:2), "-", 6 + 4 * (0:2), "}"), collapse = " "),
             paste0(" & & ", paste(rep("\\multicolumn{2}{c}{main FE} & \\multicolumn{2}{c}{saturated FE}", 3), collapse = " & "), " \\\\"),
             paste0("age & day & ", paste(rep("$t$ & placebo", 6), collapse = " & "), " \\\\"), "\\midrule")
  for (age in names(ages)) {
    
    # Joint test of each tercile x FE's whole placebo curve
    joint <- mapply(function(fe, grp) {
      f <- fits[[rain]]$no[[fe]][[v]]
      if (is.null(f)) NA else placebo_joint_p(f, paste(age, grp, sep = "_"))
    }, cols$fe[pl_cols], cols$grp[pl_cols])
    
    # Effect and placebo at each day size, every tercile x FE
    est <- lapply(TABLE_MM, function(x) t(mapply(function(per, fe, grp) effect(v, rain, "no", fe, age, grp, x, per),
                                                  cols$per, cols$fe, cols$grp)))
    
    # "+ trends" rows: only under a significant joint placebo test (p < 0.05), per tercile x FE
    # The stars of each day size stay in the table
    flag <- sapply(joint, function(p) rep(bad_placebo(p), length(TABLE_MM)))
    for (j in seq_along(TABLE_MM)) {
      r <- est[[j]]
      lines <- c(lines, est_se_rows(paste0(if (j == 1) ages[[age]] else "", " & ", TABLE_MM[j], " mm"), 2, r[, "est"], r[, "se"]))
      if (any(flag[j, ])) {
        on <- rep(flag[j, ], each = 2)
        rt <- t(mapply(function(per, fe, grp, b) if (b) effect(v, rain, "yes", fe, age, grp, TABLE_MM[j], per) else c(est = NA, se = NA),
                       cols$per, cols$fe, cols$grp, on))
        lines <- c(lines, est_se_rows(" & \\textit{+ trends}", 2, rt[, "est"], rt[, "se"]))
      }
    }
    lines <- c(lines, paste0(" & \\textit{joint test, placebo = 0 at all days (p)} & ",
                             paste(c(rbind("", sapply(joint, p_cell))), collapse = " & "), " \\\\"))
    if (age != names(ages)[length(ages)]) lines <- c(lines, "\\midrule")
  }
  # One table per het var and precip version
  writeLines(c(lines, "\\bottomrule", "\\end{tabular}"), file.path(tables_dir, paste0("het_", v, "_", rain, ".tex")))
}


# --------------------------------------------------
# Heterogeneity summary: every het var at 200 mm
# --------------------------------------------------

# Effect at 200 mm at t in each tercile, with the joint placebo test, for every het var, precip version, FE and age group
grid <- expand.grid(rain = names(rains), fe = c("main", "saturated"), v = vars$model, agegroup = names(ages), i = 1:3,
                    stringsAsFactors = FALSE)
grid <- grid[sapply(seq_len(nrow(grid)), function(k) !is.null(fits[[grid$rain[k]]]$no[[grid$fe[k]]])), ]
vals <- t(mapply(function(rain, fe, v, age, i) {
  f <- fits[[rain]]$no[[fe]][[v]]
  grp <- f$groups[i]
  c(effect(v, rain, "no", fe, age, grp, 200, "t"), joint = placebo_joint_p(f, paste(age, grp, sep = "_")))
}, grid$rain, grid$fe, grid$v, grid$agegroup, grid$i))
summary <- as_tibble(grid) %>%
  mutate(est = vals[, "est"], se = vals[, "se"], joint = vals[, "joint"],
         tercile = factor(c("lowest", "middle", "highest")[i], levels = c("lowest", "middle", "highest")),
         age = factor(ages[agegroup], levels = ages),
         var = factor(vars$label[match(v, vars$model)], levels = vars$label),
         version = factor(rain_labels[rain], levels = rain_labels),
         placebo = ifelse(!is.na(joint) & joint < 0.10, "placebo significant", "placebo not significant"))
write_csv(summary, file.path(het_dir, "het_summary_200mm.csv"))

# One page per FE set: het vars in rows, age groups in columns
for (fe in c("main", "saturated")) {
  d <- filter(summary, .env$fe == fe)
  if (nrow(d) == 0) next
  p <- ggplot(d, aes(x = tercile, y = est, colour = version, shape = placebo)) +
    geom_hline(yintercept = 0, colour = ink, linewidth = 0.3) +
    geom_errorbar(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), width = 0, linewidth = 0.4,
                  position = position_dodge(width = 0.6)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.6), fill = "white") +
    scale_colour_manual(values = c("#B9A3D6", "#6A3D9A", "#2E8B57"), name = NULL) +
    scale_shape_manual(values = c(`placebo not significant` = 16, `placebo significant` = 21), name = NULL) +
    facet_grid(var ~ age, scales = "free_y", labeller = labeller(var = label_wrap_gen(18))) +
    labs(x = "tercile of the het var (cut across countries)", y = "% change in annual deaths, one 200 mm day") +
    theme_minimal(base_size = 8) +
    theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          axis.text = element_text(colour = ink), strip.text = element_text(face = "bold"), strip.text.y = element_text(angle = 0))
  ggsave(file.path(figures_dir, paste0("het_summary_", fe, ".pdf")), p, width = 8, height = 10)
}


# -------------------------------------------------------
# Heterogeneity: which countries make up each tercile
# -------------------------------------------------------

# Terciles are cut across countries, so one tercile can be mostly a few
# countries. This table shows which ones

# Each admin unit's tercile, as in the main regressions, with its country and
# its number of 100+ mm days
panel <- load_panel()
units <- panel %>%
  distinct(admin_code, iso, year, era5_days100) %>%
  group_by(admin_code, iso) %>%
  summarize(heavy_days = sum(era5_days100, na.rm = TRUE), .groups = "drop")

# Each country's share of a tercile's admin units and of its heavy days
composition <- bind_rows(lapply(vars$model, function(v) {
  bin_groups(panel, v) %>%
    inner_join(units, by = "admin_code") %>%
    group_by(group, iso) %>%
    summarize(units = n(), heavy_days = sum(heavy_days), .groups = "drop") %>%
    group_by(group) %>%
    mutate(share_units = 100 * units / sum(units), share_heavy_days = 100 * heavy_days / sum(heavy_days)) %>%
    ungroup() %>%
    mutate(model = v)
}))
write_csv(composition, file.path(het_dir, "het_composition.csv"))

# Table: per het var and tercile, the admin units, the 3 countries with the
# most admin units, and the 3 with the most heavy days (shares in %)
top3 <- function(d, col) {
  d <- d[order(-d[[col]]), ][1:min(3, nrow(d)), ]
  paste(sprintf("%s %.0f", d$iso, d[[col]]), collapse = ", ")
}
lines <- c("\\begin{tabular}{llrll}", "\\toprule",
           "het var & tercile & admin units & most admin units (\\%) & most heavy days (\\%) \\\\", "\\midrule")
for (v in vars$model) {
  info <- filter(vars, model == v)
  terciles <- c(info$low, "middle", info$high)
  for (k in 1:3) {
    d <- filter(composition, model == v, group == sprintf("%02d", k))
    if (nrow(d) == 0) next
    lines <- c(lines, paste0(if (k == 1) info$label else "", " & ", terciles[k], " & ", format(sum(d$units), big.mark = ","),
                             " & ", top3(d, "share_units"), " & ", top3(d, "share_heavy_days"), " \\\\"))
  }
  if (v != tail(vars$model, 1)) lines <- c(lines, "\\addlinespace")
}
writeLines(c(lines, "\\bottomrule", "\\end{tabular}"), file.path(tables_dir, "het_composition.tex"))

message("wrote tables/het_*.tex, het_composition.tex, figures/het_summary_*.pdf")


# --------------------------------------------------
# Where the pooled response comes from: settings
# --------------------------------------------------

# The runs by group and leaving one country out (03_regs.R --groups, --drop)
tests_dir <- file.path(pooled_dir, "tests")

# Colours of the 2 products, period labels, and the figure theme
col_era5 <- "#6A3D9A"
col_chirps <- "#2E8B57"
period_names <- c(t = "rain at t", `t+1` = "placebo (t+1)")
theme_doc <- theme_minimal(base_size = 8) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), axis.text = element_text(color = ink),
        strip.text = element_text(face = "bold"))


# --------------------
# Reading the runs
# --------------------

# One row per run x age group x group x day size x period, with the run's product and FE read from its file name
read_run <- function(file) {
  name <- sub("\\.csv$", "", basename(file))
  read_csv(file, show_col_types = FALSE, col_types = cols(agegroup = col_character(), group = col_character(),
                                                          window = col_character(), .default = col_guess())) %>%
    mutate(fe = ifelse(grepl("_saturated", name), "saturated", "main"),
           product = factor(ifelse(grepl("_chirps(_|$)", name), "CHIRPS", "ERA5-Land"), levels = c("ERA5-Land", "CHIRPS")),
           age = factor(ages[agegroup], levels = ages))
}

# The runs on the CHIRPS sample only, so both products cover the same rows
sample_files <- function(pattern) list.files(tests_dir, pattern = pattern, full.names = TRUE) %>%
  grep("_(chirpsample|chirps)_", ., value = TRUE)


# -------------------------------------
# By group: forest plots and tables
# -------------------------------------

# One figure and one table per grouping: 
#   - country
#   - Colombia + Peru + Ecuador vs the rest
#   - ERA5-Land / CHIRPS ratio of annual precip

for (by in c("country", "andes", "ratio")) {
  files <- sample_files(paste0("_by", by, "\\.csv$"))
  if (length(files) == 0) next
  
  # Effect and placebo at 200 mm, one column per FE x period
  d <- bind_rows(lapply(files, read_run)) %>% filter(day_mm == 200, window %in% c("t", "t+1")) %>%
    mutate(col = factor(paste0(fe_names[fe], ", ", period_names[window]),
                        levels = c("main FE, rain at t", "main FE, placebo (t+1)", "saturated FE, rain at t", "saturated FE, placebo (t+1)")))
  
  # Group order: the number in front of the ratio groups, then dropped from  the labels (
  # alphabetical order would scramble them)
  levels_in_order <- sort(unique(d$group))
  d <- mutate(d, group = factor(sub("^[0-9]_", "", group), levels = sub("^[0-9]_", "", levels_in_order)))
  
  # By country: only the countries with most of the heavy days
  if (by == "country") d <- filter(d, group %in% c("PHL", "COL", "CRI", "MEX", "BRA", "ECU"))
  
  # Estimates with 95% CIs, both products side by side
  p <- ggplot(d, aes(x = est, y = group, color = product)) +
    geom_vline(xintercept = 0, color = ink, linewidth = 0.3) +
    geom_errorbarh(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), height = 0, linewidth = 0.5,
                   position = position_dodge(width = 0.6)) +
    geom_point(size = 1.4, position = position_dodge(width = 0.6)) +
    scale_color_manual(values = c(col_era5, col_chirps), name = NULL) +
    scale_y_discrete(limits = rev) +
    facet_grid(age ~ col, scales = "free_x") +
    labs(x = "% change in annual deaths from one 200 mm day vs a 0 mm day", y = NULL) + theme_doc
  ggsave(file.path(figures_dir, paste0("tests_by_", by, ".pdf")), p, width = 8, height = if (by == "country") 8 else 4.5)

  # Table: rows = group x age, columns = product x FE, each t and placebo
  cols4 <- expand.grid(fe = c("main", "saturated"), product = c("ERA5-Land", "CHIRPS"), stringsAsFactors = FALSE)
  lines <- c()
  for (g in levels(d$group)) for (a in names(ages)) {
    r <- bind_rows(lapply(seq_len(nrow(cols4)), function(k) bind_rows(lapply(c("t", "t+1"), function(w) {
      x <- filter(d, group == g, agegroup == a, fe == cols4$fe[k], product == cols4$product[k], window == w)
      if (nrow(x) == 1) select(x, est, se) else tibble(est = NA_real_, se = NA_real_)
    }))))
    lines <- c(lines, est_se_rows(paste0(if (a == "1") gsub("_", " + ", g) else "", " & ", ages[[a]]), 2, r$est, r$se))
    if (a == "3" && g != tail(levels(d$group), 1)) lines <- c(lines, "\\midrule")
  }
  writeLines(lines, file.path(tables_dir, paste0("tests_by_", by, ".tex")))
}


# -------------------------
# Leave one country out
# -------------------------

# Main FE, each big country dropped in turn, next to the same reg with nothing dropped
drops <- sample_files("_no[A-Z]{3}\\.csv$")
base <- file.path(pooled_dir, paste0("pooled_new_main_", c("chirpsample", "chirps"), ".csv"))
d <- bind_rows(lapply(drops, function(f) read_run(f) %>% mutate(dropped = sub(".*_no([A-Z]{3})\\.csv$", "\\1", f))),
               lapply(base, function(f) read_run(f) %>% mutate(dropped = "none"))) %>%
  filter(fe == "main", day_mm == 200, window %in% c("t", "t+1")) %>%
  mutate(dropped = factor(dropped, levels = c("none", sort(setdiff(unique(dropped), "none")))),
         col = factor(period_names[window], levels = period_names))
p <- ggplot(d, aes(x = est, y = dropped, color = product)) +
  geom_vline(xintercept = 0, color = ink, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), height = 0, linewidth = 0.5,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 1.4, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c(col_era5, col_chirps), name = NULL) +
  scale_y_discrete(limits = rev) +
  facet_grid(age ~ col, scales = "free_x") +
  labs(x = "% change in annual deaths from one 200 mm day, main FE", y = "country left out") + theme_doc
ggsave(file.path(figures_dir, "tests_drop_country.pdf"), p, width = 6, height = 7)


# ---------------------------------------------------
# The pooled response at t and t+1, both products
# ---------------------------------------------------

# Rows: age x day size, columns: product x FE, each t and placebo, on the
# CHIRPS sample so both products cover the same rows. Estimates with stars,
# no SEs, to read the pattern at a glance
runs4 <- tibble(product = c("ERA5-Land", "ERA5-Land", "CHIRPS", "CHIRPS"), fe = c("main", "saturated", "main", "saturated"),
                file = file.path(pooled_dir, paste0("pooled_new_", c("main", "saturated", "main", "saturated"), "_",
                                                    c("chirpsample", "chirpsample", "chirps", "chirps"), ".csv")))
d <- bind_rows(lapply(seq_len(nrow(runs4)), function(k) read_run(runs4$file[k]) %>% mutate(product = runs4$product[k], fe = runs4$fe[k]))) %>%
  filter(window %in% c("t", "t+1"), day_mm %in% c(100, 150, 200, 250))

# Stars: * p < 0.10, ** p < 0.05, *** p < 0.01
stars <- function(p) ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.1, "^{*}", "")))

# One row per age group x day size
lines <- c()
for (a in names(ages)) for (x in c(100, 150, 200, 250)) {
  cells <- sapply(seq_len(nrow(runs4)), function(k) paste(sapply(c("t", "t+1"), function(w) {
    r <- filter(d, agegroup == a, day_mm == x, product == runs4$product[k], fe == runs4$fe[k], window == w)
    sprintf("$%+.2f%s$", r$est, stars(r$p))
  }), collapse = " & "))
  lines <- c(lines, paste0(if (x == 100) ages[[a]] else "", " & ", x, " & ", paste(cells, collapse = " & "), " \\\\"))
  if (x == 250 && a != "3") lines <- c(lines, "\\addlinespace")
}
writeLines(lines, file.path(tables_dir, "pooled_t_t1_both_products.tex"))

message("wrote figures/tests_*.pdf and tables/tests_*.tex in ", results_dir)
