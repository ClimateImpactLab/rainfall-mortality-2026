# ============================================================================
# checks/03_cross_product_agreement.R
#
# Do ERA5-Land and CHIRPS agree on the rainfall variation the regression uses?
# For each rainfall term, the correlation between the 2 products' versions
# after taking out the same FE from both.
#
# What the 2 products share is mostly true rainfall. If the correlation falls
# as the FE get tighter, what they leave is more and more measurement error.
# Their errors are partly correlated (both use rain gauges in places), so the
# correlation is an upper bound on the share of true rainfall.
#
# Terms, per admin unit-year: the 3 terms of the rainfall cubic and the number
# of 100+ and 200+ mm days.
# FE: none, admin unit, main (+ country x year), saturated (+ ADM1 x year).
# Pearson, and rank (Spearman) since the cubic terms rest on a few huge days.
#
# Output: checks/cross_product.csv and 2 tables in tables/
# (output/data/extreme_precip/global-annual/)
#
# Run from the global_annual folder, on a compute node:
#   Rscript checks/03_cross_product_agreement.R
# ============================================================================

# -----------------------------
# Packages
# -----------------------------

library(dplyr)
library(fixest)

# --------------
# Paths
# --------------

# need:  het_panel_file, tables_dir, results_dir from path script
source("paths.R")


# -----------------
# Sample
# ----------------

# One row per admin unit-year with both products, and the country x year and ADM1 x year ids of the FE
d <- readRDS(het_panel_file) %>%
  distinct(admin_code, iso, fe_adm1, year, prcp_poly_1, prcp_poly_2, prcp_poly_3,
           prcp_poly_1_CHIRPS, prcp_poly_2_CHIRPS, prcp_poly_3_CHIRPS,
           era5_days100, era5_days200, chirps_days100, chirps_days200) %>%
  filter(if_all(everything(), ~ !is.na(.x))) %>%
  mutate(country_year = paste(iso, year), adm1_year = paste(fe_adm1, year))
message(nrow(d), " admin unit-years")

# The 3 FE sets, each with the ones before it
fe <- list(unit = d["admin_code"], main = d[c("admin_code", "country_year")],
           saturated = d[c("admin_code", "country_year", "adm1_year")])



# -----------------------------
# Correlations
# -----------------------------

# Correlation between the 2 products' versions of a term, raw and after
# taking out each FE set from both, method "pearson" or "spearman"
agreement <- function(era5, chirps, method) {
  raw <- cor(d[[era5]], d[[chirps]], method = method)
  after <- sapply(names(fe), function(k) {
    m <- demean(as.matrix(d[c(era5, chirps)]), f = fe[[k]])
    cor(m[, 1], m[, 2], method = method)
  })
  c(none = raw, after)
}

# The terms: label in the table, ERA5-Land version, CHIRPS version
terms <- list(
  c("$\\Sigma\\,\\mathrm{Precip}$", "prcp_poly_1", "prcp_poly_1_CHIRPS"),
  c("$\\Sigma\\,\\mathrm{Precip}^2$", "prcp_poly_2", "prcp_poly_2_CHIRPS"),
  c("$\\Sigma\\,\\mathrm{Precip}^3$", "prcp_poly_3", "prcp_poly_3_CHIRPS"),
  c("100+ mm days", "era5_days100", "chirps_days100"),
  c("200+ mm days", "era5_days200", "chirps_days200")
)


# -----------------------------
# Tables
# -----------------------------

# One table per method, rows terms, columns FE
results <- list()
for (method in c("pearson", "spearman")) {
  out <- t(sapply(terms, function(x) agreement(x[2], x[3], method)))
  rownames(out) <- sapply(terms, `[`, 2)
  cat("\n", method, "\n")
  print(round(out, 2))
  file <- if (method == "pearson") "checks_cross_product.tex" else "checks_cross_product_rank.tex"
  writeLines(paste0(sapply(terms, `[`, 1), " & ", apply(out, 1, function(r) paste(sprintf("%.2f", r), collapse = " & ")), " \\\\"),
             file.path(tables_dir, file))
  results[[method]] <- data.frame(method, term = rownames(out), out, row.names = NULL)
}
# The numbers too, for the seminar table
# (cil_seminar/2_extreme_precip/02_table_cross_product.R)
write.csv(do.call(rbind, results), file.path(results_dir, "checks", "cross_product.csv"), row.names = FALSE)
message("wrote tables/checks_cross_product.tex and checks_cross_product_rank.tex")
