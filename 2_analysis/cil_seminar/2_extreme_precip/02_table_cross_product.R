# ============================================================================
# 02_table_cross_product.R
#
# Do ERA5-Land and CHIRPS agree on the precip variation the regression uses?
# Slide table: the correlation between the two products' versions of each
# precip term, after taking out the same fixed effects from both (Pearson).
# The rank (Spearman) correlations tell the same story. 
#
# Input: checks/cross_product.csv in output/data/extreme_precip/global-annual
# (made by: extreme_precip/global_annual/checks/03_cross_product_agreement.R)
#
# Output: cross_product_slide.tex (see --out below)
#
# Run from this folder (it only reads a small file):
#   Rscript 02_table_cross_product.R
# ============================================================================


# ----------------------
# Paths and data
# ----------------------

# Output folder (see ../paths.R)
source("../paths.R")
OUT <- out_dir("extreme_precip")
# The extreme precip paths, read from their folder
setwd("../../extreme_precip/global_annual")
source("paths.R")   # results_dir

# Correlations by term, FE set and method
d <- read.csv(file.path(results_dir, "checks", "cross_product.csv"))


# ---------------
# The table
# ---------------

# Row labels, in the table's order
labels <- c(prcp_poly_1 = "$\\Sigma\\,\\mathrm{Precip}$", prcp_poly_2 = "$\\Sigma\\,\\mathrm{Precip}^2$",
            prcp_poly_3 = "$\\Sigma\\,\\mathrm{Precip}^3$", era5_days100 = "100+ mm days", era5_days200 = "200+ mm days")

# Columns: no FE, then admin unit, main and saturated FE
fe <- c("none", "unit", "main", "saturated")

# One row per term, Pearson correlations
cells <- function(term, method) sprintf("%.2f", unlist(d[d$term == term & d$method == method, fe]))
rows <- sapply(names(labels), function(k) paste0(labels[[k]], " & ", paste(cells(k, "pearson"), collapse = " & "), " \\\\"))

# The precip terms, a small gap, then the heavy day counts
writeLines(c("\\begin{tabular}{l rrrr}", "\\toprule",
             " & no FE & admin unit & main & saturated \\\\", "\\midrule",
             rows[1:3], "\\addlinespace", rows[4:5], "\\bottomrule", "\\end{tabular}"),
           file.path(OUT, "cross_product_slide.tex"))
message("wrote cross_product_slide.tex in ", OUT)
