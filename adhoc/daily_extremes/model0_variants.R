#========================================================================================#
#' Ad hoc: Model 0 (2_analysis/index/R/51_model0.R) under one change at a time, for the
#' robustness figures: leave one country (or Europe) out, unweighted OLS, unit-specific trends,
#' + the annual rain total as a control. Runs 51_model0.R's own code with that change; output
#' SCRATCH/step5/ols_variants/<variant>.csv (the pipeline's results are untouched).
#' Run: VI_HAZARD=precip_rel RSCRIPT=... sbatch adhoc/daily_extremes/model0_variants.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
EUROPE <- c("AUT", "BEL", "BGR", "CHE", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "FRA", "GBR", "GRC",
            "HRV", "HUN", "IRL", "ISL", "ITA", "LIE", "LTU", "LUX", "LVA", "MKD", "MLT", "MNE", "NLD", "NOR",
            "POL", "PRT", "ROU", "SVK", "SVN", "SWE", "TUR")   # as adhoc/precip_urban/diag_urban.R
DROP <- list(drop_USA = "USA", drop_BRA = "BRA", drop_JPN = "JPN", drop_PHL = "PHL", drop_MEX = "MEX",
             drop_COL_ECU = c("COL", "ECU"), drop_THA = "THA", drop_ITA = "ITA", drop_CHN = "CHN",
             drop_EUROPE = EUROPE)
VARIANTS <- c("base", names(DROP), "ols_unw", "unit_trend", "plus_total")
args <- commandArgs(trailingOnly = TRUE)
if (any(args == "--count")) { cat(length(VARIANTS), "\n"); quit(save = "no") }
VARIANT <- VARIANTS[as.integer(sub("^--task=", "", grep("^--task=", args, value = TRUE))) + 1]
message("variant: ", VARIANT)

# The change, applied before 51_model0.R's code runs
.load_panel <- load_panel
load_panel <- function(...) {
  p <- .load_panel(...)
  if (VARIANT %in% names(DROP)) p <- filter(p, !iso %in% DROP[[VARIANT]])
  mutate(p, yr = year - 2000)
}
if (VARIANT == "unit_trend") FE_AGE <- "admin_code^agegroup[yr] + iso^year^agegroup + fe_adm1^year^agegroup"
if (VARIANT == "plus_total") LAGGED_CONTROLS <- c(LAGGED_CONTROLS, "prcp_poly_1")

code <- readLines("2_analysis/index/R/51_model0.R")
code <- code[!grepl('^source\\("2_analysis/index/R/_common.R"\\)', code)]
sub1 <- function(pattern, replacement) {
  i <- grep(pattern, code, fixed = TRUE); stopifnot(length(i) == 1)
  code[i] <<- sub(pattern, replacement, code[i], fixed = TRUE)
}
sub1('OUT <- file.path(SCRATCH, "step5", "ols")', 'OUT <- file.path(SCRATCH, "step5", "ols_variants")')
sub1('file.path(OUT, "full.csv")', 'file.path(OUT, paste0(VARIANT, ".csv"))')
if (VARIANT == "ols_unw") sub1("weights = ~population", "weights = NULL")
eval(parse(text = code))
