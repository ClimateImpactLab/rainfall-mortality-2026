#========================================================================================#
#' Ad hoc: Model 0 (2_analysis/index/R/51_model0.R) with the quadratic rain polynomial instead
#' of the cubic. Runs 51_model0.R's own code with TREAT = prcp_poly_1:2, SUMMARIES = X^(1:2), and
#' the output redirected to SCRATCH/step5/ols_quad/full.csv (the pipeline's results are untouched).
#' Run: VI_HAZARD=precip sbatch adhoc/precip_urban/model0_quad.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
stopifnot(HAZARD == "precip")
TREAT <- paste0("prcp_poly_", 1:2)
SUMMARIES <- setNames(lapply(X_REF, \(x) x^(1:2)), paste0("x", X_REF))

code <- readLines("2_analysis/index/R/51_model0.R")
code <- code[!grepl('^source\\("2_analysis/index/R/_common.R"\\)', code)]
out_line <- grep('^OUT <- file.path\\(SCRATCH, "step5", "ols"\\)', code)
stopifnot(length(out_line) == 1)
code[out_line] <- 'OUT <- file.path(SCRATCH, "step5", "ols_quad")'
eval(parse(text = code))
