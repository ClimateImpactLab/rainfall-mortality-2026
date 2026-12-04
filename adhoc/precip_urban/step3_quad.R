#========================================================================================#
#' Ad hoc: step 3 (2_analysis/index/R/31_het_by_rank.R, one variable at a time) with the quadratic
#' rain polynomial instead of the cubic. Runs 31_het_by_rank.R's own code with TREAT =
#' prcp_poly_1:2 and SUMMARIES = X^(1:2), output redirected to SCRATCH/step3_quad/ (the
#' pipeline's results are untouched). Same tasks and arguments as 31 (--task=0..31).
#' Run: RSCRIPT=... sbatch adhoc/precip_urban/step3_quad.sbatch
#========================================================================================#

source("2_analysis/index/R/_common.R")
stopifnot(HAZARD == "precip")
TREAT <- paste0("prcp_poly_", 1:2)
SUMMARIES <- setNames(lapply(X_REF, \(x) x^(1:2)), paste0("x", X_REF))

code <- readLines("2_analysis/index/R/31_het_by_rank.R")
code <- code[!grepl('^source\\("2_analysis/index/R/_common.R"\\)', code)]
out_line <- grep('^OUT <- file.path\\(SCRATCH, if \\(SET == "vars"\\) "step3" else "step4"\\)', code)
stopifnot(length(out_line) == 1)
code[out_line] <- 'OUT <- file.path(SCRATCH, "step3_quad"); stopifnot(SET == "vars")'
eval(parse(text = code))
