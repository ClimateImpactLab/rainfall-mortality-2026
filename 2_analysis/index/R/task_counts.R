#========================================================================================#
#' Array sizes of the Slurm jobs for the hazard (VI_HAZARD), for slurm/run_all.sh.
#' Prints shell assignments: N2 (step-2 specs), N3 (step-3 tasks), N4 (step-4 tasks),
#' NFIT (fit-comparison tasks), SCALAR (1 if weights and LASSO run: one-column treatment and WEIGHTS_LASSO),
#' MEM5 (memory for steps 5.1 and the CV choice; precip has 3 treatment columns: ~7 GB measured).
#========================================================================================#
suppressMessages(source("2_analysis/index/R/_common.R"))
n_specs <- 1 + length(BIN_SPECS)
cat(sprintf("N2=%d\nN3=%d\nN4=%d\nNFIT=%d\nSCALAR=%d\nMEM5=%s\n",
            length(STEP2_SPECS), n_specs * 2 * nrow(VARS), n_specs * 2 * 5,
            1 + 2 * (length(STEP4_VARS) + 5), as.integer(length(TREAT) == 1 && isTRUE(get0("WEIGHTS_LASSO"))),
            if (length(TREAT) == 1) "6G" else "10G"))
