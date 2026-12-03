#!/bin/bash
# Submit the whole drought vulnerability index pipeline to Slurm, in order (dependencies handled).
# Run from the repo root, with an R environment that has the packages listed in README.md:
#   export RSCRIPT=/path/to/env/bin/Rscript      # or activate the env so `Rscript` is on PATH
#   bash 2_analysis/index/slurm/run_all.sh
# Results go to $VI_SCRATCH (default /scratch/midway3/$USER/vulnerability_index/drought), figures and
# tables to output/figures/drought_vi/; then compile 2_analysis/index/drought_vulnerability_index.tex.
set -euo pipefail
[ -f 2_analysis/index/R/_common.R ] || { echo "run from the repo root"; exit 1; }
mkdir -p "/scratch/midway3/$USER/logs"
D=2_analysis/index/slurm
sub() { sbatch --parsable "$@"; }

units=$(sub $D/0_unit_cross_section.sbatch)
step1=$(sub --dependency=afterok:$units $D/1_variables_and_indices.sbatch)
step2=$(sub $D/2_pooled_response.sbatch)
step3=$(sub --dependency=afterok:$units $D/3_het_one_variable.sbatch)
idx=$(sub --dependency=afterok:$units $D/41_build_indices.sbatch)
step4=$(sub --dependency=afterok:$idx $D/42_het_by_index.sbatch)
fit=$(sub --dependency=afterok:$idx $D/43_fit_compare.sbatch)
m0=$(sub --dependency=afterok:$idx $D/51_model0.sbatch)
cv=$(sub --dependency=afterok:$idx $D/52_cv_concepts.sbatch)
wts=$(sub --dependency=afterok:$idx $D/53_weights.sbatch)
lasso=$(sub --dependency=afterok:$idx $D/54_lasso.sbatch)
figs=$(sub --dependency=afterok:$step1:$step2:$step3:$step4:$fit:$m0:$cv:$wts:$lasso $D/9_figures.sbatch)
echo "submitted; figures job $figs runs when everything else has finished"
