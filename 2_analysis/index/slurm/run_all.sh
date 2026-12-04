#!/bin/bash
# Submit the whole vulnerability index pipeline for one hazard to Slurm, in order (dependencies handled).
# Run from the repo root, with an R environment that has the packages listed in 2_analysis/index/README.md:
#   export RSCRIPT=/path/to/env/bin/Rscript      # or activate the env so `Rscript` is on PATH
#   bash 2_analysis/index/slurm/run_all.sh drought     # or: precip (default: drought)
# Results go to $VI_SCRATCH (default /scratch/midway3/$USER/vulnerability_index/<hazard>), figures and
# tables to output/figures/<hazard>_vi/; then compile 2_analysis/index/<hazard>_vulnerability_index.tex.
set -euo pipefail
[ -f 2_analysis/index/R/_common.R ] || { echo "run from the repo root"; exit 1; }
export VI_HAZARD="${1:-drought}"
[ -f "2_analysis/index/R/hazards/$VI_HAZARD.R" ] || { echo "no hazard config for $VI_HAZARD"; exit 1; }
RSCRIPT="${RSCRIPT:-Rscript}"
mkdir -p "/scratch/midway3/$USER/logs"
D=2_analysis/index/slurm
# Array sizes and step-5 memory for this hazard: N2, N3, N4, NFIT, SCALAR, MEM5
eval "$("$RSCRIPT" 2_analysis/index/R/task_counts.R)"
H="vi_${VI_HAZARD}"
sub() { sbatch --parsable "$@"; }

units=$(sub -J ${H}_0_units $D/0_unit_cross_section.sbatch)
step1=$(sub -J ${H}_1_variables --dependency=afterok:$units $D/1_variables_and_indices.sbatch)
step2=$(sub -J ${H}_2_pooled --array=0-$((N2 - 1)) $D/2_pooled_response.sbatch)
step3=$(sub -J ${H}_3_het_one_var --array=0-$((N3 - 1))%8 --dependency=afterok:$units $D/3_het_one_variable.sbatch)
idx=$(sub -J ${H}_41_indices --dependency=afterok:$units $D/41_build_indices.sbatch)
step4=$(sub -J ${H}_42_het_by_index --array=0-$((N4 - 1))%6 --dependency=afterok:$idx $D/42_het_by_index.sbatch)
fit=$(sub -J ${H}_43_fit --array=0-$((NFIT - 1))%6 --dependency=afterok:$idx $D/43_fit_compare.sbatch)
m0=$(sub -J ${H}_51_model0 --mem=$MEM5 --dependency=afterok:$idx $D/51_model0.sbatch)
cv=$(sub -J ${H}_52_cv --mem=$MEM5 --dependency=afterok:$idx $D/52_cv_concepts.sbatch)
deps="$step1:$step2:$step3:$step4:$fit:$m0:$cv"
# Weights and LASSO use drought's variables: only for a config with WEIGHTS_LASSO (drought)
if [ "$SCALAR" = 1 ]; then
  wts=$(sub -J ${H}_53_weights --dependency=afterok:$idx $D/53_weights.sbatch)
  lasso=$(sub -J ${H}_54_lasso --dependency=afterok:$idx $D/54_lasso.sbatch)
  deps="$deps:$wts:$lasso"
fi
figs=$(sub -J ${H}_9_figures --dependency=afterok:$deps $D/9_figures.sbatch)
echo "$VI_HAZARD submitted; figures job $figs runs when everything else has finished"
