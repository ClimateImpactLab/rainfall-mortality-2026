#!/bin/bash
#SBATCH --job-name=vi_drought_9_figures
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# All figures and tables for the deck, from the saved results (run after everything else).
# Submit from the repo root: sbatch 2_analysis/index/slurm/9_figures.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/22_pooled_figures.R
"$RSCRIPT" 2_analysis/index/R/23_climate_response_curves.R
"$RSCRIPT" 2_analysis/index/R/32_het_one_var_figures.R
"$RSCRIPT" 2_analysis/index/R/42_het_by_index_figures.R
"$RSCRIPT" 2_analysis/index/R/44_fit_figures.R
"$RSCRIPT" 2_analysis/index/R/52_model0_figures.R
"$RSCRIPT" 2_analysis/index/R/54_cv_concepts_figures.R
# weights and LASSO: only for a one-column treatment (SCALAR=1)
eval "$("$RSCRIPT" 2_analysis/index/R/task_counts.R)"
if [ "$SCALAR" = 1 ]; then
  "$RSCRIPT" 2_analysis/index/R/56_weights_figures.R
  "$RSCRIPT" 2_analysis/index/R/58_lasso_figures.R
  "$RSCRIPT" 2_analysis/index/R/59_lasso_visuals.R
fi
"$RSCRIPT" 2_analysis/index/R/61_sample_periods.R
echo "end: $(date)"
