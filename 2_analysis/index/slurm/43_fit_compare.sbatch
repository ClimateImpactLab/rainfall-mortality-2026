#!/bin/bash
#SBATCH --job-name=vi_drought_43_fit
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --array=0-22%6
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 4c: fit of each index / variable on a common sample (baseline + models x 2 cuts; array size: run_all.sh, default = drought).
# Submit from the repo root: sbatch 2_analysis/index/slurm/43_fit_compare.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/43_fit_compare.R --task=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
