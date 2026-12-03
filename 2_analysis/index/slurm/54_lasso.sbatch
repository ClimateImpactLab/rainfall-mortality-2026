#!/bin/bash
#SBATCH --job-name=vi_drought_54_lasso
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=0-1
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 5, model L: residualise-then-LASSO by age group. Task 0 = pairwise (20 terms), 1 = cubic (55).
# Submit from the repo root: sbatch 2_analysis/index/slurm/54_lasso.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
SPECS=(pairwise cubic)
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/57_lasso.R --spec=${SPECS[$SLURM_ARRAY_TASK_ID]}
echo "end: $(date)"
