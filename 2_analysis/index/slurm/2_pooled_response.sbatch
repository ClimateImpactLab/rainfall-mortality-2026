#!/bin/bash
#SBATCH --job-name=vi_drought_2_pooled
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --array=0-5
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 2: the uninteracted drought regression (main) and checks on D, one spec per task.
# Submit from the repo root: sbatch 2_analysis/index/slurm/2_pooled_response.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
SPECS=(main placebo bins dry_wsum mckee temp4)
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/21_pooled_regression.R --spec=${SPECS[$SLURM_ARRAY_TASK_ID]}
echo "end: $(date)"
