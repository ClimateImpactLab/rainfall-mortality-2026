#!/bin/bash
#SBATCH --job-name=vi_drought_2_pooled
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --array=0-5
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 2: the pooled regression (main) and checks, one spec per task (STEP2_SPECS in the
# hazard config; VI_HAZARD, default drought; run_all.sh sets the array size).
# Submit from the repo root: sbatch 2_analysis/index/slurm/2_pooled_response.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/21_pooled_regression.R --spec-index=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
