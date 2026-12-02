#!/bin/bash
#SBATCH --job-name=vi_drought_53_weights
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=0-2
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 5: index weights from the data (CES grid + ridge to equal weights), one task per age group.
# Submit from the repo root: sbatch 2_analysis/index/slurm/53_weights.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/55_weights.R --task=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
