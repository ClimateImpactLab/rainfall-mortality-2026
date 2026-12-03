#!/bin/bash
#SBATCH --job-name=vi_drought_41_indices
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# Step 4a: build the step-4 indices (indices_step4.rds, used by every later step) and their maps.
# Submit from the repo root: sbatch 2_analysis/index/slurm/41_build_indices.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/41_build_indices.R
echo "end: $(date)"
