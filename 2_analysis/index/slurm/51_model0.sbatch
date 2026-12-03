#!/bin/bash
#SBATCH --job-name=vi_drought_51_model0
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# Step 5, model 0: OLS with additive interactions on the 5 concepts, full sample (~2 min, ~5 GB).
# Submit from the repo root: sbatch 2_analysis/index/slurm/51_model0.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/51_model0.R
echo "end: $(date)"
