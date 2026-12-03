#!/bin/bash
#SBATCH --job-name=vi_drought_52_cv
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# Step 5: choose each age's concepts by cross-validation (26 models x 5 folds x 20 repeats per age).
# Submit from the repo root: sbatch 2_analysis/index/slurm/52_cv_concepts.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/53_cv_concepts.R
echo "end: $(date)"
