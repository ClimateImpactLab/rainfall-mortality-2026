#!/bin/bash
#SBATCH --job-name=vi_drought_0_units
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# Step 0: collapse the drought reg panel to one row per admin unit (heterogeneity variables).
# Submit from the repo root: sbatch 2_analysis/index/slurm/0_unit_cross_section.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/01_unit_cross_section.R
echo "end: $(date)"
