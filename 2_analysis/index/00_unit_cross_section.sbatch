#!/bin/bash
#SBATCH --job-name=vi_drought_units
#SBATCH --account=cil
#SBATCH --partition=caslake
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/tbearpark/logs/%x-%j.out

# Collapse the drought reg panel to one row per admin unit (heterogeneity variables).
# Submit from anywhere: sbatch 2_analysis/index/00_unit_cross_section.sbatch

RSCRIPT="${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}"
REPO=/project/cil/home_dirs/tbearpark/rainfall/rainfall-mortality-2026

echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" "$REPO/2_analysis/index/00_unit_cross_section.R"
echo "end: $(date)"
