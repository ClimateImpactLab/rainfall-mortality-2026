#!/bin/bash
#SBATCH --job-name=vi_drought_step1
#SBATCH --account=cil
#SBATCH --partition=caslake
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/midway3/tbearpark/logs/%x-%j.out

# Step 1 of the drought vulnerability index: variable maps and correlations,
# then the candidate indices. Needs units.rds from 00_unit_cross_section.R.
# Submit from anywhere: sbatch 2_analysis/index/01_step1.sbatch

set -e
RSCRIPT="${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}"
DIR=/project/cil/home_dirs/tbearpark/rainfall/rainfall-mortality-2026/2_analysis/index

echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" "$DIR/01_describe_variables.R"
"$RSCRIPT" "$DIR/02_candidate_indices.R"
echo "end: $(date)"
