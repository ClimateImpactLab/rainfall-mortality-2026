#!/bin/bash
#SBATCH --job-name=vi_drought_1_variables
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# Step 1: variable maps and correlations, then the candidate indices. Needs units.rds (00).
# Submit from the repo root: sbatch 2_analysis/index/slurm/1_variables_and_indices.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/11_describe_variables.R
"$RSCRIPT" 2_analysis/index/R/12_candidate_indices.R
echo "end: $(date)"
