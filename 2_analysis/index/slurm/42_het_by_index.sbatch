#!/bin/bash
#SBATCH --job-name=vi_drought_42_het_by_index
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=11G
#SBATCH --time=00:30:00
#SBATCH --array=0-29%6
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 4b: treatment x index rank (5 indices x 2 cuts x specs; array size: run_all.sh, default = drought). Needs 41_build_indices.
# Submit from the repo root: sbatch 2_analysis/index/slurm/42_het_by_index.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/31_het_by_rank.R --set=index --task=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
