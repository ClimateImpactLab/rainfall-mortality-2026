#!/bin/bash
#SBATCH --job-name=vi_drought_42_het_by_index
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=11G
#SBATCH --time=00:30:00
#SBATCH --array=0-29%6
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Step 4b: drought x index rank (5 indices x 2 cuts x linear/bins5/bins10 = 30 tasks). Needs 07_step4_index.
# Submit from the repo root: sbatch 2_analysis/index/slurm/42_het_by_index.sbatch  (or run 2_analysis/index/slurm/run_all.sh)

set -e
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 2_analysis/index/R/31_het_by_rank.R --set=index --task=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
