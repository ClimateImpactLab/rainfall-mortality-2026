#!/bin/bash
#SBATCH --job-name=vi_precip_rel_model0_variants
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --array=0-13%6
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Ad hoc: Model 0 under one change at a time (adhoc/daily_extremes/model0_variants.R).
# Submit from the repo root: VI_HAZARD=precip_rel RSCRIPT=... sbatch adhoc/daily_extremes/model0_variants.sbatch
set -e
export VI_HAZARD="${VI_HAZARD:-precip_rel}"
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" adhoc/daily_extremes/model0_variants.R --task=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
