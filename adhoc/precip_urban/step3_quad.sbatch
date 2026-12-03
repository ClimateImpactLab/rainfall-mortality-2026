#!/bin/bash
#SBATCH --job-name=vi_precip_step3_quad
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=11G
#SBATCH --time=00:30:00
#SBATCH --array=0-31%8
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Ad hoc: step 3 with the quadratic rain polynomial (adhoc/precip_urban/step3_quad.R).
# Submit from the repo root: RSCRIPT=... sbatch adhoc/precip_urban/step3_quad.sbatch
set -e
export VI_HAZARD=precip
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" adhoc/precip_urban/step3_quad.R --set=vars --task=$SLURM_ARRAY_TASK_ID
echo "end: $(date)"
