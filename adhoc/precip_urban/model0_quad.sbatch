#!/bin/bash
#SBATCH --job-name=vi_precip_model0_quad
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# Ad hoc: Model 0 with the quadratic rain polynomial (adhoc/precip_urban/model0_quad.R).
# Submit from the repo root: RSCRIPT=... sbatch adhoc/precip_urban/model0_quad.sbatch
set -e
export VI_HAZARD=precip
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" adhoc/precip_urban/model0_quad.R
echo "end: $(date)"
