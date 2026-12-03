#!/bin/bash
#SBATCH --job-name=vi_precip_diag_urban
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=01:30:00
#SBATCH --array=0-39%8
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# Ad hoc: the precip urban-share slope under one change at a time (adhoc/precip_urban/diag_urban.R).
# Submit from the repo root (RSCRIPT=/path/to/Rscript):
#   precip deck (every spec, urban share; the default array):
#     VI_HAZARD=precip sbatch adhoc/precip_urban/diag_urban.sbatch
#   precip_rel deck: named spec[:var] items, e.g. (see adhoc/README.md for the full lists)
#     VI_HAZARD=precip_rel SPECS=base,placebo,unit_trend_placebo:log_gdppc sbatch --array=0-2 adhoc/precip_urban/diag_urban.sbatch
set -e
export VI_HAZARD="${VI_HAZARD:-precip}"
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
if [ -n "${SPECS:-}" ]; then
  # SPECS: comma-separated spec[:var] items, one per array task
  ITEM=$(echo $SPECS | cut -d, -f$((SLURM_ARRAY_TASK_ID + 1)))
  SPEC=${ITEM%%:*}; VAR=${ITEM#*:}; [ "$VAR" = "$ITEM" ] && VAR=urban_share
  "$RSCRIPT" adhoc/precip_urban/diag_urban.R --spec=$SPEC --var=$VAR
else
  "$RSCRIPT" adhoc/precip_urban/diag_urban.R --task=$SLURM_ARRAY_TASK_ID
fi
echo "end: $(date)"
