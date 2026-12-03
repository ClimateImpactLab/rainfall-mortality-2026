#!/bin/bash
#SBATCH --job-name=daily_rain_extremes
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --array=0-20%6
#SBATCH --output=/scratch/midway3/%u/logs/%x-%A_%a.out

# ======================================================================
# Daily rain extremes (A: own-percentile days; B: return-level days), one
# climate folder per task (rows of era5land_admin/shapefiles_current.csv,
# without RWA). Then run 11_combine_daily_rain_extremes.sbatch.
# Submit from the repo root, with an R that has data.table:
#   RSCRIPT=/path/to/Rscript sbatch 1_data/climate_data/climate_aggregation_global/era5land_admin/jobs/panel/10_daily_rain_extremes_by_country.sbatch
# One country: add --export=ALL,COUNTRY=MEX and --array=0
# ======================================================================

set -euo pipefail
RSCRIPT="${RSCRIPT:-Rscript}"
S=1_data/climate_data/climate_aggregation_global/era5land_admin/panel/07_daily_rain_extremes.R
echo "node: $(hostname)  start: $(date)"
if [ -n "${COUNTRY:-}" ]; then
  "$RSCRIPT" $S --country=$COUNTRY
else
  "$RSCRIPT" $S --task=$SLURM_ARRAY_TASK_ID
fi
echo "end: $(date)"
