#!/bin/bash
#SBATCH --job-name=crop_calendar
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# ==========================================================================
# Crop calendar (c_m) for one country's admin units, from the crop mask
# One job per country, or an array over all countries, after the crop masks
# ==========================================================================

set -euo pipefail

# Root is the 06_crop_calendar folder, where sbatch is submitted
ROOT=$(cd "$SLURM_SUBMIT_DIR" && pwd)
PYTHON=/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python

# Country settings, admin shapefiles and the crop mask come from the climate aggregation code
# so the units match the climate data and the panel 
CLIMATE_CODE=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/1_data/climate_data/climate_aggregation_global/era5land_admin

# $1 = country code, for ex BRA
# As an array with no country, each task takes the country on its row of shapefiles_current.csv (1 = first country)
COUNTRY=${1:-$(tail -n +2 "$CLIMATE_CODE/shapefiles_current.csv" | sed -n "${SLURM_ARRAY_TASK_ID}p" | cut -d, -f1)}

LOG_DIR="$ROOT/logs/$COUNTRY"
mkdir -p "$LOG_DIR"
exec >"$LOG_DIR/crop_calendar_${SLURM_JOB_ID}.out" 2>"$LOG_DIR/crop_calendar_${SLURM_JOB_ID}.err"

export PYTHONPATH="$CLIMATE_CODE:${PYTHONPATH:-}"

# Print start/end times in the log so the runtime is easy to check
echo "country=$COUNTRY start=$(date --iso-8601=seconds)"

"$PYTHON" "$ROOT/build_crop_calendar.py" --country "$COUNTRY"

echo "end=$(date --iso-8601=seconds)"
