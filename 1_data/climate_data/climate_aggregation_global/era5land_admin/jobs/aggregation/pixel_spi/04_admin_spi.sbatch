#!/bin/bash
#SBATCH --job-name=era5_admin_spi
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# ======================================================================
# Admin SPI-1 fit on admin monthly precip averaged with one set of cell
# weights (pop or crop_rainfed), for one country.
#
# Run this after 01_cell_monthly_prcp.sbatch has finished, and for the crop
# weights after ../crop_mask_weights/01_make_crop_mask_weights.sbatch.
# ======================================================================

set -euo pipefail

# ----------------------
# Paths and sbatch inputs
# ----------------------

# Root is the folder where sbatch was submitted.
ROOT=$(cd "$SLURM_SUBMIT_DIR" && pwd)

# Python environment used for the ERA5-Land aggregation code.
PYTHON=/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python

# $1 = country code, e.g. BRA. $2 = cell weights, crop_rainfed by default.
COUNTRY=$1
WEIGHT=${2:-crop_rainfed}

LOG_DIR="$ROOT/logs/era5land_admin/$COUNTRY/pixel_spi"

# -----------------------------
# Logs and environment
# -----------------------------

mkdir -p "$LOG_DIR"

exec >"$LOG_DIR/admin_spi_${SLURM_JOB_ID}.out" \
     2>"$LOG_DIR/admin_spi_${SLURM_JOB_ID}.err"

# Make local imports work for common.py and settings.py.
cd "$ROOT/era5land_admin"
export PYTHONPATH="$PWD:${PYTHONPATH:-}"

# -----------------------------
# Run
# -----------------------------

# Print start/end times in the log so the runtime is easy to check.
echo "country=$COUNTRY weight=$WEIGHT start=$(date --iso-8601=seconds)"
"$PYTHON" aggregation_scripts/pixel_spi/04_admin_spi.py --country "$COUNTRY" --weight "$WEIGHT"
echo "end=$(date --iso-8601=seconds)"
