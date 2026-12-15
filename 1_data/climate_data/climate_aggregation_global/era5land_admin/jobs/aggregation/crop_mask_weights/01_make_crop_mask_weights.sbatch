#!/bin/bash
#SBATCH --job-name=era5_crop_wt
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# ======================================================================
# Crop mask: rainfed crop hectares per admin unit and grid cell from MIRCA2000,
# for one country.
#
# Needs only the weights from 01_make_weights.py and one ERA5-Land file for
# the grid, no climate series, so it can run at any time.
# ======================================================================

set -euo pipefail

# ----------------------
# Paths and sbatch inputs
# ----------------------

# Root is the folder where sbatch was submitted.
ROOT=$(cd "$SLURM_SUBMIT_DIR" && pwd)

# Python environment used for the ERA5-Land aggregation code.
PYTHON=/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python

# $1 = country code, e.g. BRA.
COUNTRY=$1

LOG_DIR="$ROOT/logs/era5land_admin/$COUNTRY/crop_mask_weights"

# -----------------------------
# Logs and environment
# -----------------------------

mkdir -p "$LOG_DIR"

exec >"$LOG_DIR/crop_wt_${SLURM_JOB_ID}.out" \
     2>"$LOG_DIR/crop_wt_${SLURM_JOB_ID}.err"

# Make local imports work for common.py and settings.py.
cd "$ROOT/era5land_admin"
export PYTHONPATH="$PWD:${PYTHONPATH:-}"

# -----------------------------
# Run
# -----------------------------

# Print start/end times in the log so the runtime is easy to check.
echo "country=$COUNTRY start=$(date --iso-8601=seconds)"
"$PYTHON" aggregation_scripts/crop_mask_weights/01_make_crop_mask_weights.py --country "$COUNTRY"
echo "end=$(date --iso-8601=seconds)"
