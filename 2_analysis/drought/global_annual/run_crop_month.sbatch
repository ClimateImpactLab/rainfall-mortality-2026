#!/bin/bash
#SBATCH --job-name=drought_global_month
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --output=/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND/drought/global_annual/logs/%x_%A_%a.out
#SBATCH --error=/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND/drought/global_annual/logs/%x_%A_%a.err
#SBATCH --time=06:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-5

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------------
# Crop-season vs off-season drought (04_drought_split_regs.R --spec=crop),
# one array task per run. The 6 runs are the 3 crop calendars, pooled and by
# tercile of rainfed cropland share
# They need the panel from 01_build_heterogeneity_panel.R and the calendar
# files of heterogeneity_data/06_crop_calendar
# ---------------------------------------------------------------------------------

# R from the project env (has fixest and the other packages)
RSCRIPT="/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript"
# Run from the script folder, since the R scripts read paths.R from there
cd "/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/2_analysis/drought/global_annual"

# The 6 runs, one option string each
JOBS=(
  # 0-2: crop season vs off-season, all rainfed crops, annual crops only
  # (no perennials), the 6 staples of the ag paper
  "--spec=crop --calendar=all"
  "--spec=crop --calendar=annual"
  "--spec=crop --calendar=staples6"

  # 3-5: the same by tercile of rainfed cropland share
  "--spec=crop --calendar=all --het=rainfed"
  "--spec=crop --calendar=annual --het=rainfed"
  "--spec=crop --calendar=staples6 --het=rainfed"
)

"${RSCRIPT}" 04_drought_split_regs.R ${JOBS[$SLURM_ARRAY_TASK_ID]} "$@"
