#!/bin/bash
#SBATCH --job-name=rain_het_build
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --output=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_build_%A_%a.out
#SBATCH --error=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_build_%A_%a.err
#SBATCH --time=06:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=1

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------------
# The het panel (01_build_panel.R), from this folder (see the README):
#   1. sbatch --array=1-20 --mem=8G run_build.sbatch
#        heavy days of both products, one country per task
#   2. sbatch --dependency=afterok:<job of step 1> run_build.sbatch --daily=yes
#        puts the countries together and builds the het panel
# ---------------------------------------------------------------------------------

# R from the project env (has fixest and the other packages)
RSCRIPT=/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript
# Run from the script folder, since the R scripts read paths.R from there
cd "/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/2_analysis/extreme_precip/global_annual"

# Array task: one country of part 2. Otherwise the whole script, with the
# options passed after the file name
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  "$RSCRIPT" 01_build_panel.R --daily_country=$SLURM_ARRAY_TASK_ID
else
  "$RSCRIPT" 01_build_panel.R "$@"
fi
