#!/bin/bash
#SBATCH --job-name=r_job
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --array=0-19
#SBATCH --output=/scratch/midway3/mdefranciosi/tmp/slidetest/precip_desc_%a.log

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Rainfall per admin unit (02_build_admin_rainfall.R),
# ERA5-Land and CHIRPS, 1981-2010, one country per array task.
# 24G: enough for the largest country (Brazil, 5,474 admin units)
# Then: Rscript 03_plot_precip_descriptives.R
# ---------------------------------------------------------------------------

# The 20 countries, one per task
COUNTRIES=(ARG AUS BRA_STABLE BWA CHL CHN COL CPV CRI ECU EU FRA IND JPN KOR MEX PER PHL THA USA)
# Run from the script folder, the output path in 02 is relative to it
cd /project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/2_analysis/cil_seminar/1_descriptives
/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript 02_build_admin_rainfall.R ${COUNTRIES[$SLURM_ARRAY_TASK_ID]}
