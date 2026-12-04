#!/bin/bash
#SBATCH --job-name=rain_checks
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --output=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_bins_%A_%a.out
#SBATCH --error=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_bins_%A_%a.err
#SBATCH --time=03:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Day counts per bin (bins/01_build_rain_bins.R), one country per array task,
# 20 countries with both products. From the global_annual folder, one up:
#   sbatch --array=1-20 bins/run_rain_bins.sbatch
# then, on a compute node: Rscript bins/01_build_rain_bins.R --combine=yes
# ---------------------------------------------------------------------------

# Run from the global_annual folder, where paths.R and reg_functions.R are
cd "/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/2_analysis/extreme_precip/global_annual"

# R from the project env, one country per task
/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript bins/01_build_rain_bins.R --task=$SLURM_ARRAY_TASK_ID
