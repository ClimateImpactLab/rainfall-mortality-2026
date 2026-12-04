#!/bin/bash
#SBATCH --job-name=rain_het_regs
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --output=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_regs_%A_%a.out
#SBATCH --error=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_regs_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-34

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------------
# The regs of 03_regs.R, one array task per run, 35 runs
# Needs the panel from 01_build_panel.R and, for the subsample runs, the
# profiles from 02_select_subsample.R (see the README)
# ---------------------------------------------------------------------------------

# R from the project env (has fixest and the other packages)
RSCRIPT="/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript"
# Run from the script folder, since the R scripts read paths.R from there
cd "/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/2_analysis/extreme_precip/global_annual"

# The 35 runs, one option string each
# Array task i runs 03_regs.R with JOBS[i]
JOBS=(
  # 0-5: pooled: ERA5-Land full panel, ERA5-Land on the CHIRPS sample, CHIRPS,
  # both FE sets
  "--groups=pooled --product=era5land --fe=main"
  "--groups=pooled --product=era5land --fe=saturated"
  "--groups=pooled --sample=chirps --fe=main"
  "--groups=pooled --sample=chirps --fe=saturated"
  "--groups=pooled --product=chirps --fe=main"
  "--groups=pooled --product=chirps --fe=saturated"

  # 6-7: pooled: precip at t only, on the rows of the regs with t+1 (7 is the
  # version on the slides)
  "--groups=pooled --fe=main --leads=0 --same_sample=yes"
  "--groups=pooled --fe=saturated --leads=0 --same_sample=yes"

  # 8-19: terciles: the same 3 precip versions x 2 FE sets, without and with
  # admin-unit trends
  "--groups=terciles --product=era5land --fe=main --trends=no"
  "--groups=terciles --product=era5land --fe=main --trends=yes"
  "--groups=terciles --product=era5land --fe=saturated --trends=no"
  "--groups=terciles --product=era5land --fe=saturated --trends=yes"
  "--groups=terciles --sample=chirps --fe=main --trends=no"
  "--groups=terciles --sample=chirps --fe=main --trends=yes"
  "--groups=terciles --sample=chirps --fe=saturated --trends=no"
  "--groups=terciles --sample=chirps --fe=saturated --trends=yes"
  "--groups=terciles --product=chirps --fe=main --trends=no"
  "--groups=terciles --product=chirps --fe=main --trends=yes"
  "--groups=terciles --product=chirps --fe=saturated --trends=no"
  "--groups=terciles --product=chirps --fe=saturated --trends=yes"

  # 20: terciles: precip at t only, saturated FE (the version on the slides)
  "--groups=terciles --fe=saturated --leads=0 --same_sample=yes"

  # 21-22: terciles: precip at t-1, t and t+1 in one reg, main FE, without and
  # with admin-unit trends
  "--groups=terciles --fe=main --lags=1 --trends=no"
  "--groups=terciles --fe=main --lags=1 --trends=yes"

  # 23-34: subsample: profiles 2, 12 (Wet Urban Poor) and 16, each as 4 runs:
  #  - precip at t only, with saturated and with main FE
  #  - with t+1 (placebo)
  #  - precip at t only with admin-unit trends
  "--groups=subsample --version=own_income --profile=2 --fe=saturated --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=2 --fe=main --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=2 --fe=saturated"
  "--groups=subsample --version=own_income --profile=2 --fe=saturated --trends=yes --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=12 --fe=saturated --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=12 --fe=main --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=12 --fe=saturated"
  "--groups=subsample --version=own_income --profile=12 --fe=saturated --trends=yes --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=16 --fe=saturated --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=16 --fe=main --leads=0 --same_sample=yes"
  "--groups=subsample --version=own_income --profile=16 --fe=saturated"
  "--groups=subsample --version=own_income --profile=16 --fe=saturated --trends=yes --leads=0 --same_sample=yes"
)

# This task's run: the script with its option string
# Options given after the job file name are added to every task, for ex
# sbatch --array=0 run_regs.sbatch --vars=urban_share
"${RSCRIPT}" 03_regs.R ${JOBS[$SLURM_ARRAY_TASK_ID]} "$@"
