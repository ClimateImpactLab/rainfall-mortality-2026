#!/bin/bash
#SBATCH --job-name=rain_checks
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --output=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_checks_%A_%a.out
#SBATCH --error=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_checks_%A_%a.err
#SBATCH --time=01:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# The checks that run through Slurm, the first argument says which one.
# From the global_annual folder:
#   sbatch --array=1-20 checks/run_checks.sbatch agreement             (01)
#   sbatch --array=1-20 checks/run_checks.sbatch distribution          (02)
#   sbatch --array=1-2000 checks/run_checks.sbatch randomization       (04)
#   sbatch --mem=24G checks/run_checks.sbatch drift [--terc_var=...]   (05)
# Then the combine steps, on a compute node:
#   Rscript checks/02_daily_distribution.R --combine=yes
#   Rscript checks/04_randomization.R --part=combine
# ---------------------------------------------------------------------------

# R from the project env
RSCRIPT=/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript

# Run from the folder the job was submitted from (global_annual), where the scripts read paths.R and reg_functions.R
cd "$SLURM_SUBMIT_DIR"

case "$1" in
  # One country per task, 20 countries with both products
  agreement) "$RSCRIPT" checks/01_agreement_windows.R --task=$SLURM_ARRAY_TASK_ID ;;
  distribution) "$RSCRIPT" checks/02_daily_distribution.R --task=$SLURM_ARRAY_TASK_ID ;;

  # One draw per task, 500 draws of each:
  #  - tasks 1-500: ADM1 blocks, main FE
  #  - 501-1000: ADM1 blocks, saturated FE
  #  - 1001-1500: country blocks, main FE
  #  - 1501-2000: country blocks, saturated FE
  randomization)
    i=$(( SLURM_ARRAY_TASK_ID - 1 ))
    levels=(adm1 adm1 country country)
    fes=(main saturated main saturated)
    "$RSCRIPT" checks/04_randomization.R --part=draw --level=${levels[$(( i / 500 ))]} --fe=${fes[$(( i / 500 ))]} --seed=$(( i % 500 + 1 )) ;;

  # One job, no array
  drift) "$RSCRIPT" checks/05_drift_checks.R "${@:2}" ;;
esac
