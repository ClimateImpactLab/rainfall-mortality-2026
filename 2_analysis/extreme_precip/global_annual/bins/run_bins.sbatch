#!/bin/bash
#SBATCH --job-name=rain_het_regs
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --output=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_binsreg_%A_%a.out
#SBATCH --error=/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/logs/extreme_precip_binsreg_%A_%a.err
#SBATCH --time=06:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-17

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Bin regs (bins/02_bins_regs.R), one array task per reg, 18 regs.
# Needs the day counts from bins/01_build_rain_bins.R.
# From the global_annual folder, one up: sbatch bins/run_bins.sbatch
# ---------------------------------------------------------------------------

# R from the project env (has fixest and the other packages)
RSCRIPT=/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript
# Run from the global_annual folder, where paths.R and reg_functions.R are
cd "/project/cil/home_dirs/mdefranciosi/repos/rainfall-mortality-2026/2_analysis/extreme_precip/global_annual"

# The 18 regs: 3 kinds of day counts (bins by tercile, relative days, bins
# pooled over all places) x 3 precip versions (ERA5-Land full panel,
# ERA5-Land on the CHIRPS sample, CHIRPS) x 2 FE sets.
# Tasks 0-5: bins by tercile, 6-11: relative, 12-17: bins pooled
JOBS=()
for days in bins relative bins_pooled; do
  for rain in "--product=era5land" "--sample=chirps" "--product=chirps"; do
    for fe in main saturated; do
      JOBS+=("bins/02_bins_regs.R --days=$days $rain --fe=$fe")
    done
  done
done

# Array task i runs JOBS[i]
JOB=${JOBS[$SLURM_ARRAY_TASK_ID]}
echo "task $SLURM_ARRAY_TASK_ID of ${#JOBS[@]}: $JOB"
"$RSCRIPT" $JOB
