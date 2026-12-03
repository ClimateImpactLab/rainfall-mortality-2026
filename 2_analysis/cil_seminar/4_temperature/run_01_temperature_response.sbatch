#!/bin/bash
#SBATCH --job-name=r_job
#SBATCH --account=cil
#SBATCH --partition=caslake
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --array=0-7
#SBATCH --output=/project/cil/gcp/estimation/rainfall-mortality/logs/temperature/temp_response_%A_%a.log

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Temperature response (01_temperature_response.R), one run per task:
# Poisson and OLS x Carleton sample and full panel x Carleton and
# saturated FE. Options are passed on (for ex --order=3).
# Submit from this folder: sbatch run_01_temperature_response.sbatch
# Then: sbatch run_02_temperature_support.sbatch
#       Rscript 03_plot_temperature_response.R
# ---------------------------------------------------------------------------

export LD_LIBRARY_PATH=/software/R-4.4.1-el8-x86_64/lib64/R/lib:${LD_LIBRARY_PATH:-}
# Run from the folder the job is submitted from (this one), in your own repo
cd "$SLURM_SUBMIT_DIR"
/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript 01_temperature_response.R "$@"
