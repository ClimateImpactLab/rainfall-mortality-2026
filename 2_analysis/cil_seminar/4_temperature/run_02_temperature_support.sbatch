#!/bin/bash
#SBATCH --job-name=r_job
#SBATCH --account=cil
#SBATCH --partition=caslake
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-20
#SBATCH --output=/project/cil/gcp/estimation/rainfall-mortality/logs/temperature/temp_support_%A_%a.log

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Temperature support (02_temperature_support.R): admin unit-days per 1 C
# bin, one country (climate folder) per task, the 21 countries of the panel
# Submit from this folder: sbatch run_02_temperature_support.sbatch
# Then: Rscript 03_plot_temperature_response.R
# ---------------------------------------------------------------------------

export LD_LIBRARY_PATH=/software/R-4.4.1-el8-x86_64/lib64/R/lib:${LD_LIBRARY_PATH:-}
# Run from the folder the job is submitted from (this one), in your own repo
cd "$SLURM_SUBMIT_DIR"
/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript 02_temperature_support.R
