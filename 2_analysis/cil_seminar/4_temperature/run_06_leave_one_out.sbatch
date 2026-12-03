#!/bin/bash
#SBATCH --job-name=temp_loo
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --array=0-53%8
#SBATCH --output=/project/cil/gcp/estimation/rainfall-mortality/logs/temperature/temp_loo_%A_%a.log

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Leave one country out (06_leave_one_out.R): task 0 leaves none out, tasks
# 1-53 one country each. Submit from this folder:
#   sbatch run_06_leave_one_out.sbatch
# Then: Rscript 07_plot_leave_one_out.R
# ---------------------------------------------------------------------------

export LD_LIBRARY_PATH=/software/R-4.4.1-el8-x86_64/lib64/R/lib:${LD_LIBRARY_PATH:-}
cd "$SLURM_SUBMIT_DIR"
/home/tbearpark/envs/vi-drought/bin/Rscript 06_leave_one_out.R
