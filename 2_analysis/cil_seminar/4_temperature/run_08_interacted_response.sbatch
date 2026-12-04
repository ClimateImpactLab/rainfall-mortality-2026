#!/bin/bash
#SBATCH --job-name=temp_het
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --array=0-20%8
#SBATCH --output=/project/cil/gcp/estimation/rainfall-mortality/logs/temperature/temp_het_%A_%a.log

# Stop at the first error
set -euo pipefail

# ---------------------------------------------------------------------------
# Heterogeneity by income and climate (08_interacted_response.R): tasks 0-1
# the interacted model (Carleton sample, full panel), 2-19 the tercile cells,
# 20 Colombia alone. Options are passed on (for ex --model=poisson).
# Submit from this folder: sbatch run_08_interacted_response.sbatch
# Then: Rscript 10_plot_interacted.R
# ---------------------------------------------------------------------------

export LD_LIBRARY_PATH=/software/R-4.4.1-el8-x86_64/lib64/R/lib:${LD_LIBRARY_PATH:-}
cd "$SLURM_SUBMIT_DIR"
/home/tbearpark/envs/vi-drought/bin/Rscript 08_interacted_response.R "$@"
