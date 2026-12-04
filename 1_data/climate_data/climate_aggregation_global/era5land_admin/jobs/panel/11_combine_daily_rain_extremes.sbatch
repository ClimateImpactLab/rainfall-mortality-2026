#!/bin/bash
#SBATCH --job-name=daily_rain_extremes_combine
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/midway3/%u/logs/%x-%j.out

# ======================================================================
# Combine the by-country daily rain extremes, add panel admin_code, check the
# annual totals against the panel's prcp_poly_1, and write
# ERA5-LAND-GLOBAL/combined/daily_rain_extremes/.
# Submit from the repo root after 10_daily_rain_extremes_by_country.sbatch.
# ======================================================================

set -euo pipefail
RSCRIPT="${RSCRIPT:-Rscript}"
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" 1_data/climate_data/climate_aggregation_global/era5land_admin/panel/07_daily_rain_extremes.R --combine
echo "end: $(date)"
