#!/bin/bash
#SBATCH --job-name=gs_03_analyze
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=00:25:00
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%j.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%j.err

set -euo pipefail

RSCRIPT=${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}
PROC_DIR=${GROUNDSOURCE_PROC_DIR:-/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed}
echo "node: $(hostname)  start: $(date)"
n_mon=$(ls -1 "${PROC_DIR}/monthly_by_country/"*_monthly_panel.parquet 2>/dev/null | wc -l)
if [[ "$n_mon" -ne 21 ]]; then
    echo "ERROR: expected 21 monthly country panels, found ${n_mon}" >&2
    exit 2
fi
"$RSCRIPT" adhoc/groundsource_floods/03_analyze_rainfall_floods.R
echo "end: $(date)"
