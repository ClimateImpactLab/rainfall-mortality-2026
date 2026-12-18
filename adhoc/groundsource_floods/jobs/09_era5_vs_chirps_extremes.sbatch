#!/bin/bash
#SBATCH --job-name=gs_09_e5_ch
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:25:00
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%j.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%j.err

set -euo pipefail

RSCRIPT=${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}
MODE=${1:---mode=all}

echo "node: $(hostname)  start: $(date)  mode: ${MODE}"
"$RSCRIPT" adhoc/groundsource_floods/09_era5_vs_chirps_extremes.R "${MODE}"
echo "end: $(date)"
