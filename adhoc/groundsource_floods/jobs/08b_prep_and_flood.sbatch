#!/bin/bash
#SBATCH --job-name=gs_08b_prep
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=18G
#SBATCH --time=00:45:00
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%j.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%j.err

set -euo pipefail

RSCRIPT=${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}
MODE=${1:---mode=all}

echo "node: $(hostname)  start: $(date)  mode: ${MODE}"
"$RSCRIPT" adhoc/groundsource_floods/08b_monthly_temp_panel_floods.R "${MODE}"
echo "end: $(date)"
