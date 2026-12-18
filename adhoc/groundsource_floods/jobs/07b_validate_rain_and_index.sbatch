#!/bin/bash
#SBATCH --job-name=gs_07b_validate
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%j.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%j.err

set -euo pipefail

RSCRIPT=${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}
echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" adhoc/groundsource_floods/07b_validate_rain_and_index.R
echo "end: $(date)"
