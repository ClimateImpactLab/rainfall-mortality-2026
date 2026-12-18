#!/bin/bash
#SBATCH --job-name=gs_02_panels
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --array=0-20
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%A_%a.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%A_%a.err

set -euo pipefail

PYTHON=${PYTHON:-/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python}
echo "node: $(hostname)  task: ${SLURM_ARRAY_TASK_ID}  start: $(date)"
"$PYTHON" adhoc/groundsource_floods/02_build_flood_rainfall_panels.py --task "${SLURM_ARRAY_TASK_ID}"
echo "end: $(date)"
