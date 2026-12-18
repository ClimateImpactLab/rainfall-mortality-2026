#!/bin/bash
#SBATCH --job-name=gs_06_deck
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5000M
#SBATCH --time=00:10:00
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%j.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%j.err

set -euo pipefail

RSCRIPT=${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}
export PATH="/software/texlive-2023/bin/x86_64-linux:${PATH}"

echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" adhoc/groundsource_floods/06_build_deck_assets.R

cd output/slides
pdflatex -interaction=nonstopmode -halt-on-error groundsource_flood_validation.tex
pdflatex -interaction=nonstopmode -halt-on-error groundsource_flood_validation.tex
echo "=== Checking TeX log for Overfull/Undefined warnings ==="
grep -iE "overfull|undefined|warning.*reference" groundsource_flood_validation.log || echo "CLEAN: Zero overfull/undefined warnings!"
rm -f groundsource_flood_validation.aux groundsource_flood_validation.log \
      groundsource_flood_validation.nav groundsource_flood_validation.out \
      groundsource_flood_validation.snm groundsource_flood_validation.toc
ls -lh groundsource_flood_validation.pdf
echo "end: $(date)"
