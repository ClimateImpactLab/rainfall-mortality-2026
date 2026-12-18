#!/bin/bash
#SBATCH --job-name=gs_08a_pf_brief
#SBATCH --account=cil
#SBATCH --partition=cil
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=adhoc/groundsource_floods/logs/%x-%j.out
#SBATCH --error=adhoc/groundsource_floods/logs/%x-%j.err

set -euo pipefail

RSCRIPT=${RSCRIPT:-/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript}
export PATH="/software/texlive-2023/bin/x86_64-linux:${PATH}"

echo "node: $(hostname)  start: $(date)"
"$RSCRIPT" adhoc/groundsource_floods/08a_pluvial_fluvial_brief_assets.R

cd output/slides
pdflatex -interaction=nonstopmode -halt-on-error pluvial_vs_fluvial_groundsource.tex
pdflatex -interaction=nonstopmode -halt-on-error pluvial_vs_fluvial_groundsource.tex
echo "=== Checking TeX log for Overfull/Undefined warnings ==="
grep -iE "overfull|undefined|warning.*reference" pluvial_vs_fluvial_groundsource.log || echo "CLEAN: Zero overfull/undefined warnings!"
rm -f pluvial_vs_fluvial_groundsource.aux pluvial_vs_fluvial_groundsource.log \
      pluvial_vs_fluvial_groundsource.nav pluvial_vs_fluvial_groundsource.out \
      pluvial_vs_fluvial_groundsource.snm pluvial_vs_fluvial_groundsource.toc
ls -lh pluvial_vs_fluvial_groundsource.pdf
echo "end: $(date)"
