#!/bin/bash
# ==============================================================================
# submit_pipeline.sh
#
# Submit the full end-to-end Groundsource rainfall-flood validation pipeline to
# the `cil` Slurm partition (`--account=cil --partition=cil`):
#   1. 01_spatial_join.sbatch              (21-country array 0-20: spatial join)
#   2. 02_build_panels.sbatch              (21-country array 0-20: daily/monthly panels)
#   3. 07a_confirmed_monthly.sbatch        (21-country array 0-20: CHIRPS thresholds & +-1d confirmation)
#   4. 03_analyze.sbatch                   (Full Sample core daily/monthly regressions + unit crosswalk)
#   5. 05_extra_tests.sbatch               (pluvial vs. fluvial mechanisms across footprints & terrain)
#   6. 07b_validate_rain_and_index.sbatch  (CHIRPS Global Sample rain specs, confirmation & index covariates)
#   7. 08b_prep_and_flood.sbatch           (Monthly Deaths Sample collapse, Poly 3 & 26 CHIRPS functional forms)
#   8. 09_era5_vs_chirps_extremes.sbatch   (ERA5 vs. CHIRPS tail divergence & joint flood horse-races)
#   9. 08a_pluvial_fluvial_brief.sbatch    (4-slide coauthor PDF: pluvial_vs_fluvial_groundsource.pdf)
#  10. 06_build_deck.sbatch                (main validation PDF: groundsource_flood_validation.pdf)
# ==============================================================================

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$REPO_ROOT"

mkdir -p adhoc/groundsource_floods/logs

SBATCH_CIL=(sbatch --parsable --account=cil --partition=cil)

j01=$("${SBATCH_CIL[@]}" adhoc/groundsource_floods/jobs/01_spatial_join.sbatch)
echo "Submitted 01_spatial_join            : job ${j01}"

j02=$("${SBATCH_CIL[@]}" --dependency=aftercorr:"${j01}" \
    adhoc/groundsource_floods/jobs/02_build_panels.sbatch)
echo "Submitted 02_build_panels            : job ${j02} (aftercorr:${j01})"

j07a=$("${SBATCH_CIL[@]}" --dependency=aftercorr:"${j02}" \
    adhoc/groundsource_floods/jobs/07a_confirmed_monthly.sbatch)
echo "Submitted 07a_confirmed_monthly      : job ${j07a} (aftercorr:${j02})"

j03=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j02}" \
    adhoc/groundsource_floods/jobs/03_analyze.sbatch)
echo "Submitted 03_analyze                 : job ${j03} (afterok:${j02})"

j05=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j03}" \
    adhoc/groundsource_floods/jobs/05_extra_tests.sbatch)
echo "Submitted 05_extra_tests             : job ${j05} (afterok:${j03})"

j07b=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j03}:${j07a}" \
    adhoc/groundsource_floods/jobs/07b_validate_rain_and_index.sbatch)
echo "Submitted 07b_validate_rain_and_index: job ${j07b} (afterok:${j03}:${j07a})"

j08b=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j03}:${j07a}" \
    adhoc/groundsource_floods/jobs/08b_prep_and_flood.sbatch)
echo "Submitted 08b_prep_and_flood         : job ${j08b} (afterok:${j03}:${j07a})"

j09=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j03}:${j07a}:${j07b}:${j08b}" \
    adhoc/groundsource_floods/jobs/09_era5_vs_chirps_extremes.sbatch)
echo "Submitted 09_era5_vs_chirps_extremes : job ${j09} (afterok:${j03}:${j07a}:${j07b}:${j08b})"

j08a=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j05}" \
    adhoc/groundsource_floods/jobs/08a_pluvial_fluvial_brief.sbatch)
echo "Submitted 08a_pluvial_fluvial_brief  : job ${j08a} (afterok:${j05})"

j06=$("${SBATCH_CIL[@]}" --dependency=afterok:"${j05}:${j07b}:${j08b}:${j09}" \
    adhoc/groundsource_floods/jobs/06_build_deck.sbatch)
echo "Submitted 06_build_deck              : job ${j06} (afterok:${j05}:${j07b}:${j08b}:${j09})"

echo "${j01} ${j02} ${j07a} ${j03} ${j05} ${j07b} ${j08b} ${j09} ${j08a} ${j06}" \
    > adhoc/groundsource_floods/logs/latest_job_ids.txt
