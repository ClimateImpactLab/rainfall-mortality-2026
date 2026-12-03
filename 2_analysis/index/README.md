# Drought vulnerability index

Which places should drought hurt most, and does the mortality data agree? This folder builds
indices of drought vulnerability for admin units from fixed unit characteristics, tests them
against Marine's drought–mortality regression, and learns age-specific indices from the data.
The results are in the slide deck `drought_vulnerability_index.pdf`.

## Layout

```
2_analysis/index/
  drought_vulnerability_index.tex / .pdf   the deck (theme: 0_utils/BeamerTheme.sty)
  R/        analysis and figure scripts (R/_common.R: paths, variables, shared helpers)
  slurm/    one .sbatch per step, and run_all.sh to submit everything in order
```

Outputs:
- intermediate results (unit ranks, regression output): `$VI_SCRATCH`, default
  `/scratch/midway3/$USER/vulnerability_index/drought`
- figures and tables for the deck: `output/figures/drought_vi/` (not tracked in git)
- Slurm logs: `/scratch/midway3/$USER/logs/`

## Inputs

- Marine's drought regression panel:
  `/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/reg_panels/drought_het_panel.rds`
- for the quartic-temperature check, her full panel (`panel_update/combined_panel/03_panel_full.csv`)
- admin shapes: `/project/cil/gcp/estimation/rainfall-mortality/admin_shapefiles/admin_units_simplified.gpkg`

## Running it

From the repo root, with an R environment that has dplyr, tidyr, readr, purrr, ggplot2,
patchwork, sf, fixest, glmnet, data.table, knitr, scales and colorspace:

```bash
export RSCRIPT=/path/to/env/bin/Rscript   # or activate the env so `Rscript` is on PATH
bash 2_analysis/index/slurm/run_all.sh
```

Every job asks for 1 CPU on the `cil` partition; arrays are throttled. The whole pipeline is
about 6 CPU-hours (30–45 minutes of wall time). Then compile the deck from this folder:

```bash
latexmk -pdf drought_vulnerability_index.tex && latexmk -c
```

Any single step can be rerun with its `.sbatch` (submit from the repo root). The figure scripts
are small and can also run on a login node: `Rscript 2_analysis/index/R/<script>.R`.

## Steps

R scripts are numbered by deck section: `1x` for section 1, `2x` for section 2, and so on.
Slurm jobs are `{step}_{description}.sbatch`; a step with several jobs uses `41_`, `42_`, and so on.

| Deck section | Slurm job (`slurm/`) → R script (`R/`) | Figures and tables (`R/`, run by `9_figures.sbatch`) |
|---|---|---|
| (data) | `0_unit_cross_section` → `01_unit_cross_section.R` (one row per admin unit) | — |
| 1. The variables and candidate indices | `1_variables_and_indices` → `11_describe_variables.R`, `12_candidate_indices.R` | (made directly) |
| 2. The pooled drought response | `2_pooled_response` → `21_pooled_regression.R` (main spec, placebo, severity bins, other measures, quartic temperature) | `22_pooled_figures.R`, `23_climate_response_curves.R` |
| 3. Heterogeneity, one variable at a time | `3_het_one_variable` → `31_het_by_rank.R --set=vars` | `32_het_one_var_figures.R` |
| 4. Heterogeneity by index | `41_build_indices` → `41_build_indices.R` (5 indices, maps); `42_het_by_index` → `31_het_by_rank.R --set=index`; `43_fit_compare` → `43_fit_compare.R` | `42_het_by_index_figures.R`, `44_fit_figures.R` |
| 5.1 Model 0 | `51_model0` → `51_model0.R`; `52_cv_concepts` → `53_cv_concepts.R` (choose concepts by CV) | `52_model0_figures.R`, `54_cv_concepts_figures.R` |
| 5.2 Data-chosen weights | `53_weights` → `55_weights.R` (CES grid, ridge to equal weights) | `56_weights_figures.R` |
| 5.3 Model L | `54_lasso` → `57_lasso.R` (residualise, then LASSO) | `58_lasso_figures.R`, `59_lasso_visuals.R` |
| 6. Limitations | — | `61_sample_periods.R` |

Each script's header says what it does and what it writes.

## Main choices

- **Main spec** (as Marine's, without the lead). `fepois` of deaths on D = max(0, −SPI-12) at t
  and t−1, with temperature (sums of daily T, T²) and precipitation polynomials (t, t−1), all by
  age group.
  - Fixed effects: admin × age, country × year × age, ADM1 × year × age.
  - Offset: log population. SEs clustered by ADM1.
  - Effects are the average of the t and t−1 coefficients, in % per 1 SD drier year.
- **Ranks.** Every variable is a percentile rank, signed so that higher = more vulnerable. Ranks
  are taken over all units, or within each country group (the EU counts as one country).
- **Concepts from step 4 on:**
  - poor (income)
  - rural (urban share)
  - farming (PC1 of cropland and rainfed cropland)
  - unirrigated (irrigated share)
  - hot (mean temperature)
- **Step 5 models.** OLS on deaths per 100k, population-weighted, with the same controls and
  fixed effects, fitted separately by age group.
- **Caveat.** The unit characteristics are fixed in time, while countries are observed over
  different periods (see section 6 of the deck).
