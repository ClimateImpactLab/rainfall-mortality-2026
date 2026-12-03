# Vulnerability indices: drought and extreme rain

Which places should a climate hazard hurt most, and does the mortality data agree? This folder
builds indices of vulnerability for admin units from fixed unit characteristics, tests them
against the hazard's mortality regression, and learns age-specific indices from the data.
One shared pipeline serves three hazards; everything hazard-specific is in `R/hazards/<hazard>.R`:

- `drought`: D = dry side of SPI-12
- `precip`: the daily-rain polynomial (sums over days of P, P², P³)
- `precip_rel`: locally extreme rain days (days above the unit's own 99th percentile of daily
  rain and 20 mm; built by `1_data/.../era5land_admin/panel/07_daily_rain_extremes.R`)

Decks (compiled PDFs next to their `.tex`):

- `drought_vulnerability_index`: the drought analysis
- `precip_vulnerability_index`: extreme rain with the polynomial, and why its heterogeneity
  fails (identification by three countries; a placebo that fails)
- `precip_rel_vulnerability_index`: the locally-extreme-days measure, its pooled effect,
  heterogeneity, robustness and diagnostics
- `precip_summary`: a 15-slide summary of the two precip decks, with options for next steps

## Layout

```
2_analysis/index/
  <hazard>_vulnerability_index.tex / .pdf  one deck per hazard (theme: 0_utils/BeamerTheme.sty)
  precip_summary.tex / .pdf                 short summary of the precip decks
  deck_preamble.tex                         shared by the decks: figure/table paths, \figslide
  R/        analysis and figure scripts (R/_common.R: paths, shared helpers)
  R/hazards/drought.R, precip.R, precip_rel.R
            per hazard: panel, treatment, controls, reported summaries, step-2 specs,
            index variables, labels
  R/task_counts.R                           array sizes per hazard, for run_all.sh
  slurm/    one .sbatch per step, and run_all.sh to submit everything in order
```

Outputs:
- intermediate results (unit ranks, regression output): `$VI_SCRATCH`, default
  `/scratch/midway3/$USER/vulnerability_index/<hazard>`
- figures and tables for the deck: `output/figures/<hazard>_vi/` (not tracked in git; `VI_FIGDIR` overrides)
- Slurm logs: `/scratch/midway3/$USER/logs/`

## Inputs

- Marine's regression panels: `/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/reg_panels/`
  `drought_het_panel.rds` and `precip_het_panel.rds` (precip and precip_rel also read SPI-12 from the
  drought panel, cached in scratch)
- precip_rel: the locally extreme rain days,
  `/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL/combined/daily_rain_extremes/`
  (built from the admin-level daily ERA5-Land files by
  `1_data/climate_data/climate_aggregation_global/era5land_admin/panel/07_daily_rain_extremes.R`)
- for the quartic-temperature check, her full panel (`panel_update/combined_panel/03_panel_full.csv`)
- admin shapes: `/project/cil/gcp/estimation/rainfall-mortality/admin_shapefiles/admin_units_simplified.gpkg`

## Running it

From the repo root, with an R environment that has dplyr, tidyr, readr, purrr, ggplot2,
patchwork, sf, fixest, glmnet, data.table, knitr, scales and colorspace:

```bash
export RSCRIPT=/path/to/env/bin/Rscript   # or activate the env so `Rscript` is on PATH
bash 2_analysis/index/slurm/run_all.sh drought     # or: precip, precip_rel
```

Scripts pick the hazard from `VI_HAZARD` (default `drought`); `run_all.sh` sets it and sizes the
arrays for that hazard (`R/task_counts.R`). To run one script by hand for precip:
`VI_HAZARD=precip Rscript 2_analysis/index/R/<script>.R`.

Every job asks for 1 CPU on the `cil` partition; arrays are throttled. The whole pipeline is
about 6 CPU-hours for drought (30–45 minutes of wall time). Then compile the deck from this folder:

```bash
latexmk -pdf drought_vulnerability_index.tex && latexmk -c
```

Any single step can be rerun with its `.sbatch` (submit from the repo root). The figure scripts
are small and can also run on a login node: `Rscript 2_analysis/index/R/<script>.R`.

**Figures for another summary.** The precip configs report several summaries (precip: one day of
25, 50, 100 or 150 mm; the headline is 50 mm). `VI_SUMMARY=x150` makes any figure script plot
that summary instead and adds `_x150` to its file names, e.g.
`VI_HAZARD=precip VI_SUMMARY=x150 Rscript 2_analysis/index/R/42_het_by_index_figures.R`.

**The precip decks also need ad hoc scripts** (diagnostics and variants outside the pipeline;
`adhoc/precip_urban/` and `adhoc/daily_extremes/`, see `adhoc/README.md`). Run them after the
pipeline for that hazard; they read its scratch folder and write to the same figure folder.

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
| 5.2 Data-chosen weights (drought only) | `53_weights` → `55_weights.R` (CES grid, ridge to equal weights) | `56_weights_figures.R` |
| 5.3 Model L (drought only) | `54_lasso` → `57_lasso.R` (residualise, then LASSO) | `58_lasso_figures.R`, `59_lasso_visuals.R` |
| 6. Limitations | — | `61_sample_periods.R` |

Each script's header says what it does and what it writes. Steps 5.2 and 5.3 use drought's
variables, so they run only for a config with `WEIGHTS_LASSO <- TRUE` (drought).

## Main choices (drought)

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

## Main choices (precip, precip_rel)

- **Same FE, offset, clustering and sample** as drought (16,737 units, 53 countries). Controls:
  temperature and drought (`spi12_dry` at t, t−1); in the heterogeneity regressions drought is
  interacted with the same rank. t and t−1 are **summed** (the cumulative effect of a day).
- **precip:** treatment `prcp_poly_1..3` (sums over days of P^p; powers per grid cell, then
  population-weighted, then summed over the year), divided by their SD before fitting. Reported:
  the effect of one day of 25 / 50 / 100 / 150 mm vs a dry day, `100 Σ θ_p X^p`; never single
  coefficients. Step-3 bins: fifths only.
- **precip_rel:** treatment `days_gt_p99_f20`, one column; reported per extra day. Step 2 compares
  the 95th / 99.9th percentile, the floors (0, 10, 20 mm), the 1-in-2 / 5 / 10-year days, relative
  bins, + annual total, dropping countries and unit-specific trends.
- **Index variables** (both): poor (income), urban (urban share, density, building cover; PC1),
  coastal (people below 10 m), riverine (people < 5 m above the nearest river), unaccustomed
  (annual rainfall, typical wettest day; PC1). Directions as proposed ex ante (more urban = more
  vulnerable); the data say otherwise, see the decks.

## Open issues

- **The heterogeneity fails its placebo** for both precip measures (next year's rain gives
  similar slopes) and disappears with unit-specific trends: slow rural-urban mortality trends,
  not rain. Options for next steps are in `precip_summary.pdf` (last slide).
- **Questions for Marine:** her extreme-precip spec (drought or wind controls?), and the
  Colombia / Ecuador rainfall values (baseline up to 19,300 mm a year; 32,214 mm in one year).
