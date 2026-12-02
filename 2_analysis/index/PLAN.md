# Plan: drought vulnerability index, then extreme precip

Updated 2026-12-02. **Drought first.** Extreme precip follows the same steps once drought is done
and Marine has shared her extreme-precip regression script.

Everything runs on Midway3: no local copies of data, figures viewed in VS Code over Remote-SSH.
Heavy steps run as Slurm jobs (account `cil`, partition `caslake`), using Marine's conda R:
`/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript`.
Outputs go to `/scratch/midway3/tbearpark/vulnerability_index/drought/` (the CIL `/project` quota
was full in Dec 2026). Only the slides and the figures and tables they use go into the repo.

**Hard stop after every step.** Each step ends in slides. Claude then stops and waits for Tom's
review and explicit go-ahead before starting the next step: no running ahead, not even "cheap"
prep for the next step.

**Slides are built and compiled locally on Tom's Mac, not on Midway.** One deck that grows a
section per step: `output/slides/drought_vulnerability_index.tex` (Bearpark beamer theme,
`beamer-talk` skill). Midway only makes the figures and tables.

**Claude never commits or pushes: git and GitHub are Tom's.** Claude only writes files into the
working tree and says which ones are new or changed. The workflow at the end of each step:
1. On Midway (Claude): write the figures/tables for the deck into the repo working tree
   (`output/figures/drought_vi/` and its `tables/`; the deck sets
   `\graphicspath{{../figures/drought_vi/}}`), plus `2_analysis/index/slides_step<N>.md`
   (slide outline + key numbers for the Mac session), and list them for Tom.
2. Tom copies them to the Mac with rsync/scp. Figures and tables do **not** go through GitHub
   (`output/figures/drought_vi/` is gitignored, like Marine's `output/data/drought/`); only
   scripts go in git, and Tom decides what and when to commit.
3. On the Mac: write/edit the step's section of the `.tex`, compile (`latexmk -pdf`), check
   overfull boxes and the rendered slides.
4. Tom reviews; the next step starts only on his go-ahead.

## Inputs (Marine, Dec 2026)

| what | path (under `/project/cil/gcp/estimation/rainfall-mortality/`) |
|---|---|
| drought reg panel | `mortality_data/annual/panel_update/reg_panels/drought_het_panel.rds` |
| extreme-precip reg panel (later) | `mortality_data/annual/panel_update/reg_panels/precip_het_panel.rds` |
| map (simplified, 38 MB) | `admin_shapefiles/admin_units_simplified.gpkg` |

- Unit ID: `admin_code` (= `iso_admin_id` in the full panel). Het vars are fixed in time.
- The regression spec is Marine's `2_analysis/drought/global_annual/02_heterogeneity_regs.R`
  (on `origin/main`). We write our own tidyverse scripts that read her panel and repeat her spec,
  rather than editing her data.table script.
- Superseded: `local_data/unit_cross_section.rds` and `02_channel_indices_global.R` (August panel,
  old boundaries).

**Ask Marine:** the extreme-precip regression script (not on main), and whether India has
`urban_share` now (missing for all 339 units in the August panel).

## Drought variables

| concept | variables | direction |
|---|---|---|
| poor | `log_gdppc` (Kummu, 2000-2010 avg) | - |
| rural | `urban_share` (GHSL ~2000) | - |
| dry | `baseline_prcp_mm` (ERA5-Land 1981-2010 mean) | - |
| erratic | `baseline_prcp_cv` (CV of annual precip) | + (open) |
| farming | `cropland_share` (EarthStat 2000), `rainfed_share_land` (SPAM 2005) | + |
| unirrigated | `irrigated_share` (HID 2000) | - |

Direction: sign so that higher = expected to be more vulnerable to drought. Open: the CV sign, and
whether `irrigated_share` double-counts `rainfed_share_land` (roughly cropland x (1 - irrigated)).

---

## Step 0. Set up (Midway)

- Tom pulls main in `/project/cil/home_dirs/tbearpark/rainfall/rainfall-mortality-2026`.
- Point `2_analysis/index/00_unit_cross_section.R` + `.sbatch` at the drought reg panel; Tom
  commits them. All the index work (scripts, sbatch, PLAN) lives in `2_analysis/index/`.
- Job: one row per `admin_code` with its het vars ->
  `/scratch/.../vulnerability_index/drought/units.rds`. Print coverage by country and variable.
- On the Mac: check that `latexmk` and the Bearpark beamer theme compile a stub of the deck.

## Step 1. Describe the variables, build candidate indices -> slides, review

**1a. Maps.** One world map per variable, from `admin_units_simplified.gpkg` joined on
`admin_code`. Colour by within-sample percentile (so skewed variables read), with the raw-unit
legend in the caption. Plus zooms on the big countries (Brazil, Mexico, US) where the units are small.

**1b. Correlations.**
- Spearman correlation heatmap of the 7 variables, across all units, countries weighted equally.
- Same heatmap within country (variables demeaned by country rank), to see what moves together
  inside a country rather than between countries.
- A pairs plot (scatter of percentile ranks) for the most related pairs.
- Share of each variable's variance that is between countries.

**1c. Candidate indices.** All on oriented percentile ranks (higher = more vulnerable), each cut
over all units and within country:

| scheme | what it is |
|---|---|
| equal average | mean of the 7 oriented ranks |
| PCA, one level | PC1 of the 7 ranks (countries weighted equally) |
| PCA within concept + additive | concept scores = PC1 within concept, then the mean of their ranks |
| PCA within concept + bundle | same, geometric mean (CES rho = 0) |
| PCA within concept + weakest link | same, the minimum (rho = -Inf) |
| count of flags | number of concepts in their top tercile (0-6) |

For each: PC1 loadings and variance share, correlations between schemes, top quintile by
country, maps of the index.

**Slides (section 1):** variable list with sources and directions, maps, correlations, index
schemes (how each is built), how much they agree, index maps.

**Review gate:** pick directions, drop or keep `irrigated_share`, pick 1-3 schemes to carry on.

## Step 2. Uninteracted model -> slides, review

Marine's main drought regression, no heterogeneity. Fixed-effects Poisson (`fepois`) on annual
deaths, by age group a in {0-4, 5-64, 65+}:

```
log E[deaths_iat] = log pop_iat
                    + sum_{l in {t, t-1, t+1}} beta_{a,l} D_{i,l}
                    + theta1_a tavg_1_it + theta2_a tavg_2_it
                    + sum_{l} sum_{p=1..3} phi_{a,p,l} P^p_{i,l}
                    + alpha_{ia} + delta_{c(i),t,a} + eta_{s(i),t,a}
```

- D = dry side of SPI-12 (`spi12_dry`, `_lag1`, `_lead1`; 0 in normal or wet years), ERA5-Land.
- P^p = the precip polynomial (`prcp_poly_1..3`) at t, t-1, t+1; tavg_1, tavg_2 = temperature terms.
- FE: admin unit x age, country x year x age, ADM1 x year x age. Offset log(pop), unweighted.
- SEs clustered by ADM1.
- Reported: beta at t, t-1, the total (t + t-1), and the placebo (t+1), by age group.

Check against Marine's pooled output before going on (same N and coefficients).

**Slides (section 2):** the formula above in LaTeX, sample (N, units, countries, years), the
coefficients by age group and window.

## Step 3. Heterogeneity one variable at a time -> slides, review

For each of the 7 variables (oriented percentile rank, cut over all units and within country):

- **Linear:** D + D x (r - 0.5), by age group: the effect at the median and its change across the
  distribution.
- **5 bins and 10 bins:** a separate drought effect per bin (per age group), as in Marine's
  `i(cell, D)` set-up.

Run as a Slurm array (one task per variable x spec). Figures: coefficient by bin with CIs, one
panel per variable; a table of linear slopes.

**Slides (section 3):** which variables sort the response, in which age groups, and whether the
global and within-country versions agree.

## Step 4. Heterogeneity by index -> slides, review

Same as step 3 (linear, 5 bins, 10 bins), with the 1-3 index schemes picked in step 1 instead of
single variables. Compare with the best single variable: does the index sort the response better?

**Slides (section 4).**

## Step 5. Calibrate the index -> slides, review

Let the data choose the weights across concepts (keep PCA within concepts).

- **Model:** effect of D in unit i = beta x (1 + sum_k gamma_k r_ik). In `fepois`: D + D x r_1 + ... +
  D x r_K, one regression. Calibrated index S_i = sum_k gamma_k r_ik; weights = gamma rescaled to sum to 1.
- **Target response:** pick one (proposal: ages 0-4, total t + t-1), or gamma shared across ages.
- **Full sample:** the weights the data picks (descriptive).
- **Honest test (cross-fitting, as in Chernozhukov, Demirer, Duflo and Fernandez-Val):**
  1. 5 folds by ADM1. For each fold, fit gamma on the other four, compute S for the held-out units.
  2. With the held-out S over all units: slope test D + D x (S - mean S), and the effect by S
     quintile.
  3. Repeat over ~20 random splits, report medians. Same tests for the step-4 indices.
  4. Check: leave one country out (do the weights carry over to unseen countries?).
- **Signs:** unconstrained first; then optionally weights >= 0 summing to 1 (grid over the simplex).
- Compute: ~5 folds x 20 splits = ~100 fits of a few minutes; Slurm array, time one split first.

**Slides (section 5):** weights, held-out slope and quintile effects vs equal weights, maps.

## Then: extreme precip

Steps 0-5 again with the extreme-precip panel and variables (`log_gdppc`, `urban_share`,
`pop_density`, `built_share_pop`, `share_pop_elev_lt_10m`, `hand_pop_lt_5m`, `baseline_prcp_mm`,
`wettest_day_mm`), once Marine's regression script is shared. Open there: the wet-climate direction.
