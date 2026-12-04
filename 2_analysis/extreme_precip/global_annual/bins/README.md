# Moderate days and adaptation (rainfall bins)

Do places not used to heavy rainfall respond to more moderate days?
The precip cubic of the main regs imposes one shape from 0 to 200 mm, and where 100+ mm days almost
never happen, the curve at those amounts is mostly extrapolation.
So here daily rainfall is counted as days per year in bins, each with its own coefficient.

## The regressions

Same Poisson regs as the main analysis (see the [global_annual README](../README.md)), with the day
counts instead of the precip cubic, at t and at t+1 (the placebo). 3 kinds of day counts:

- **pooled bins**: days with 20-30, 30-40, 40-50, 50-70, 70-100, 100-150, 150-200 and 200+ mm vs a
  0-20 mm day, all places together, to see the shape of the response without the cubic
- **bins by tercile**: the same bins (100+ mm as the top one) by tercile of the mean annual max day,
  the test itself: do places not used to heavy rainfall respond to more moderate days
- **relative**: days at 50-100%, 100-150% and 150%+ of the place's own mean annual max day, all
  places together, so every country contributes its own locally extreme days

Each with ERA5-Land, ERA5-Land on the CHIRPS sample, and CHIRPS, under main and saturated FE.

## Scripts

Run from the `global_annual` folder, one up.

| Script | What it does |
| --- | --- |
| `01_build_rain_bins.R` + `run_rain_bins.sbatch` | days per year in each bin, per admin unit, both products |
| `02_bins_regs.R` + `run_bins.sbatch` | the bin regs |
| `03_bins_figures_tables.R` | the tables and figures of the adaptation notes |

## Run order

```bash
R=/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript
sbatch --array=1-20 bins/run_rain_bins.sbatch
srun -A cil -p cil --mem=16G -t 01:00:00 $R bins/01_build_rain_bins.R --combine=yes
sbatch bins/run_bins.sbatch
$R bins/03_bins_figures_tables.R
```

Outputs go to `output/data/extreme_precip/global-annual/` (`rain_bins/`, `bins/`, `tables/`,
`figures/`).
