# Extreme precipitation and mortality, global annual

Here we estimate how annual deaths respond to heavy rainfall days across the countries of the global
annual panel, and the heterogeneity of that response: one dimension at a time (for ex income, urban
share, rainfall, low-lying population), and at the intersection of some of those features in the
Wet Urban Poor profile (admin units that are poor, dense, urban and wet at once).

The [bins](bins/README.md) test asks whether places not used to heavy rainfall respond to more
moderate days.

The [checks](checks/) compare the 2 rainfall products (ERA5-Land and CHIRPS), test how large the
placebo gets by chance, and look for slow drifts behind the urbanisation results.

The slide figures are made in [cil_seminar/2_extreme_precip](../../cil_seminar/2_extreme_precip/).

## The analysis

### Regressions

Poisson on annual deaths by age group (0-4, 5-64, 65+), log(population) offset, SEs clustered by
ADM1, with temperature and wind as controls.
Rainfall enters as a cubic: the sum over the year's days of daily mm, mm^2 and mm^3, read off as the
% change in annual deaths from one day of x mm instead of a 0 mm day.

* FE: saturated (our preferred): admin unit x age, country x year x age and ADM1 x year x age.
  Carleton FE (main in the code): the same without ADM1 x year x age
* precip at t, with options to add leads (t+1 as a placebo, up to t+4) and lags (t-1, t-2)
* other options: admin-unit trends, CHIRPS instead of ERA5-Land (on the admin unit-years CHIRPS
  covers, 50S to 50N, from 1981)

### Heterogeneity

Each heterogeneity variable is cut into terciles over all admin units:

* climate: annual rainfall, mean annual max day
* terrain: share of people below 10 m, share of people within 5 m of the nearest river (HAND),
  share of people in high landslide susceptibility
* built environment: built-up share, share of impervious surface
* socioeconomic: income (Kummu GDP per capita, 2000-2010), urban share, density, travel time to care

### The Wet Urban Poor profile

[02](02_select_subsample.R) builds 16 profiles, every combination of 2 cutoffs on income (30th
percentile or median), urban share (50% or 70%), density (5,000 or 10,000 per km2) and annual
rainfall (1,000 or 1,500 mm).
Profile 12 is the Wet Urban Poor profile: income at or below the median, urban share at least 70%,
density at least 5,000 per km2, rainfall at least 1,500 mm (242 admin units).
Profiles 2 and 16 are the looser and stricter versions shown in the appendix of the seminar deck.
Each profile is run against every other admin unit. With income averaged to the ADM1, as in
Carleton (`--version=adm1_income`), as a robustness check.

### Moderate days

Details, scripts and commands in the [bins README](bins/README.md).

### Checks

The main results rest on one rainfall product and on a placebo that is sometimes as large as the
effect, so these checks ask whether the 2 products see the same heavy days, whether the placebo
could be chance, and whether slow drifts in rainfall or mortality explain the urbanisation results:

| script in [checks/](checks/) | what it does |
|---|---|
| `01_agreement_windows.R` | of ERA5-Land's 100+ mm days, how many CHIRPS also has within 1 or 2 days, or in the same 5-day period |
| `02_daily_distribution.R` | percentiles of daily rainfall in each product, all countries and by country |
| `03_cross_product_agreement.R` | correlation of the 2 products' rainfall terms after taking out the FE |
| `04_randomization.R` | how large the placebo gets by chance, with next year's rainfall reshuffled |
| `05_drift_checks.R` | rainfall and mortality drift by urban share tercile, behind the urbanisation results |

## The code

### Scripts

| script | what it does |
|---|---|
| [paths.R](paths.R) | input and output paths |
| [reg_functions.R](reg_functions.R) | options, panel, groups and regression, shared by the scripts below |
| [01_build_panel.R](01_build_panel.R) | produces the reg-ready panel |
| [02_select_subsample.R](02_select_subsample.R) | which admin units are in each subsample profile |
| [03_regs.R](03_regs.R) | every regression on the precip cubic |
| [04_figures_tables.R](04_figures_tables.R) | tables and figures of the terciles, their country composition, and the product checks |
| [bins/](bins/README.md), [checks/](checks/) | see above |

### Options of 03

The main ones, all described in the Options section of [reg_functions.R](reg_functions.R):

| option | values (default first) |
|---|---|
| `--groups` | `pooled`, `terciles`, `rank`, `subsample` |
| `--check_splits` | `country`, `andes`, `ratio`: the pooled response split for the product checks |
| `--product`, `--sample` | `era5land`, `chirps` / `all`, `chirps` |
| `--fe` | `saturated`, `main` |
| `--trends` | `no`, `yes`, `group` |
| `--leads`, `--lags`, `--same_sample` | the leads (placebo) and the lags |
| `--urban` | `fixed`, `varying`: urban share terciles from the 2000 share, or updated each year |
| `--income` | `2000_2010`, other periods, `yearly`, `rolling`: which Kummu income the terciles use |
| `--version`, `--profile` | which subsample profiles |
| `--drop`, `--keep` | leave out or keep countries |

Others for explorations: `--vars`, `--bins`, `--cut_at`, `--shape`.

### Run order

From this folder:

```bash
R=/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript
SRUN="srun --account=cil --partition=cil --mem=24G --time=00:30:00"

# 1. The panel
sbatch --array=1-20 --mem=8G --partition=cil run_build.sbatch
sbatch --dependency=afterok:<job above> run_build.sbatch --daily=yes

# 2. Subsample profiles and regressions
$SRUN $R 02_select_subsample.R
sbatch run_regs.sbatch

# 3. Product checks on the pooled response
sbatch --array=2-5 run_regs.sbatch --check_splits=country   # also andes, ratio
sbatch --array=2,4 run_regs.sbatch --drop=PHL               # each country out

# 4. Tables and figures
$SRUN $R 04_figures_tables.R

# 5. Checks (commands at the top of checks/run_checks.sbatch)
sbatch --array=1-20 checks/run_checks.sbatch agreement      # also distribution
sbatch --array=1-2000 checks/run_checks.sbatch randomization
sbatch --mem=24G checks/run_checks.sbatch drift
```

The bins have their own commands in [bins/](bins/README.md).

### Inputs and outputs

* input: the main panel, `/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/combined_panel/03_panel_full.rds`
* the reg-ready panel from 01: `panel_update/reg_panels/precip_het_panel.rds`, in the same data folder
* results: `output/data/extreme_precip/global-annual/` in the repo, one folder per kind of run, each
  file named by its options
  