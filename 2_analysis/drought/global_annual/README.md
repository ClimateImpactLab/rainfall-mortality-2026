# Global Drought and Mortality, annual

In Brazil, [monthly regs](../brazil/monthly/README.md) suggest that drought raises deaths in the
0-4 age group slowly, mostly 3 to 11 months after a dry month, and mostly in the Northeast, which
is poorer, drier and more dependent on rainfed farming than the rest of Brazil.
Here we test whether these characteristics change the drought effect across all the countries in
the global annual panel.
A second question, for 65+: does a drought raise deaths more when it falls in months that are
usually hot?
Results go in the [Overleaf project](https://www.overleaf.com/9831588511krkymqfgvqbk#41a22e)
(`06_drought_heterogeneity`).

## The regressions: 

Poisson regs with fixed effects (FE) on annual deaths, with a log(pop) offset, unweighted, by age
group (0-4, 5-64, 65+), SEs clustered by ADM1.

FE: admin unit x age, country x year x age, ADM1 x year x age.

Each reg has tempearature controls, the precip poly and a drought term, with the drought term and
precip poly at t-1, t and t+1 (the placebo).

The main drought term is the dry side of SPI-12.

SPI (standardized precipitation index) says how unusual a period's rain is for the place, in SD, compared with 1981-2010. 

SPI-12 is the SPI of the January-December total, and its dry side is 0 in a normal or wet year.
Three other terms built from monthly SPI (weighted dry sum, unweighted dry sum, McKee drought magnitude) give similar results.

Two rainfall products: ERA5-Land (main) and CHIRPS (`--product`).

The heterogeneity variables, for every country and fixed in time:

* baseline rainfall: 1981-2010 mean and coefficient of variation (CV) of annual precip
* income: GDP per capita from Kummu et al. (2025), in constant 2021 PPP dollars, 2000-2010 average
* cropland share of land (EarthStat) and irrigated share of cropland (HID, the Historical Irrigation
  Dataset), 2000
* rainfed area over land and irrigated share of harvested area (SPAM, Spatial Production
  Allocation Model, 2005)
* urban share (GHSL, Global Human Settlement Layer, closest to 2000)

Terciles, 2 x 2 medians and ranks are cut over all admin units (so they mostly compare countries),
or inside each country with `--cut=within`.

## Options of 02

Default first, full descriptions in the Options section of [02](02_heterogeneity_regs.R):

| option | values | what it does |
|---|---|---|
| `--part` | `pooled`, `terciles`, `quintiles`, `two_by_two`, `ranks` | which regs |
| `--measure` | `spi12_dry`, `dry_wsum`, `dry_sum`, `mckee` | the drought term |
| `--product` | `era5land`, `chirps`, `era5land_chirpsample` | the rainfall data (CHIRPS, or ERA5-Land on the CHIRPS rows) |
| `--cut` | `cross`, `within` | groups over all admin units or inside each country |
| `--income` | `2000_2010`, `1990_2024`, `1990_1999`, `2000_2009`, `2010_2024` | years of the Kummu income average |
| `--trend` | `no`, `unit` | a linear trend for each admin unit x age |
| `--sample` | `all`, `no_brazil_post2010`, `no_brazil`, `no_new_countries` | drop Brazil 2011-2024, Brazil, or the countries added in the new panel |
| `--fe` | `saturated`, `main` | main drops ADM1 x year x age |
| `--baseline` | `fixed`, `rolling30` | SPI-12 against 1981-2010 or the 30 years before |

## Drought x normal temp (04 and 05)

Same reg as [02](02_heterogeneity_regs.R), with the year's drought split by the normal temp of each dry month (the average temp
of that calendar month in the place, over the 30 years before). Four ways to split (`--spec`),
details in the header of [04](04_drought_split_regs.R):

* `linear`: one effect at the average normal temp, plus its change per 1 C
* `season`: the place's own 3 coldest, 6 middle and 3 hottest months (hot relative to the place)
* `abs`: cold, middle and hot months in C, across all places (the main version)
* `bins`: same as `abs` with 10 groups

ERA5-Land only. The Brazil monthly version is in
[temp_interaction](../brazil/monthly/temp_interaction/README.md).

## Crop season vs off-season (04 --spec=crop)

The same split, by crops instead of temp. Each month's drought d is split by
the crop calendar c_m, the share of the unit's rainfed crop area growing that
month, relative to the peak month
([06_crop_calendar](../../../1_data/heterogeneity_data/1_data_cleaning/06_crop_calendar/README.md)):

- `dry_crop` = sum of c_m x d over the year, the crop-season drought
- `dry_offseason` = sum of (1 - c_m) x d over the year, the off-season
  drought. The two add up to `dry_sum`

The split is built when the reg runs, from the monthly SPI-1 and the calendar
files of 06_crop_calendar. `--calendar` picks the calendar: `all` rainfed
crops (default), `annual` crops only (no perennials), or `staples6`, the 6
staples of the ag paper. The runs are in
[run_crop_month.sbatch](run_crop_month.sbatch), and
[05](05_drought_split_tables.R) makes one table for each calendar.

## Scripts

| script | what it does |
|---|---|
| [01_build_heterogeneity_panel.R](01_build_heterogeneity_panel.R) | reg-ready panel: het vars, ERA5-Land and CHIRPS rainfall, FE groups (special cases for one-unit ADM1, Japan and Europe in its header) |
| [02_heterogeneity_regs.R](02_heterogeneity_regs.R) | pooled, terciles, quintiles, 2 x 2s and the ranks reg |
| [03_heterogeneity_figures.R](03_heterogeneity_figures.R) | tercile, 2 x 2 and quintile figures |
| [04_drought_split_regs.R](04_drought_split_regs.R) | drought split regs: by normal temp or crop season |
| [05_drought_split_tables.R](05_drought_split_tables.R) | tables of the 04 runs (temp, crop season) and the 10-bin figure |
| [paths.R](paths.R) | input and output paths, read by 01-05 |
| [run_global_annual.sbatch](run_global_annual.sbatch) | every 02 run, one array task each |
| [run_temp_interaction.sbatch](run_temp_interaction.sbatch) | every 04 run, one array task each |
| [run_crop_month.sbatch](run_crop_month.sbatch) | the 04 crop season runs, one array task each |

The input panel comes from [1_data/panel_build](../../../1_data/panel_build/README.md):

* drought terms: [2c_rainfall_exposure_drought.R](../../../1_data/panel_build/scripts/2c_rainfall_exposure_drought.R),
  with the functions of
  [06_admin_drought_terms.R](../../../1_data/climate_data/climate_aggregation_global/era5land_admin/panel/06_admin_drought_terms.R)
* income, urban share, cropland, irrigation and SPAM: [3a_shared_het.R](../../../1_data/panel_build/scripts/3a_shared_het.R)

## How to run

The scripts run on the annual mortality panel (built in
[1_data/panel_build](../../../1_data/panel_build/README.md)), from this folder:

```bash
RSCRIPT=/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript

# Reg-ready panel
srun --account=cil --partition=cil --mem=96G --time=01:00:00 $RSCRIPT 01_build_heterogeneity_panel.R

# Heterogeneity regs (38 tasks, the unit-trend ones take up to 4 h), then their figures
sbatch run_global_annual.sbatch
$RSCRIPT 03_heterogeneity_figures.R

# Drought split regs, by normal temp (12 tasks) and by crop season (6 tasks),
# then their tables and figure
sbatch run_temp_interaction.sbatch
sbatch run_crop_month.sbatch
$RSCRIPT 05_drought_split_tables.R
```

## Inputs and outputs

The scripts read the annual mortality panel,
`/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/combined_panel/03_panel_full.csv`,
and 01 saves the reg-ready panel in `.../panel_update/reg_panels/drought_het_panel.rds`.

Results go to `output/data/drought/global-annual/het/` in the repo, with the figures in `figures/`
and the drought split results and tables in `drought_split/`.
