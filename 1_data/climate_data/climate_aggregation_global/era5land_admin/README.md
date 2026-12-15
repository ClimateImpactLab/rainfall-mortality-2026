# ERA5-Land Admin Aggregation

Aggregate daily ERA5-Land precipitation, temperature and wind to the admin units
used in the mortality panel. Each unit gets population-weighted and area-weighted
values. Weights are fixed across years.

We run the heavy steps as jobs in [jobs/](jobs/). The example below runs Brazil (`BRA`) for
1950-2025. [Parallel Runs](jobs/README.md#parallel-runs) has the chunk sizes, year arrays and
resources.

## Shapefiles And IDs

[shapefiles_current.csv](shapefiles_current.csv) has one row per country map: where the shapefile
is, how to read it (layer, ID columns, number of units) and where its climate files go.
`version` is `unchanged` (same map as before), `updated` (new boundaries) or `new` (new country).
`notes` describes the map in a few words, the details are in the country READMEs.
[settings.py](settings.py) has the same maps for the code, with the ID formatting, climate years and
file paths.

The elevation and Kummu income aggregations read the same list. IDs are read as text, so leading zeros and
combined units (for ex `TH38_43`) stay as they are.
## Inputs

| input | path |
|---|---|
| ERA5-Land, daily, one file per variable and month | `/project/cil/gcp/climate/ERA5-LAND-GLOBAL/raw/daily/global` |
| LandScan 2011, population weights | `/project/cil/battuta_shares/gcp/social/sources/Landscan2011/RasterGISbinary/lspop2011.flt` |
| GPW 2010 land area points, area weights | `/project/cil/gcp/temp_data/gpw_2010_land_area_points` |

GPW is only used for land area here: each point is a GPW cell centre with the land area of that cell.

## Aggregation

### Weights

[01_make_weights.py](aggregation_scripts/01_make_weights.py) assigns LandScan
pixel centres and GPW points to admin polygons and ERA5-Land cells. It sums
population and land area for each admin-cell pair, then divides by each unit's
total to obtain `popwt` and `areawt`. Each weight set sums to one for a covered
unit. If a unit has land area but no LandScan population, its population weights
use the area weights.

Weights store row and column positions on the global ERA5-Land grid. They are
reused across years, not recalculated from each year's population.

### Precipitation And Temperature

[02_aggregate_prcp_temp.py](aggregation_scripts/02_aggregate_prcp_temp.py)
calculates daily weighted averages, then writes monthly and annual summaries.
Precipitation powers are taken before spatial averaging:

```text
daily grid-cell precipitation -> powers 1-5 -> admin weighted average
```

These are averages of grid-cell powers, not powers of admin-average rainfall.
This keeps the contribution of heavy-rain cells in the nonlinear terms.

[03_check_prcp_temp.py](aggregation_scripts/03_check_prcp_temp.py) checks
files, row counts, missing coverage and value ranges. The precipitation and
temperature sbatch runs it automatically after each country-year.

### Wind

[05_aggregate_annual_wind.py](aggregation_scripts/05_aggregate_annual_wind.py)
calculates annual maximum wind in each grid cell first, then averages those
cell maxima across the admin unit. It also counts the days above 17.5 m/s: each day, the share of
the unit's population (or area) above 17.5 m/s, summed over the year. The wind is all-weather, not
restricted to tropical cyclones.
[06_combine_annual_wind.py](aggregation_scripts/06_combine_annual_wind.py) then stacks the countries
into one file.

[07_aggregate_daily_wind.py](aggregation_scripts/07_aggregate_daily_wind.py)
writes daily admin wind for comparisons with rainfall on the same days.

## Run

```bash
cd /path/to/rainfall-mortality-2026/1_data/climate_data/climate_aggregation_global
```

### 1. Make Weights

Brazil's admin units split in 20 chunks to speed up the process. Big countries get more chunks, the
time grows with the number of units and their area (pixels to process).

The weights take 2 jobs: the 20 chunks, then one job that combines them into the country's weights
file. Both can be submitted at once: `--parsable` keeps the number of the chunk job, and
`--dependency=afterok` makes the combine job wait until the 20 chunks are done:

```bash
weights_job=$(sbatch --parsable --partition=cil --array=0-19 \
  era5land_admin/jobs/aggregation/01_weights.sbatch BRA 20)

sbatch --partition=cil --dependency=afterok:"$weights_job" \
  era5land_admin/jobs/aggregation/01_combine_weights.sbatch BRA 20
```

Both use the same number of chunks (here 20).

Once the combine job is done, we look at the admin summary. Some small island or coastal units have
no cell with climate, because of the ERA5-Land land mask. For those we use the nearest cell with
climate, with the check and apply steps in [cell_fallback/README.md](cell_fallback/README.md), before
running the climate years. We look at each case: if the nearest cell is too far (over 0.5 degrees,
about 50 km), its climate says little about the unit, so the unit stays missing.

### 2. Aggregate Country-Years

Once the weights are ready, we run precip and temp, and annual wind, at the same time, one task per
year. Each job reads the country's settings in [settings.py](settings.py): its years, its shapefile
and IDs (through the weights of step 1) and its output folder:

```bash
sbatch --partition=cil --array=1950-2025 \
  era5land_admin/jobs/aggregation/02_prcp_temp.sbatch BRA

sbatch --partition=cil --array=1950-2025 \
  era5land_admin/jobs/aggregation/05_annual_wind.sbatch BRA
```

To check one country-year again:

```bash
sbatch --partition=cil \
  era5land_admin/jobs/aggregation/03_check_prcp_temp.sbatch BRA 2020
```

Daily wind is optional, we only run the years needed for the daily comparisons:

```bash
sbatch --partition=cil --array=2000-2025 \
  era5land_admin/jobs/aggregation/07_daily_wind.sbatch BRA
```

### 3. Combine Countries When Needed

[04_combine_prcp_temp.py](aggregation_scripts/04_combine_prcp_temp.py) and
[06_combine_annual_wind.py](aggregation_scripts/06_combine_annual_wind.py)
write separate all-country annual tables. They read every country in
`settings.py`, not just the country in the examples above.

We run these once the country-year files are done. They are not needed to check or use one
country's outputs:

```bash
sbatch --partition=cil era5land_admin/jobs/aggregation/04_combine_prcp_temp.sbatch
sbatch --partition=cil era5land_admin/jobs/aggregation/06_combine_annual_wind.sbatch
```

Each combine writes one shared file, so we submit it once, not once per country. We don't change
shapefiles, weights or country settings while jobs are running, and we don't submit the same
country-year or weight chunk twice: a rerun replaces the existing files.

## Outputs

Data are written outside the repo, in the project's estimation data folder on the RCC:

```text
/project/cil/gcp/estimation/rainfall-mortality/climate_data
```

Each country's exact folder is its `climate_folder` in [shapefiles_current.csv](shapefiles_current.csv).
Countries rerun on new boundaries have their files in a subfolder (`output_subfolder` in `settings.py`,
for ex `COL/current_boundaries/`).

| Location | Contents |
| --- | --- |
| Country weight folder | Admin-cell weights and admin coverage summary |
| Country climate folder: `daily/`, `monthly/`, `annual/` | Precipitation and temperature, one file per year and frequency |
| Country climate folder: `wind/` | Annual wind, one file per year |
| Country climate folder: `wind/daily/` | Daily wind, one file per year |
| `ERA5-LAND-GLOBAL/combined/` | All-country annual tables and coverage CSVs |

## Other Code

| Location | Purpose |
| --- | --- |
| [common.py](common.py), [wind_common.py](wind_common.py) | Shared grid reading, ID matching, weights and wind calculations |
| [cell_fallback/](cell_fallback/) | Reviewed nearest-cell changes for units affected by the land mask |
| [aggregation_scripts/crop_mask_weights/](aggregation_scripts/crop_mask_weights/README.md) | Crop mask: MIRCA2000 rainfed crop hectares per admin unit, cell and month, the crop weights |
| [aggregation_scripts/pixel_spi/](aggregation_scripts/pixel_spi/README.md) | Fit SPI-1 per cell before admin averaging, with population or crop mask weights |
| [panel/](panel/README.md) | Old-panel climate matching and additional rainfall/wind measures |
| [diagnostics/](diagnostics/) | Country-series and input checks |
| [jobs/](jobs/README.md) | Sbatch arguments, parallel runs and logs |
