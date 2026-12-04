# Panel Climate Files

These scripts prepare already-aggregated ERA5-Land admin climate files for the
old mortality panel merge, the final mortality panel build, and rain/wind
overlap checks.

This folder does not aggregate raw rasters or NetCDFs. The daily and annual
admin climate files already exist before these scripts run.

This folder has five separate parts:

1. `00`-`02` add annual ERA5-Land precipitation and temperature to a copy of
   the old Carleton-style global mortality panel through 2010.
2. `03` builds long-run admin extreme-rain variables that are read later by
   [1_data/panel_build](../../../../panel_build).
3. `04`-`05` build daily rain/wind overlap event files that are read later by
   [1_data/panel_build](../../../../panel_build).
4. `06` builds annual drought terms. [1_data/panel_build](../../../../panel_build)
   runs its functions on the panel's own admin units.
5. `07` builds annual counts of locally extreme rain days (days above each
   region's own percentile and return-level thresholds). Read by the
   vulnerability-index pipeline (`2_analysis/index`, hazard `precip_rel`), not by
   the panel build.

Wind controls in the final panel come from
[1_data/panel_build/scripts/2e_add_wind.R](../../../../panel_build/scripts/2e_add_wind.R).
That script reads the annual wind file from the wind aggregation code, not the
rain/wind event files made here.

## Old-Panel ERA5-Land Merge

These scripts write a copy of the old global mortality panel with annual
ERA5-Land precipitation and temperature variables added.

[00_export_panel_ids.do](00_export_panel_ids.do)

Reads the old global mortality panel and exports the admin-year IDs that need
ERA5-Land climate values:

```text
iso x adm1_id x adm2_id x year
```

The export is limited to years through 2010 to match the old Carleton-style
panel period. This script only writes the admin-year ID data. It does not merge
climate data.

[01_link_panel_climate.py](01_link_panel_climate.py)

Links already-aggregated annual ERA5-Land climate data to the old-panel admin
IDs from `00_export_panel_ids.do`.

It writes the annual climate file used by the old-panel Stata merge:

```text
era5land_global_panel_annual.csv
era5land_global_panel_annual.dta
```

It also writes audit files:

```text
era5land_to_global_panel_crosswalk.csv
era5land_old_panel_link_review.xlsx
```

The crosswalk links ERA5-Land admin regions to the IDs used in the old panel.
Numeric IDs are allowed to differ only by leading zeros, while text IDs must
match exactly. India is matched through the 1961 district crosswalk. Alaska
uses the old panel's historical county merges. Regions outside the old panel
are listed as unmatched.

The review workbook has four sheets:

```text
xwalk
counts
cover
missing
```

`xwalk` repeats the crosswalk for inspection. `counts` gives matched and
not-in-panel counts by climate country. `cover` summarizes old-panel
admin-year climate coverage by ISO. `missing` lists old-panel admin-years with
no ERA5-Land values.

Only population-weighted annual precipitation and temperature variables are
written for the old-panel merge.

[02_add_era5land_to_old_panel.do](02_add_era5land_to_old_panel.do)

Opens the old global mortality panel through 2010 and merges in:

```text
era5land_global_panel_annual.dta
```

It writes a new copy of the old panel with ERA5-Land precipitation and
temperature variables added. It does not overwrite the original old mortality
panel.

Run order:

1. `00_export_panel_ids.do`
2. [01_link_panel_climate.py](01_link_panel_climate.py)
3. `02_add_era5land_to_old_panel.do`

## Final-Panel Extreme-Rain Variables

[03_admin_precip_exposure.py](03_admin_precip_exposure.py)

Builds long-run admin extreme-rain variables from existing daily admin
precipitation files. This is the “days above rainfall thresholds” file.

For each admin region and year, it calculates:

```text
days above 50 mm
days above 100 mm
days above 150 mm
days above 200 mm
annual maximum daily precipitation
annual 99th percentile daily precipitation
```

Then it averages those annual values across available years. The combined
long-run output is:

```text
era5land_admin_precip_exposure_static.csv
```

That long-run file is read by:

```text
1_data/panel_build/scripts/2d_add_precip_extremes.R
```

and merged into the final panel.

The script also writes annual and coverage files.

## Rain/Wind Overlap Checks

These files check whether very rainy admin-days also have high all-weather
ERA5-Land wind. They write event-level data. The admin-year variables used in
the mortality panel are added later by:

```text
1_data/panel_build/scripts/2f_add_rain_wind_overlap.R
```

[04_rain_wind_events.py](04_rain_wind_events.py)

Finds admin-days where population-weighted daily precipitation is at least
100 mm.

For those rainy admin-days only, it reads all-weather ERA5-Land wind and adds:

```text
same-day wind
maximum wind over t-1, t, and t+1
```

The plus/minus 1 day window allows rain and wind from the same storm to fall on
nearby recorded dates.
This is all-weather ERA5-Land wind, not tropical cyclone track exposure.

[05_combine_rain_wind_events.py](05_combine_rain_wind_events.py)

Stacks the country-level rain/wind event files from
[04_rain_wind_events.py](04_rain_wind_events.py)
and writes event examples and threshold summaries:

```text
top rain events
top rain plus high wind events
high rain without high wind events
summary by 100 / 200 / 300 mm rain thresholds
```

These files answer one question: do very rainy admin-days often overlap with
high all-weather ERA5-Land wind?

## Drought Terms

[06_admin_drought_terms.R](06_admin_drought_terms.R)

Builds annual drought terms from existing monthly admin precipitation files.
The SPI is fit on 1981-2010, separately for each admin region (and each
calendar month for the monthly SPI).

For each admin region and year, it calculates:

```text
spi12_dry   dry side of the SPI of the January-December total
dry_wsum    monthly SPI dry side summed over the year, weighted by each
            month's usual share of annual rainfall
dry_sum     same, unweighted
mckee       McKee drought magnitude (months in drought events)
spi12_dry_roll30   spi12_dry against the 30 years before instead of 1981-2010
```

For spi12_dry_roll30, each year's total is compared with the 30 years before
in the same region, so "normal" moves with the climate. The first 30 years of
data (1950-1979) have no full history and use those 30 years as their
baseline.

For mckee, a drought event is a run of dry months (SPI below 0) with at least
one month at -1 or lower. Every month in an event adds how dry it was (-SPI),
summed over the year. Dry months outside an event count 0.

Plus, for the drought x normal temp regs
(`2_analysis/drought/global_annual/04_temp_interaction_regs.R`), with the
normal temp of a month = the average temp of that calendar month in that
region, in C, over the 30 years before (rolling, all earlier years since 1950
if fewer, at least 15) or 1981-2010 (fixed):

```text
dry_x_normal_rolling   monthly SPI dry side x the month's rolling normal, summed over the year
dry_x_normal_fixed     same with the fixed normal
normal_rolling         the year's average of the monthly rolling normals
normal_fixed           the year's average of the monthly fixed normals (the region's average temp)
```

Years with missing months are dropped. COL, ECU, PER and PHL have climate for
two versions of their admin units, and `boundaries` at the top of the script
picks the one the mortality panel uses (`old_boundaries` or
`current_boundaries`). Run directly, the script writes:

```text
era5land_admin_drought_annual.csv
```

That file is read by the Brazil annual drought scripts
(`2_analysis/drought/brazil/annual/`). The panel build
(`1_data/panel_build/scripts/2g_add_drought_terms.R`) doesn't read it: it
sources the script and runs the same functions on the panel's own admin
units, for ERA5-Land and CHIRPS, then adds last year's and next year's
terms.

Run from this folder:

```bash
srun --account=cil --partition=cil --mem=48G \
  /project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript 06_admin_drought_terms.R
```

## Locally Extreme Rain Days

[07_daily_rain_extremes.R](07_daily_rain_extremes.R)

Annual counts of locally extreme rain days per climate admin region and year,
1950-2025, from the daily admin files (`prcp_pop_p1`, the population-weighted
mean daily rain of the region; no grid cells). Thresholds are each region's own,
from 1981-2010:

```text
days_gt_p95, _p99, _p999     days above the region's 95th / 99th / 99.9th
                             percentile of daily rain (all days)
  ..._f10, ..._f20           same, counting a day only if also above 10 / 20 mm
days_gt_rl2, _rl5, _rl10     days above the region's 1-in-2 / 5 / 10-year daily
                             rain (quantiles 0.5 / 0.8 / 0.9 of its annual maxima)
prcp_total_mm                sum of daily rain (equals the panel's prcp_poly_1)
```

Counts are NA in years with a missing day. The folder list is
`shapefiles_current.csv` (without RWA), as the panel uses. The combine step adds
the panel `admin_code` the way `1_data/panel_build/climate_inputs.R` does (old-panel
countries through the ERA5-Land crosswalk, new countries through
`country_files.csv`) and checks the annual totals against the precip regression
panel. It writes, in `ERA5-LAND-GLOBAL/combined/daily_rain_extremes/`:

```text
era5land_daily_rain_extremes_annual.csv       region x year (~130 MB)
era5land_daily_rain_extremes_thresholds.csv   region: the thresholds
era5land_daily_rain_extremes_coverage.csv     country x year: files read, regions
```

Per-country files go to `/scratch/midway3/$USER/vulnerability_index/daily_extremes/by_country/`.
Needs R with data.table. Run from the repo root (one task per country, then the
combine; Brazil is the largest, ~15 minutes and ~6 GB):

```bash
export RSCRIPT=/path/to/Rscript
sbatch 1_data/climate_data/climate_aggregation_global/era5land_admin/jobs/panel/10_daily_rain_extremes_by_country.sbatch
sbatch --dependency=afterok:<jobid> 1_data/climate_data/climate_aggregation_global/era5land_admin/jobs/panel/11_combine_daily_rain_extremes.sbatch
```
