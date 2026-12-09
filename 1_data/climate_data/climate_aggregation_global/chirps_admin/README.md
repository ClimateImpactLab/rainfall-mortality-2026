# CHIRPS Admin Aggregation

Daily CHIRPS precip averaged to the admin units of the mortality panel, as a second precip source
next to ERA5-Land. CHIRPS is on a 0.05-degree grid.

2 things specific to CHIRPS:

- It covers 50S to 50N only. A unit with any population or land outside that band gets missing
  precip, even if most of it is inside (`coverage_status = outside_chirps` in the admin summary).
  For ex in France, Nord (0.1% of its population inside the band) and Somme (66%) are both missing.
- Some coastal or island cells have no value in the raw file (see Small Cells below).

As for ERA5-Land, precip powers are taken in each cell before averaging over the unit:

```text
daily cell precip -> precip, precip^2, ..., precip^5 -> admin average
```

So the heavy-rain cells keep their weight in the nonlinear terms.

## Inputs And Outputs

| | path |
|---|---|
| raw CHIRPS, daily | `/project/cil/gcp/climate/CHIRPS/Raw_NetCDF_p05deg_by_p05deg/PRCP` |
| LandScan 2011, population weights | `/project/cil/battuta_shares/gcp/social/sources/Landscan2011/RasterGISbinary/lspop2011.flt` |
| GPW 2010 land area points, area weights | `/project/cil/gcp/temp_data/gpw_2010_land_area_points` |
| weights | `climate_data/weights/landscan2011/CHIRPS/<COUNTRY>/` |
| precip, one file per year | `climate_data/CHIRPS/<COUNTRY>/daily/`, `monthly/`, `annual/` |

`climate_data` is `/project/cil/gcp/estimation/rainfall-mortality/climate_data`.

## Scripts

| file | what it does |
|---|---|
| [shapefiles_chirps.csv](shapefiles_chirps.csv) | one row per country map: shapefile, ID and name columns, ID widths, output subfolder, small-cell rules |
| [settings.py](settings.py) | reads that list, sets the years (1981-2025 for every country) and the paths |
| [common.py](common.py) | ID handling, shapefile and CHIRPS grid reading. Drops the BARMM zones for PHL and cuts Tierra del Fuego for ARG |
| [aggregation_scripts/01_make_weights.py](aggregation_scripts/01_make_weights.py) | weights of each CHIRPS cell in each admin unit: population (LandScan 2011) and area (GPW 2010 land area points), the same every year |
| [aggregation_scripts/02_aggregate_daily.py](aggregation_scripts/02_aggregate_daily.py) | daily CHIRPS to daily, monthly and annual files by admin unit |
| [aggregation_scripts/03_check_outputs.py](aggregation_scripts/03_check_outputs.py) | checks inputs, weights, rows, columns and missing annual precip |

The jobs are in [jobs/](jobs/). GPW is only used for land area here: each point is a GPW cell centre
with the land area of that cell.

## Countries

Every ERA5-Land country except Canada, most of its census divisions being north of 50N:

```text
ARG AUS BRA BWA CHL CHN COL CPV CRI ECU EU FRA IND JPN KOR MEX PER PHL RWA THA USA
```

A unit with any part outside 50S-50N has no CHIRPS:

- ARG: Tierra del Fuego and Santa Cruz
- CHL: 10 comunas in Magallanes
- CHN: 14 counties in the far north
- FRA: 6 northern departments
- USA: Alaska
- EU: 151 regions (UK, Ireland, Netherlands, Nordic and Baltic countries, most of Germany and Poland,
  the north of France, Belgium, Luxembourg and Czechia)

COL, ECU, PER, PHL and THA, rerun on new boundaries, write to a `current_boundaries` subfolder.

## Small Cells

2 separate cases:

- Small units with no CHIRPS cell centre inside: we use the cell that contains a point inside the
  unit (`uncovered_cell_rule = nearest_grid_cell`, BRA and CRI).
- Coastal or island cells with no value in the raw file: we copy the nearest cell with a value, up
  to 10 cells away (0.5 degrees, about 55 km, as for ERA5-Land), for BRA, COL and PHL
  (`masked_cell_rule = nearest_valid_cell`). Past that the cell stays missing, rainfall that far
  away says little about the unit. A unit with no cell left is missing, so Fernando de Noronha,
  San Andres, Providencia and Kalayaan have no CHIRPS, as in ERA5-Land.

## Run

From `climate_aggregation_global/`, with Colombia as an example:

```bash
cd /path/to/rainfall-mortality-2026/1_data/climate_data/climate_aggregation_global

weights_job=$(sbatch --parsable --array=0-19 chirps_admin/jobs/01_weights.sbatch COL 20)
sbatch --dependency=afterok:"$weights_job" chirps_admin/jobs/01_combine_weights.sbatch COL 20

sbatch --array=1981-2025 chirps_admin/jobs/02_daily.sbatch COL --overwrite
```

The weights work as for ERA5-Land: the admin units split in chunks to speed up the process, then
one job combines them and checks the country. `--parsable` keeps the number of the chunk job, and
`--dependency=afterok` makes the combine job wait until all the chunks are done. The year array
writes the daily, monthly and annual files of each year and checks them. Without `--overwrite`, the
combine job and the year array keep the files already on disk, so we add it when rerunning a country.

To check one country-year again:

```bash
/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python \
  chirps_admin/aggregation_scripts/03_check_outputs.py --country COL --year 2000
```

The logs go in `logs/chirps_admin/<COUNTRY>/` (weights in `weights/`), and we git ignore them.
