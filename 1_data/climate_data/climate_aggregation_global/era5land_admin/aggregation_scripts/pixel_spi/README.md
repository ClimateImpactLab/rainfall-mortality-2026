# Pixel SPI

The admin SPI in [panel/06_admin_drought_terms.R](../../panel/06_admin_drought_terms.R)
is fit on admin precip: daily ERA5-Land precip averaged to the admin unit with
pop weights, summed to months, then SPI per unit and calendar month.

The scripts here fit SPI on each ERA5-Land cell first and then average it to
admin units. The dry side, max(0, -SPI), is nonlinear, so the order matters. A
unit with a dry half and a wet half can have normal admin precip (admin SPI
near 0) while half its cells are dry. Each cell is also compared with its own
climate, instead of wet areas weighing more in an mm average.

Both ways can use population weights or the crop mask
([../crop_mask_weights/](../crop_mask_weights/README.md)), rainfed crop hectares in each cell.

SPI-1: how unusual a month's rain is for that place and calendar month,
compared with 1981-2010 (gamma fit, dry months counted apart). 0 = normal,
-1 = drier than about 84% of those months.

## The test

aggregation scripts were written as a test: does a crop-specific drought measure differ
from the current one? 
2 changes, one at a time (the 2 x 2 below):

- fit SPI on each cell instead of the admin unit
- and weight cells by rainfed crop area (MIRCA crop mask) instead of pop.


ran it for Brazil at first then Argentina and compared each version with
the current admin SPI within units (unit means removed):

- Brazil: the 4 versions are nearly the same series - within-unit
  correlation 0.9998 between admin and cell SPI, 0.995 between population
  and crop weights
- Argentina: where SPI is fit barely matters (0.98), the weights matter
  more (0.89-0.91 monthly, 0.93-0.94 annual), lowest in Patagonia and the
  Andes where there is little cropland. (that's because Argentina admin units are
  large in area compared to Brazil so more likely for cells values to have varying
  SPI values within the same unit)

Drought is spatially coherent at the size of most admin units: in a given
month the cells of a unit are about equally dry, so changing which cells
count (the weights) doesn't change much.

## When it matters

Only in large admin units, where cells within a unit can have different
weather in the same month (for ex Argentine provinces, large Amazon
municipalities). In small units every cell has about the same SPI, so pixel
SPI and crop weights just give very similar values to the current admin SPI.


  
## Scripts

| Script | What it does | Output |
|---|---|---|
| [01_cell_monthly_prcp.py](01_cell_monthly_prcp.py) | Monthly precip per cell, only the cells in the country's weights, one year per run | `cell_monthly_prcp/era5land_<country>_cell_prcp_<year>.parquet` |
| [02_cell_spi.py](02_cell_spi.py) | SPI-1 per cell and month, all years | `era5land_<country>_cell_spi01.parquet` |
| [03_aggregate_cell_spi.py](03_aggregate_cell_spi.py) | Cell SPI-1 to admin units, with population or crop weights | `era5land_<country>_<level>_cell_spi01_<weight>.csv` |
| [04_admin_spi.py](04_admin_spi.py) | Admin SPI-1 fit on admin precip averaged with population or crop weights | `era5land_<country>_<level>_admin_spi01_<weight>.csv` |

Together they give four versions of monthly SPI-1, one change at a time:

| | SPI fit on the admin unit | SPI fit on each cell |
|---|---|---|
| Pop weights | current admin SPI ([06](../../panel/06_admin_drought_terms.R)), or 04 with `pop` | 03 with `pop` |
| Crop mask weights | 04 with `crop_rainfed` | 03 with `crop_rainfed` |


01 also checks its cell totals against the admin precip: the
pop-weighted mean of the cell totals has to match `prcp_pop_p1` in the
admin monthly files of [02_aggregate_prcp_temp.py](../02_aggregate_prcp_temp.py).

03 and 04 take `--weight`:

- `pop`: the pop weights of [01_make_weights.py](../01_make_weights.py)
- `crop_rainfed`: rainfed hectares from the crop mask, mean over the 12
  months, the same weights in every month

A unit with no rainfed crop area is missing with the crop weights.

03 gives the admin unit's drought in two ways:

- `spi01_cell_mean` and `dry_of_mean` = max(0, -`spi01_cell_mean`): dry and wet
  cells offset each other
- `mean_dry` = mean of each cell's max(0, -SPI): dry cells count even when
  other cells in the unit are wet

The gap between `dry_of_mean` and `mean_dry` shows how much dry and wet cells
offset inside a unit.

## Run order

Submit from the climate aggregation folder, like the other jobs.
using Brazil as ex: 

```bash
cd /path/to/rainfall-mortality-2026/1_data/climate_data/climate_aggregation_global

# 1. Monthly precip per cell, one job per year
sbatch --array=1981-2025%20 era5land_admin/jobs/aggregation/pixel_spi/01_cell_monthly_prcp.sbatch BRA

# 2. SPI-1 per cell, after every year of step 1 has finished
sbatch era5land_admin/jobs/aggregation/pixel_spi/02_cell_spi.sbatch BRA

# 3. Cell SPI-1 to admin units, one job per set of weights
#    (crop_rainfed needs the crop mask first, see ../crop_mask_weights/)
sbatch era5land_admin/jobs/aggregation/pixel_spi/03_aggregate_cell_spi.sbatch BRA pop
sbatch era5land_admin/jobs/aggregation/pixel_spi/03_aggregate_cell_spi.sbatch BRA crop_rainfed

# 4. Admin SPI-1 on crop-weighted admin precip, after step 1 and the crop mask
sbatch era5land_admin/jobs/aggregation/pixel_spi/04_admin_spi.sbatch BRA crop_rainfed
```

Steps 2, 3 and 4 can wait on the steps before with `--dependency=afterok:JOB_ID`.

## Outputs

Under the country's climate folder:

```text
/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL/<COUNTRY>/pixel_spi/
├── cell_monthly_prcp/      monthly precip per cell, one file per year (mm)
├── era5land_<country>_cell_spi01.parquet
├── era5land_<country>_<level>_cell_spi01_<weight>.csv
└── era5land_<country>_<level>_admin_spi01_<weight>.csv
```

The cell files have one row per cell (`grid_row`, `grid_column` on the global
ERA5-Land grid, as in the weights) and one column per month (`YYYY-MM`). The
admin SPI files have one row per admin unit and month.

Logs are in `logs/era5land_admin/<COUNTRY>/pixel_spi/`.
