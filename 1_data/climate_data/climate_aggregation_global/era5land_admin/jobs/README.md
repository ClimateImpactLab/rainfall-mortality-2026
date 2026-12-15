# ERA5-Land Slurm Jobs

The job files that run the aggregation scripts on RCC. The [main README](../README.md#run) has the
run order, with Brazil as an example. We submit from `climate_aggregation_global/`:

```bash
cd /path/to/rainfall-mortality-2026/1_data/climate_data/climate_aggregation_global
```

## Aggregation Jobs

The arguments come after the job file name. `COUNTRY` is a code in [settings.py](../settings.py), for
ex `BRA`.

| job | arguments | one task does |
| --- | --- | --- |
| [01_weights.sbatch](aggregation/01_weights.sbatch) | `COUNTRY N_CHUNKS` | one chunk of admin units |
| [01_combine_weights.sbatch](aggregation/01_combine_weights.sbatch) | `COUNTRY N_CHUNKS` | combines the chunks into the country's weights |
| [02_prcp_temp.sbatch](aggregation/02_prcp_temp.sbatch) | `COUNTRY` | one year (from `--array`), then checks it |
| [03_check_prcp_temp.sbatch](aggregation/03_check_prcp_temp.sbatch) | `COUNTRY YEAR` | checks one country-year again |
| [04_combine_prcp_temp.sbatch](aggregation/04_combine_prcp_temp.sbatch) | none | all countries' annual precip and temp, in one file |
| [05_annual_wind.sbatch](aggregation/05_annual_wind.sbatch) | `COUNTRY` | one year (from `--array`) |
| [06_combine_annual_wind.sbatch](aggregation/06_combine_annual_wind.sbatch) | none | all countries' annual wind, in one file |
| [07_daily_wind.sbatch](aggregation/07_daily_wind.sbatch) | `COUNTRY` | one year (from `--array`) |

## Resources

Each task gets the CPUs and memory below, so a 76-year array asks for 76 times that. Each country is
its own array, so several countries can run at the same time.

| job | CPUs | memory |
| --- | ---: | ---: |
| weights (chunk or combine) | 4 | 24G |
| precip and temp | 2 | 16G |
| annual wind | 2 | 16G |
| daily wind | 1 | 12G |

## Order

```text
weight chunks -> combine -> check the summary, land mask fallback if needed
                         -> precip and temp, by year
                         -> annual wind, by year
                         -> daily wind, by year (if needed)
```

## Other Jobs

- [fallback/](fallback/): the nearest-cell fix for units without climate, see the
  [cell_fallback README](../cell_fallback/README.md#run)
- [aggregation/crop_mask_weights/](aggregation/crop_mask_weights/): rainfed crop hectares per admin unit and cell, see
  the [crop mask README](../aggregation_scripts/crop_mask_weights/README.md#run)
- [aggregation/pixel_spi/](aggregation/pixel_spi/): SPI fit in each cell, with population or crop
  mask weights, see the [pixel SPI README](../aggregation_scripts/pixel_spi/README.md#run-order)
- [panel/](panel/): matching to the old panel IDs, and the extra rainfall and wind measures, see the
  [panel README](../panel/README.md)

## Logs

The jobs don't write `slurm-*.out` files. Each one writes its log, with start and end times, in the
code folder:

```text
logs/era5land_admin/<COUNTRY>/            precip and temp
logs/era5land_admin/<COUNTRY>/weights/
logs/era5land_admin/<COUNTRY>/wind/
logs/era5land_admin/<COUNTRY>/crop_mask_weights/
logs/era5land_admin/<COUNTRY>/pixel_spi/
logs/era5land_admin/combined/             the 2 combine jobs
```

except daily wind, in
`/project/cil/gcp/estimation/rainfall-mortality/climate_data/logs/era5land_admin/<COUNTRY>/daily_wind/`.

To see if every task of an array finished, we look at its exit codes (`0:0` when it went fine) and
memory used (`MaxRSS`):

```bash
sacct -j <job number> --format=JobID,State,Elapsed,ExitCode,MaxRSS
```

A failed task has its error in the `.err` log. We git ignore the log folders for obvious reasons.
