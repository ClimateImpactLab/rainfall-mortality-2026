#!/usr/bin/env python3
"""
# -----------------------------------------------------------------------------------------
01_cell_monthly_prcp.py

Monthly precip totals for each ERA5-Land grid cell, one year per run.

The admin SPI is fit on the admin unit's monthly precip from
02_aggregate_prcp_temp.py (each day averaged over the unit's cells, then
summed to months). Fitting SPI on each cell instead needs a monthly series
per cell, which the main scripts don't write.

this script reads the same monthly global tp_total files as 02_aggregate_prcp_temp.py
and keeps every cell in the country's weights from 01_make_weights.py.
A month is kept only when every day is present.

Inputs:
- monthly global ERA5-Land tp_total NetCDF files
- admin-grid weights from 01_make_weights.py

Output:
- one parquet file per year, one row per grid cell, one column per month

Example:
    python aggregation_scripts/pixel_spi/01_cell_monthly_prcp.py --country BRA --year 2000
# ----------------------------------------------------------------------------------------
"""


# ----------------------
#  Package imports
# ----------------------

import argparse

import sys

import numpy as np
import pandas as pd
from netCDF4 import Dataset

from common import (
    CheckError,
    cell_window,
    load_weights,
    month_dates,
    read_cells_window,
    read_grid,
    require,
)
from settings import climate_file, country, monthly_climate_file, result_dir


# --------------------------
# Options and paths
# --------------------------


def arguments():
    # Country code from settings.py and the year to build, for ex --country BRA --year 2000
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", required=True)
    parser.add_argument("--year", type=int, required=True)
    return parser.parse_args()


def output_path(spec, year):
    # One file per year, next to the country's daily, monthly and annual folders
    folder = result_dir(spec) / "pixel_spi" / "cell_monthly_prcp"
    return folder / f"era5land_{spec.code.lower()}_cell_prcp_{year}.parquet"


# ------------------------------
# Monthly totals per cell
# ------------------------------


def month_totals(year, grid, flat_indices):
    # Sum each cell's daily precip (mm) over the month
    # A missing day leaves the month missing, so only complete months are kept
    # Read only the box around the country's cells, not the whole globe
    window = cell_window(flat_indices, grid)
    totals = np.full((len(flat_indices), 12), np.nan)
    for month in range(1, 13):
        # One global file per month, one layer per day
        path = monthly_climate_file("tp_total", year, month)
        require(path.is_file(), f"Missing input: {path}")
        with Dataset(path) as data:
            # The weights store cells by row and column, so the file has to be on the same global grid
            require(
                np.allclose(data.variables["latitude"][:], grid.latitude)
                and np.allclose(data.variables["longitude"][:], grid.longitude),
                f"Grid differs from the weights grid: {path}",
            )
            # Daily precip in mm, then the days of this month in the file
            require(data.variables["tp_total"].units == "mm", f"Unexpected units: {path}")
            days = month_dates(data, year, month)
            daily = read_cells_window(data.variables["tp_total"], 0, len(days), *window)
        # Precip can't be negative (a tiny margin for float rounding)
        require(np.nanmin(daily) >= -1e-7, f"Negative precipitation in {path}")
        totals[:, month - 1] = daily.sum(axis=0)
        print(f"{year}-{month:02d} done", flush=True)
    return totals


def main():
    args = arguments()
    spec = country(args.country)
    # The year has to be one of the country's climate years in settings.py
    require(spec.first_year <= args.year <= spec.last_year, "Year is outside the country's range")

    # Cells come from the admin weights, in the order load_weights gives them,
    # so every later script lines up the same cells
    grid = read_grid(climate_file(spec, "tp_total", spec.grid_year))
    _, flat_indices, _ = load_weights(spec, grid)
    totals = month_totals(args.year, grid, flat_indices)

    # One row per cell: global row and column, then the 12 monthly totals in mm
    frame = pd.DataFrame(totals, columns=[f"{args.year}-{m:02d}" for m in range(1, 13)])
    frame.insert(0, "grid_row", flat_indices // len(grid.longitude))
    frame.insert(1, "grid_column", flat_indices % len(grid.longitude))
    # Write through a temporary file, so a failed job leaves no half-written file
    path = output_path(spec, args.year)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp.parquet")
    frame.to_parquet(temporary, index=False)
    temporary.replace(path)
    print(f"created {path}: {len(frame)} cells, {np.isnan(totals).sum()} missing cell-months")


if __name__ == "__main__":
    try:
        main()
    except CheckError as error:
        # Print failed checks clearly and make Slurm mark the job as failed
        print(f"CHECK FAILED: {error}", file=sys.stderr)
        raise SystemExit(2)
