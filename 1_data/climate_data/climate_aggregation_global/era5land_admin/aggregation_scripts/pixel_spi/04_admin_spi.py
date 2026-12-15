#!/usr/bin/env python3
"""
# --------------------------------------------------------------------------------------------
04_admin_spi.py

Admin SPI-1 fit on the admin unit's monthly precip, with the cell weights
chosen by --weight, so the weights change while SPI stays fit at admin level.

Admin monthly precip = weighted mean of the cell totals from
01_cell_monthly_prcp.py:
  - pop: gives back prcp_pop_p1, so the SPI is the current admin SPI
  - crop_rainfed: precip on rainfed fields (crop mask, mean over the year)
If some of a unit's cells have no precip in a month, the other cells' weights
are rescaled to sum to one. A unit with no rainfed crop area is left missing.

SPI-1 is fit per unit and calendar month on 1981-2010, as in 02_cell_spi.py.

Output: one CSV per weight, one row per admin unit and month.

Example:
    python aggregation_scripts/pixel_spi/04_admin_spi.py --country BRA --weight crop_rainfed
# ---------------------------------------------------------------------------------------------
"""

# ----------------------
#  Package imports
# ----------------------

import argparse
import importlib
import sys

import numpy as np
import pandas as pd

from common import CheckError, atomic_csv, load_weights, read_grid, require
from settings import climate_file, country, result_dir

# Cell precip reader and SPI fit from 02, crop weight matrices from 03
cell_spi = importlib.import_module("aggregation_scripts.pixel_spi.02_cell_spi")
aggregate = importlib.import_module("aggregation_scripts.pixel_spi.03_aggregate_cell_spi")


def arguments():
    # Country code from settings.py and the cell weights, for ex --country BRA --weight crop_rainfed
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", required=True)
    parser.add_argument("--weight", choices=["pop", "crop_rainfed"], default="crop_rainfed")
    return parser.parse_args()


def admin_prcp(matrix, values):
    # Weighted mean of the cell totals over each unit's cells with precip that month
    valid = np.isfinite(values)
    denominator = np.asarray(matrix @ valid.astype(float))
    numerator = np.asarray(matrix @ np.where(valid, values, 0))
    prcp = np.full(numerator.shape, np.nan)
    np.divide(numerator, denominator, out=prcp, where=denominator > 0)
    return prcp


def main():
    args = arguments()
    spec = country(args.country)

    # Cells in the order of the population weights, as in 01 and 03
    grid = read_grid(climate_file(spec, "tp_total", spec.grid_year))
    admins, flat_indices, matrices = load_weights(spec, grid)
    cells, months = cell_spi.read_monthly(spec)
    require(
        np.array_equal(cells.grid_row * len(grid.longitude) + cells.grid_column, flat_indices),
        "Cell precip cells differ from the weights",
    )
    # Unit x cell weights chosen by --weight
    if args.weight == "pop":
        matrix = matrices["pop"]
    else:
        matrix = aggregate.crop_matrices(spec, admins, flat_indices, len(grid.longitude))

    # Admin monthly precip, then SPI-1 per unit and calendar month
    prcp = pd.DataFrame(admin_prcp(matrix, months.to_numpy()), columns=months.columns)
    spi = cell_spi.cell_spi(prcp)

    # One row per admin unit and month, units in the order of the admin summary
    n_months = prcp.shape[1]
    frame = pd.DataFrame({
        "month": np.tile(prcp.columns, len(admins)),
        "region_id": np.repeat(admins.region_id.to_numpy(), n_months),
    })
    for column in spec.id_columns:
        frame[column] = np.repeat(admins[column].to_numpy(), n_months)
    # Admin precip, SPI-1 and its dry side max(0, -SPI)
    frame["prcp"] = prcp.to_numpy().reshape(-1)
    frame["spi01"] = spi.to_numpy().reshape(-1)
    frame["dry"] = np.maximum(0, -frame.spi01)

    # Where the file is saved, one file per weight
    path = result_dir(spec) / "pixel_spi" / f"era5land_{spec.code.lower()}_{spec.level}_admin_spi01_{args.weight}.csv"
    atomic_csv(frame, path)
    print(f"created {path}: {len(admins)} units, {n_months} months")
    print(f"missing SPI: {frame.spi01.isna().sum()} unit-months, "
          f"{frame.groupby('region_id').spi01.count().eq(0).sum()} units with no value in any month")


if __name__ == "__main__":
    try:
        main()
    except CheckError as error:
        # Print failed checks clearly and make Slurm mark the job as failed
        print(f"CHECK FAILED: {error}", file=sys.stderr)
        raise SystemExit(2)
