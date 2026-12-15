#!/usr/bin/env python3
"""
# -----------------------------------------------------------------------------------------------------
03_aggregate_cell_spi.py

Cell SPI-1 from 02_cell_spi.py averaged to admin units, with one of 2 sets of cell weights:
  - pop: the population weights of 01_make_weights.py
  - crop_rainfed: rainfed crop hectares from the crop mask
    (../crop_mask_weights/01_make_crop_mask_weights.py), mean over the 12 months, the same
    weights in every month

Two ways to get an admin unit's drought from cell SPI:
  - spi01_cell_mean, then dry_of_mean = max(0, -spi01_cell_mean): dry and wet
    cells offset each other, as when SPI is fit on the admin unit
  - mean_dry = mean of each cell's max(0, -SPI): dry cells count even when
    other cells in the unit are wet
The gap between the two shows how much dry and wet cells offset inside a unit.

In a month where some of a unit's cells have no SPI, the weights of the other
cells are rescaled to sum to one, the same rule as 02_aggregate_prcp_temp.py.
A unit with no rainfed crop area is left missing.

Output: one CSV per weight, one row per admin unit and month, all years of the country

Example:
    python aggregation_scripts/pixel_spi/03_aggregate_cell_spi.py --country BRA --weight crop_rainfed
# ----------------------------------------------------------------------------------------------------
"""

# ----------------------
#  Package imports
# ----------------------

import argparse
import sys

import numpy as np
import pandas as pd
from scipy import sparse

from common import CheckError, atomic_csv, load_weights, read_grid, require
from settings import climate_file, country, result_dir


# ----------------------------------
# Options and weights
# ----------------------------------


def arguments():
    # Country code from settings.py and the cell weights, for ex --country BRA --weight pop
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", required=True)
    parser.add_argument("--weight", choices=["pop", "crop_rainfed"], default="pop")
    return parser.parse_args()


def crop_matrices(spec, admins, flat_indices, n_columns):
    # Admin x cell matrix of rainfed crop hectares, mean over the 12 months,
    # cells in the order of the population weights
    folder = result_dir(spec) / "crop_mask_weights"
    crop = pd.read_csv(folder / f"era5land_{spec.code.lower()}_{spec.level}_cell_crop_weights_mirca2000.csv",
                       dtype={column: "string" for column in spec.id_columns})
    # Position of each crop cell among the population weights cells
    flat = crop.grid_row.to_numpy() * n_columns + crop.grid_column.to_numpy()
    cell_number = np.searchsorted(flat_indices, flat)
    require((cell_number < len(flat_indices)).all() and (flat_indices[np.minimum(cell_number, len(flat_indices) - 1)] == flat).all(),
            "Crop weight cell not in the population weights")
    # Row of each unit, in the order of the admin summary
    admin_number = pd.Series(np.arange(len(admins)), index=admins.region_id).loc[crop.region_id].to_numpy()
    # Hectares as weights, the means below rescale them to sum to one
    return sparse.csr_matrix((crop.rainfed_ha_mean.to_numpy(), (admin_number, cell_number)),
                             shape=(len(admins), len(flat_indices)))


# ----------------------------------
# Cell SPI to admin units
# ----------------------------------


def admin_means(matrix, spi):
    # Weighted means over each unit's cells with SPI, for the cell SPI and for
    # its dry side max(0, -SPI).
    # The weight on cells with SPI is the denominator, so missing cells drop out.
    valid = np.isfinite(spi)
    denominator = np.asarray(matrix @ valid.astype(float))
    means = {}
    for name, values in (("spi01_cell_mean", spi), ("mean_dry", np.maximum(0, -spi))):
        numerator = np.asarray(matrix @ np.where(valid, values, 0))
        means[name] = np.full(numerator.shape, np.nan)
        np.divide(numerator, denominator, out=means[name], where=denominator > 0)
    # Dry side of the unit's mean SPI
    means["dry_of_mean"] = np.maximum(0, -means["spi01_cell_mean"])
    return means


def main():
    args = arguments()
    spec = country(args.country)

    # Population weights from 01_make_weights.py fix the cells and their order
    grid = read_grid(climate_file(spec, "tp_total", spec.grid_year))
    admins, flat_indices, matrices = load_weights(spec, grid)
    folder = result_dir(spec) / "pixel_spi"
    cells = pd.read_parquet(folder / f"era5land_{spec.code.lower()}_cell_spi01.parquet")
    require(
        np.array_equal(cells.grid_row * len(grid.longitude) + cells.grid_column, flat_indices),
        "Cell SPI cells differ from the weights",
    )
    # Cell x month SPI, then the unit x cell weights chosen by --weight
    spi = cells.drop(columns=["grid_row", "grid_column"])
    if args.weight == "pop":
        matrix = matrices["pop"]
    else:
        matrix = crop_matrices(spec, admins, flat_indices, len(grid.longitude))
    means = admin_means(matrix, spi.to_numpy())

    # One row per admin unit and month, units in the order of the admin summary
    n_months = spi.shape[1]
    frame = pd.DataFrame({
        "month": np.tile(spi.columns, len(admins)),
        "region_id": np.repeat(admins.region_id.to_numpy(), n_months),
    })
    for column in spec.id_columns:
        frame[column] = np.repeat(admins[column].to_numpy(), n_months)
    for name in ("spi01_cell_mean", "dry_of_mean", "mean_dry"):
        frame[name] = means[name].reshape(-1)

    # Where the file is saved, one file per weight
    path = folder / f"era5land_{spec.code.lower()}_{spec.level}_cell_spi01_{args.weight}.csv"
    atomic_csv(frame, path)
    print(f"created {path}: {len(admins)} units, {n_months} months")
    print(f"missing: {frame.spi01_cell_mean.isna().sum()} unit-months, "
          f"{frame.groupby('region_id').spi01_cell_mean.count().eq(0).sum()} units with no value in any month")


if __name__ == "__main__":
    try:
        main()
    except CheckError as error:
        # Print failed checks clearly and make Slurm mark the job as failed
        print(f"CHECK FAILED: {error}", file=sys.stderr)
        raise SystemExit(2)
