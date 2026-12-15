#!/usr/bin/env python3
"""
01_make_crop_mask_weights.py

How many hectares of rainfed crops grow in each ERA5-Land cell of each admin
unit, month by month, from MIRCA2000. Used to weight cells by crops instead of
pop when precip or SPI is averaged to admin units (../pixel_spi/).

MIRCA2000 (Portmann, Siebert and Doll 2010) gives, for each 5 arc-minute cell
(1/12 degree), crop and month, the hectares of the crop growing that month,
around 2000, rainfed and irrigated apart. Here rainfed hectares are summed
over three groups of crops:
  - rainfed: all 26 crop classes except fodder grasses
  - annual: the same without perennials (sugarcane, oil palm, citrus, date
    palm, grapes, cocoa, coffee, other perennials), which are in the ground
    all year and so flatten the season
  - staples6: the 6 crops of the ag paper (wheat, maize, rice, sorghum, 
    soybeans, cassava)
The SPI weights use rainfed. All 3 groups are used to build the crop calendar
(heterogeneity_data/1_data_cleaning/06_crop_calendar).

MIRCA cells (1/12 degree) and ERA5-Land cells (0.1 degree) don't line up, but
both are multiples of 1/120 degree. So each MIRCA cell is split into 10 x 10
sub-cells with 1/100 of its hectares each, and a sub-cell goes to the admin
unit and the ERA5-Land cell that contain its center.

Only the ERA5-Land cells in the unit's pop weights (01_make_weights.py) are
kept, so both weights use the same cells. The script prints the share of
hectares left out.

Inputs:
- MIRCA2000 rainfed monthly growing area grids
- the country's admin shapefile and the weights from 01_make_weights.py

Output:
- one CSV, one row per admin unit and cell with rainfed crops: the hectares
  growing each calendar month for each group, and the rainfed mean over the
  12 months

Example:
    python aggregation_scripts/crop_mask_weights/01_make_crop_mask_weights.py --country BRA
"""

# ----------------------
#  Package imports
# ----------------------

import argparse
import gzip
import sys

import numpy as np
import pandas as pd
from rasterio.features import geometry_mask
from rasterio.transform import Affine

from common import CheckError, atomic_csv, read_admins, read_grid, require
from settings import MIRCA_GROWING_AREA, climate_file, country, result_dir, weights_file


# MIRCA2000 global grid, 5 arc-minute, north to south and west to east
MIRCA_ROWS, MIRCA_COLS, MIRCA_STEP = 2160, 4320, 1 / 12

# MIRCA class numbers 1-26: 1 wheat, 2 maize, 3 rice, 7 sorghum, 8 soybeans,
# 11 cassava, 12 sugarcane, 14 oil palm, 18 citrus, 19 date palm, 20 grapes,
# 22 cocoa, 23 coffee, 24 other perennials, 25 fodder grasses
RAINFED = [code for code in range(1, 27) if code != 25]
PERENNIALS = [12, 14, 18, 19, 20, 22, 23, 24]
GROUPS = {
    "rainfed": RAINFED,
    "annual": [code for code in RAINFED if code not in PERENNIALS],
    "staples6": [1, 2, 3, 7, 8, 11],
}
SPLIT = 10  # sub-cells per MIRCA cell side, 1/120 degree
# One column per group and calendar month, for ex rainfed_ha_m01, annual_ha_m01
COLUMNS = [f"{group}_ha_m{month:02d}" for group in GROUPS for month in range(1, 13)]
MONTHS = COLUMNS[:12]  # the rainfed group


# ----------------------------------
# Options
# ----------------------------------


def arguments():
    # Country code from settings.py, for ex --country BRA
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", required=True)
    return parser.parse_args()


# ----------------------------------
# MIRCA rainfed area
# ----------------------------------


def mirca_rainfed(bounds):

    # Rainfed hectares per MIRCA cell and month over the country's box (one cell  margin), summed over the classes of each group
    # Shape rows x columns x 36: the 12 months of rainfed, then annual, then staples6
    left, bottom, right, top = bounds

    # MIRCA rows and columns of the country's box, with one cell margin
    r0 = max(int(np.floor((90 - top) / MIRCA_STEP)) - 1, 0)
    r1 = min(int(np.ceil((90 - bottom) / MIRCA_STEP)) + 1, MIRCA_ROWS)
    c0 = max(int(np.floor((left + 180) / MIRCA_STEP)) - 1, 0)
    c1 = min(int(np.ceil((right + 180) / MIRCA_STEP)) + 1, MIRCA_COLS)
    total = np.zeros((r1 - r0, c1 - c0, 12 * len(GROUPS)), dtype="float64")
    for code in RAINFED:
        path = MIRCA_GROWING_AREA / f"crop_{code:02d}_rainfed_12.flt.gz"
        with gzip.open(path, "rb") as file:
            grid = np.frombuffer(file.read(), dtype="<f4").reshape(MIRCA_ROWS, MIRCA_COLS, 12)
        part = grid[r0:r1, c0:c1]
        require(np.isfinite(part).all() and (part >= 0).all(), f"Invalid hectares in {path.name}")

        # Each class is read once and added to every group it belongs to
        for number, classes in enumerate(GROUPS.values()):
            if code in classes:
                total[:, :, 12 * number:12 * (number + 1)] += part
    return total, r0, c0


def unit_cells(geometry, area, r0, c0, grid):

    # Hectares of one unit in each ERA5-Land cell and month, from the sub-cells
    # whose centers fall inside the unit
    left, bottom, right, top = geometry.bounds

    # MIRCA rows and columns of the unit's box (one cell margin), within the country's box
    a0 = max(int(np.floor((90 - top) / MIRCA_STEP)) - 1 - r0, 0)
    a1 = min(int(np.ceil((90 - bottom) / MIRCA_STEP)) + 1 - r0, area.shape[0])
    b0 = max(int(np.floor((left + 180) / MIRCA_STEP)) - 1 - c0, 0)
    b1 = min(int(np.ceil((right + 180) / MIRCA_STEP)) + 1 - c0, area.shape[1])

    # Fine grid at 1/120 degree over the unit's box, 10 x 10 sub-cells per MIRCA cell
    step = MIRCA_STEP / SPLIT
    fine = Affine(step, 0, -180 + (c0 + b0) * MIRCA_STEP, 0, -step, 90 - (r0 + a0) * MIRCA_STEP)
    inside = geometry_mask([geometry.__geo_interface__], out_shape=((a1 - a0) * SPLIT, (b1 - b0) * SPLIT),
                           transform=fine, invert=True)
    sub_rows, sub_cols = np.nonzero(inside)
    if len(sub_rows) == 0:
        return None
    
    # Each sub-cell carries 1/100 of its MIRCA cell's hectares
    hectares = area[a0 + sub_rows // SPLIT, b0 + sub_cols // SPLIT] / SPLIT**2

    # Sub-cell centers, which decide the ERA5-Land cell
    latitude = fine.f - (sub_rows + 0.5) * step
    longitude = fine.c + (sub_cols + 0.5) * step
    rows, columns, on_grid = grid.point_indices(latitude, longitude)
    require(on_grid.all(), "Sub-cell outside the ERA5-Land grid")

    # Hectares per ERA5-Land cell and month, summed over its sub-cells
    frame = pd.DataFrame(hectares, columns=COLUMNS)
    frame["grid_row"], frame["grid_column"] = rows, columns
    frame = frame.groupby(["grid_row", "grid_column"], as_index=False)[COLUMNS].sum()

    # Annual and staples6 are part of rainfed, so a cell with no rainfed area has none
    return frame[frame[MONTHS].sum(axis=1) > 0]


def main():
    args = arguments()
    spec = country(args.country)

    # ERA5-Land grid, the country's admin units, MIRCA hectares over the country
    grid = read_grid(climate_file(spec, "tp_total", spec.grid_year))
    admins = read_admins(spec)
    area, r0, c0 = mirca_rainfed(admins.total_bounds)

    # Cells of each unit in the population weights, to keep the same cells
    weights = pd.read_csv(weights_file(spec), usecols=["region_id", "grid_row", "grid_column", "latitude", "longitude"])

    # Hectares of every unit, one unit at a time
    frames = []
    for unit in admins.itertuples(index=False):
        cells = unit_cells(unit.geometry, area, r0, c0, grid)
        if cells is not None:
            cells.insert(0, "region_id", unit.region_id)
            frames.append(cells)
    crop = pd.concat(frames, ignore_index=True)

    # Keep only cells in the population weights, and print how much area that leaves out
    crop = crop.merge(weights, on=["region_id", "grid_row", "grid_column"], how="left", indicator=True)
    outside = crop._merge == "left_only"
    total = crop[MONTHS].to_numpy().sum()
    print(f"hectares in cells outside the weights: {crop.loc[outside, MONTHS].to_numpy().sum() / total:.4%} "
          f"({outside.sum()} unit-cells), left out")
    crop = crop[~outside].drop(columns="_merge")

    # Unit ids from the shapefile, mean hectares over the year for the weights without calendar
    ids = pd.DataFrame(admins[["region_id", *spec.id_columns]])
    crop = ids.merge(crop, on="region_id")
    crop["rainfed_ha_mean"] = crop[MONTHS].mean(axis=1)
    columns = ["region_id", *spec.id_columns, "grid_row", "grid_column", "latitude", "longitude", *COLUMNS, "rainfed_ha_mean"]
    path = result_dir(spec) / "crop_mask_weights" / f"era5land_{spec.code.lower()}_{spec.level}_cell_crop_weights_mirca2000.csv"
    atomic_csv(crop[columns], path)
    print(f"created {path}: {crop.region_id.nunique()} of {len(admins)} units with rainfed crop area, {len(crop)} unit-cells")
    print("rainfed hectares by month, all units:")
    print(crop[MONTHS].sum().round(0).to_string())


if __name__ == "__main__":
    try:
        main()
    except CheckError as error:
        # Print failed checks clearly and make Slurm mark the job as failed
        print(f"CHECK FAILED: {error}", file=sys.stderr)
        raise SystemExit(2)
