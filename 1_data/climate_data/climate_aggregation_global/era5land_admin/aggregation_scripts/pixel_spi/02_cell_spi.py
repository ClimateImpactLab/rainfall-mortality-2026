#!/usr/bin/env python3
"""
# ------------------------------------------------------------------------------
02_cell_spi.py

SPI-1 for every ERA5-Land cell and month, from the cell monthly precip of
01_cell_monthly_prcp.py.

SPI-1 is fit per cell and calendar month on 1981-2010:
  - share of months with zero precip
  - gamma fit by moments on the months with precip
  - probability capped at 1e-4 and 1 - 1e-4, so SPI stays within about +/-3.7
This is the same method as the monthly admin SPI in
panel/06_admin_drought_terms.R, only fit on each cell instead of each admin
unit.

Output: one parquet file, one row per cell, one column per month, for the
years built by 01_cell_monthly_prcp.py.

Example:
    python aggregation_scripts/pixel_spi/02_cell_spi.py --country BRA
# ------------------------------------------------------------------------------

"""

# ----------------------
#  Package imports
# ----------------------

import argparse
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import gamma, norm

from common import CheckError, require
from settings import country, result_dir

# Fit years for the gamma and zero share, and the cap on the probability
BASE = (1981, 2010)
P_MIN = 1e-4


# ----------------------------------
# Options and paths
# ----------------------------------


def arguments():
    # Country code from settings.py, for ex --country BRA
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", required=True)
    return parser.parse_args()


# ----------------------------------
# Monthly precip and SPI per cell
# ----------------------------------


def read_monthly(spec):
    # Cell x month table of precip (mm) for every year built by 01
    # The years are the ones in the 01 array, for ex 1950-2025 or 1981-2024
    # The fit needs all of 1981-2010, and the years have to follow each othe so a failed year in the array stops here
    # Every year has to list the same cells in the same order
    folder = result_dir(spec) / "pixel_spi" / "cell_monthly_prcp"
    prefix = f"era5land_{spec.code.lower()}_cell_prcp_"
    # Years from the file names, for ex era5land_bra_cell_prcp_2000.parquet gives 2000
    years = sorted(
        int(path.stem[len(prefix):]) for path in folder.glob(f"{prefix}*.parquet")
        if path.stem[len(prefix):].isdigit()
    )
    require(years, f"No cell precip in {folder}")
    require(years == list(range(years[0], years[-1] + 1)), f"Years missing between {years[0]} and {years[-1]}")
    require(years[0] <= BASE[0] and years[-1] >= BASE[1], f"Cell precip has to cover {BASE[0]}-{BASE[1]}")
    print(f"cell precip {years[0]}-{years[-1]}")
    # Read every year, then put the years side by side, one column per month
    frames = [pd.read_parquet(folder / f"{prefix}{year}.parquet") for year in years]
    cells = frames[0][["grid_row", "grid_column"]]
    for frame in frames[1:]:
        require(frame[["grid_row", "grid_column"]].equals(cells), "Cells differ across years")
    months = pd.concat([frame.drop(columns=["grid_row", "grid_column"]) for frame in frames], axis=1)
    return cells, months


def cell_spi(months):
    # Fit per cell and calendar month on 1981-2010, then apply the fit to every year
    # Zero share counts the base months with no precip out of all base months
    # Gamma shape = mean^2 / variance and scale = variance / mean, on the months with precip
    # A calendar month with fewer than two rainy base months has no gamma fit, so its SPI is missing in the months with precip
    # Year and calendar month of each column, from its name (YYYY-MM)
    year = months.columns.str[:4].astype(int)
    calendar_month = months.columns.str[5:7].astype(int)
    values = months.to_numpy()
    spi = np.full(values.shape, np.nan)
    for month in range(1, 13):
        columns = calendar_month == month
        # The 1981-2010 values of this calendar month, and the months with precip among them
        base = values[:, columns & (year >= BASE[0]) & (year <= BASE[1])]
        rainy = np.where(base > 0, base, np.nan)
        zero = (base <= 0).mean(axis=1, keepdims=True)
        # Cells without a fit give NaN here, which numpy warns about
        with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
            warnings.simplefilter("ignore", RuntimeWarning)
            mean = np.nanmean(rainy, axis=1, keepdims=True)
            variance = np.nanvar(rainy, axis=1, ddof=1, keepdims=True)
            x = values[:, columns]
            p = zero + (1 - zero) * gamma.cdf(x, mean ** 2 / variance, scale=variance / mean)
        # A month with no precip gets the zero share as its probability
        p = np.where(x <= 0, zero, p)
        # Cap the probability, then turn it into a standard normal value (the SPI)
        spi[:, columns] = norm.ppf(np.clip(p, P_MIN, 1 - P_MIN))
    return pd.DataFrame(spi, columns=months.columns)


def main():
    args = arguments()
    spec = country(args.country)
    cells, months = read_monthly(spec)
    spi = cell_spi(months)

    # Missing SPI comes from missing precip (masked cells) or from no gamma fit
    no_fit = spi.isna().to_numpy() & months.notna().to_numpy()
    print(f"{len(cells)} cells, {months.shape[1]} months")
    print(f"missing precip: {months.isna().to_numpy().sum()} cell-months")
    print(f"no gamma fit: {no_fit.sum()} cell-months in {no_fit.any(axis=1).sum()} cells")

    # One row per cell: global row and column, then SPI-1 for every month
    # Write through a temporary file, so a failed job leaves no half-written file
    path = result_dir(spec) / "pixel_spi" / f"era5land_{spec.code.lower()}_cell_spi01.parquet"
    temporary = path.with_suffix(".tmp.parquet")
    pd.concat([cells, spi], axis=1).to_parquet(temporary, index=False)
    temporary.replace(path)
    print(f"created {path}")


if __name__ == "__main__":
    try:
        main()
    except CheckError as error:
        # Print failed checks clearly and make Slurm mark the job as failed
        print(f"CHECK FAILED: {error}", file=sys.stderr)
        raise SystemExit(2)
