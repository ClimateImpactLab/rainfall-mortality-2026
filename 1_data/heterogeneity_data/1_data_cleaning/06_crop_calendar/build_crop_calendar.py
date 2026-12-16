#!/usr/bin/env python3
"""
# ----------------------------------------------------------------------------
build_crop_calendar.py

Builds the crop calendar of one country: for each admin unit and calendar
month, the share of the unit's rainfed crop area growing that month, relative
to the peak month.

    c_m = rainfed crop hectares growing in month m
          / rainfed crop hectares growing in the peak month

The hectares come from the crop mask (MIRCA2000 rainfed growing area per admin
unit, ERA5-Land cell and month, built in the climate aggregation code,
era5land_admin/aggregation_scripts/crop_mask_weights), summed over the unit's
cells. We build three calendars, one per crop group:
  - all: all rainfed crops except fodder grasses
  - annual: annual crops only, no perennials
  - staples6: the 6 staples of the ag paper
A unit with no area in a group gets 0 in every month.

See README.md for how the calendar is used and its caveats.

Output:
  06_crop_calendar/<COUNTRY>/current_boundaries/crop_calendar_<country>.csv
  one row per admin unit and calendar month, with crop_season_weight_all,
  crop_season_weight_annual and crop_season_weight_staples6
# ----------------------------------------------------------------------------
"""

# -----------------
# Packages
# -----------------

import argparse
from pathlib import Path

import pandas as pd

# read_admins() and the country settings come from the climate aggregation folder,
# so the admin units match the climate data and the mortality panel
from common import atomic_csv, read_admins, require
from settings import country, result_dir

OUTPUT_ROOT = Path("/project/cil/gcp/estimation/rainfall-mortality/heterogeneity_data/06_crop_calendar")

# The three crop groups: calendar name here -> group name in the crop mask's columns (for ex annual_ha_m01)
# The crop mask's "rainfed" group is called "all" here
GROUPS = {"all": "rainfed", "annual": "annual", "staples6": "staples6"}


# -----------------------------
# Hectares per unit and month
# -----------------------------


def unit_hectares(spec):
    # Crop mask hectares summed over each unit's cells: one row per unit, one column per group and calendar month
    path = result_dir(spec) / "crop_mask_weights" / f"era5land_{spec.code.lower()}_{spec.level}_cell_crop_weights_mirca2000.csv"
    require(path.is_file(), f"Missing crop mask, run crop_mask_weights/01_make_crop_mask_weights.py first: {path}")
    columns = [f"{group}_ha_m{month:02d}" for group in GROUPS.values() for month in range(1, 13)]
    crop = pd.read_csv(path, usecols=["region_id", *columns])
    return crop.groupby("region_id")[columns].sum()


def calendars(hectares):
    # c_m per unit, month and group: each month's hectares over the unit's peak month.
    # Long format, one row per unit and calendar month
    frames = []
    for name, group in GROUPS.items():
        months = hectares[[f"{group}_ha_m{month:02d}" for month in range(1, 13)]]
        months.columns = range(1, 13)
        peak = months.max(axis=1)
        # A unit with no area in a group has no peak, so it gets 0 in every month
        share = months.div(peak.where(peak > 0), axis=0).fillna(0)
        frames.append(share.stack().rename(f"crop_season_weight_{name}"))
    out = pd.concat(frames, axis=1)
    out.index.names = ["region_id", "month"]
    return out.reset_index()


def main():
    # Country code from settings.py, for ex --country BRA
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", required=True)
    spec = country(parser.parse_args().country)

    # Every admin unit of the current map
    admins = read_admins(spec).drop(columns=["geometry", "_longitude"])
    hectares = unit_hectares(spec)
    # Units with no crop area aren't in the crop mask, they get 0 hectares
    full = hectares.reindex(admins.region_id, fill_value=0)
    # Unit ids from the admin map, then one row per unit and calendar month
    out = admins.merge(calendars(full), on="region_id", validate="one_to_many")

    path = OUTPUT_ROOT / spec.code / "current_boundaries" / f"crop_calendar_{spec.code.lower()}.csv"
    atomic_csv(out, path)
    print(f"created {path}: {len(admins)} units, {len(hectares)} with rainfed crop area")
    # Median calendar across units, to see the season at a glance
    print(out.groupby("month")[[f"crop_season_weight_{g}" for g in GROUPS]].median().round(2).to_string())


if __name__ == "__main__":
    main()
