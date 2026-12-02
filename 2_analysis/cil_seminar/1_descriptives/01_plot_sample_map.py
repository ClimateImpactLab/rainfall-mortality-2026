#!/usr/bin/env python3
# ============================================================================
"""
01_plot_sample_map.py

Map of the mortality sample and its years, for the seminar slides.
Countries are coloured by group:
 - the Carleton et al. sample in blue (China only its surveillance counties,
   about 5% of the country, the rest in grey)
 - India in a lighter blue (no age groups)
 - the countries added since in orange
 - Egypt and Mauritius, cleaned but not yet in the estimates, in hatched orange
 - countries whose data are pending (South Africa, Morocco, Niger, Rwanda) in sand

Each country's admin units are drawn inside it (to show how fine the data
are), and a bar per country shows its years (Egypt and Mauritius noted as
not yet in the estimates).
Cabo Verde and Mauritius get a zoomed square, too small to see otherwise.
Robinson proj 

Inputs:
 - panel_update/combined_panel/01_panel_mortality.csv (countries, years)
 - World_Countries_Generalized (country outlines, 2-letter ISO)
 - admin_units_simplified.gpkg: every panel admin unit, stacked
   (1_data/admin_shapefiles)

Outputs (see --out below):
 - sample_map_2col.pdf: the map
 - sample_years_2col.pdf: the years per country, with the update of the
   Carleton et al. countries to 2024 hatched

Run from this folder, on a compute node (the admin maps are large):
  python 01_plot_sample_map.py
"""
# ============================================================================


import os
import sys

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch
from shapely.geometry import box


# -----------------------------
# Paths
# -----------------------------

# Mortality panel (which countries, which years), world country outlines,
# and every panel admin unit in one file
PANEL = "/project/cil/gcp/estimation/rainfall-mortality/mortality_data/annual/panel_update/combined_panel/01_panel_mortality.csv"
WORLD = "/project/cil/gcp/estimation/rainfall-mortality/era5land_domains/data/raw_shapefiles/World_Countries_Generalized/World_Countries_Generalized.shp"
ADMIN_UNITS = "/project/cil/gcp/estimation/rainfall-mortality/admin_shapefiles/admin_units_simplified.gpkg"
# Output folder (see ../paths.py)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from paths import out_dir  # noqa: E402
OUT_DIR = out_dir("descriptives")
# Robinson projection
PROJ = "+proj=robin"


# -----------------------------
# Sample groups and years
# -----------------------------

# Countries in the Carleton et al. sample, with Europe as one row (EUR)
CARLETON = ["BRA", "CHL", "CHN", "EUR", "FRA", "IND", "JPN", "MEX", "USA"]
# European countries in the panel, all drawn and counted as the Europe row
EUROPE = ["AUT", "BEL", "BGR", "CHE", "CYP", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "GBR", "GRC", "HRV", "HUN",
          "IRL", "ISL", "ITA", "LIE", "LTU", "LUX", "LVA", "MKD", "MLT", "MNE", "NLD", "NOR", "POL", "PRT", "ROU",
          "SVK", "SVN", "SWE", "TUR"]
# Carleton et al. countries are updated to 2024, except the USA and China
UPDATED_TO = 2024
NOT_UPDATED = ["USA", "CHN"]
# Countries with mortality data pending, outside the panel
PENDING = ["ZAF", "MAR", "NER", "RWA"]
# Brazil's Carleton et al. years end in 2010
CARLETON_END = 2010

# Egypt and Mauritius: cleaned, but not yet in the combined panel or the
# estimates: (panel, admin map). Their years and admin units are read from
# their own files, and they are hatched on the map
EXTRA = {
    "EGY": ("/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/0_data_cleaning/1_raw/Countries/New_Countries/EGY/Mortality/1_Clean/Final_Panel/EGY_mortality_population_adm1_year_agegroup.csv",
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/0_data_cleaning/1_raw/Countries/New_Countries/EGY/Shapefiles/0_Raw/geoBoundaries_2017_ADM1/geoboundaries_egy_adm1_2017_simplified.geojson"),
    "MUS": ("/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/0_data_cleaning/3_final/MUS/MUS_mortality_population_panel_adm2_year_agegroup.csv",
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/0_data_cleaning/1_raw/Countries/New_Countries/MUS/Shapefile/ADM2/MUS_adm2_units.shp"),
}


# -----------------------------
# Map layout and labels
# -----------------------------

# Zoomed squares: lon/lat box of the place, and where the square sits on the
# map (axes fraction)
ZOOMS = {"Cabo Verde": ((-25.6, -22.5, 14.7, 17.4), (0.37, 0.53, 0.08, 0.12)),
         "Mauritius": ((57.25, 57.85, -20.6, -19.9), (0.61, 0.21, 0.07, 0.12))}

# Country names shown next to the bars of the timeline
NAMES = {"ARG": "Argentina", "AUS": "Australia", "BRA": "Brazil", "BWA": "Botswana", "CAN": "Canada", "CHL": "Chile",
         "CHN": "China", "COL": "Colombia", "CPV": "Cabo Verde", "CRI": "Costa Rica", "ECU": "Ecuador", "EUR": "Europe",
         "FRA": "France", "IND": "India", "JPN": "Japan", "KOR": "South Korea", "MEX": "Mexico", "PER": "Peru",
         "PHL": "Philippines", "THA": "Thailand", "USA": "United States", "EGY": "Egypt", "MUS": "Mauritius"}

# The world outlines use 2-letter ISO codes, the panel 3-letter ones
ISO2 = {"AR": "ARG", "AU": "AUS", "BR": "BRA", "BW": "BWA", "CA": "CAN", "CL": "CHL", "CN": "CHN", "CO": "COL",
        "CV": "CPV", "CR": "CRI", "EC": "ECU", "FR": "FRA", "IN": "IND", "JP": "JPN", "KR": "KOR", "MX": "MEX",
        "PE": "PER", "PH": "PHL", "TH": "THA", "US": "USA", "AT": "AUT", "BE": "BEL", "BG": "BGR", "CH": "CHE",
        "CY": "CYP", "CZ": "CZE", "DE": "DEU", "DK": "DNK", "ES": "ESP", "EE": "EST", "FI": "FIN", "GB": "GBR",
        "GR": "GRC", "HR": "HRV", "HU": "HUN", "IE": "IRL", "IS": "ISL", "IT": "ITA", "LI": "LIE", "LT": "LTU",
        "LU": "LUX", "LV": "LVA", "MK": "MKD", "MT": "MLT", "ME": "MNE", "NL": "NLD", "NO": "NOR", "PL": "POL",
        "PT": "PRT", "RO": "ROU", "SK": "SVK", "SI": "SVN", "SE": "SWE", "TR": "TUR",
        "ZA": "ZAF", "MA": "MAR", "NE": "NER", "RW": "RWA", "EG": "EGY", "MU": "MUS"}

# One colour per group, India apart (no age groups)
CARLETON_COL, INDIA_COL, NEW_COL = "#2072b1", "#8cc4e8", "#f4821d"
# Sand for pending countries, apart from the grey of countries with no data
PENDING_COL = "#E2CFAF"
NO_DATA_COL = "#ECECEC"


# -----------------------------
# Colours and years per country
# -----------------------------

def colour(row):
    """Colour of a country row: India, the rest of the Carleton et al. sample, or new."""
    # India first: it's in the Carleton et al. sample but gets its own lighter
    # blue (no age groups)
    if row == "IND":
        return INDIA_COL
    # Every other Carleton et al. country (Europe as one row) in blue, the
    # countries added since in orange
    return CARLETON_COL if row in CARLETON else NEW_COL


def sample_years():
    """Start and end year per country (Europe as one row), and the end after the update."""
    # First and last year of each country in the combined panel
    p = pd.read_csv(PANEL, usecols=["iso", "year"], dtype={"iso": str})
    y = p.groupby("iso").year.agg(["min", "max"]).reset_index()

    # Egypt and Mauritius: years from their own panels
    for iso, (panel, _) in EXTRA.items():
        e = pd.read_csv(panel, usecols=["year"])
        y = pd.concat([y, pd.DataFrame({"iso": [iso], "min": [e.year.min()], "max": [e.year.max()]})])

    # European countries merged into one Europe row, from the earliest start
    # to the latest end
    y["row"] = y.iso.where(~y.iso.isin(EUROPE), "EUR")
    y = y.groupby("row").agg(start=("min", "min"), end=("max", "max")).reset_index()

    # Carleton et al. countries: the update runs to 2024 (Brazil's is in the
    # panel, USA and China are not updated)
    carl = y.row.isin(CARLETON)
    y["end_updated"] = y.end.where(~carl | y.row.isin(NOT_UPDATED), UPDATED_TO)
    # Brazil's bar ends at its Carleton et al. years, its later panel years
    # show as the update
    y.loc[y.row == "BRA", "end"] = CARLETON_END
    y["name"] = y.row.map(NAMES)

    # Order of the bars: new countries on top, then the Carleton et al.
    # sample, latest start first in each
    return y.assign(carl=carl).sort_values(["carl", "start"], ascending=[True, False]).reset_index(drop=True)


# -----------------------------
# Admin units
# -----------------------------

def admin_units():
    """Admin unit boundaries of every country in the panel, simplified, in lon/lat."""
    # Every panel admin unit, already stacked and simplified in one file, the
    # same maps used to aggregate the climate data (1_data/admin_shapefiles)
    parts = [gpd.read_file(ADMIN_UNITS)[["iso", "geometry"]]]

    # Egypt and Mauritius: admin units from their own maps
    for iso, (_, shp) in EXTRA.items():
        g = gpd.read_file(shp)
        g = (g.set_crs(4326) if g.crs is None else g.to_crs(4326))[["geometry"]]
        parts.append(g.assign(iso=iso))

    # All countries together, cut at 58S and 84N like the world map
    a = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), geometry="geometry", crs=4326)[["iso", "geometry"]]
    return a.clip(box(-180, -58, 180, 84))


# -----------------------------
# Figures
# -----------------------------

def draw_map(world_ll, units_ll):
    """Each country in its group colour, admin units inside, Robinson, zoomed squares for small islands."""
    world, units = world_ll.to_crs(PROJ), units_ll.to_crs(PROJ)
    fig, ax = plt.subplots(figsize=(11, 5.4))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)

    # Countries in their group colour, admin unit borders as thin white lines
    world.plot(ax=ax, color=world.color, edgecolor="white", linewidth=0.3)
    # China: only its surveillance counties are in the panel, so only they are
    # coloured (the rest of the country stays grey)
    units[units.iso == "CHN"].plot(ax=ax, color=CARLETON_COL, linewidth=0)
    # Egypt and Mauritius: cleaned but not yet in the estimates, hatched
    world[world.iso3.isin(EXTRA)].plot(ax=ax, facecolor="none", edgecolor="white", hatch="//////", linewidth=0)
    # The unit borders as an image layer, which keeps the PDF small
    units.boundary.plot(ax=ax, color="white", linewidth=0.05, alpha=0.7, rasterized=True)
    ax.axis("off")

    # Zoomed squares for Cabo Verde and Mauritius, drawn in lon/lat
    for name, (bb, pos) in ZOOMS.items():
        z = ax.inset_axes(pos)
        w = world_ll.clip(box(bb[0], bb[2], bb[1], bb[3]))
        w.plot(ax=z, color=w.color, edgecolor="white", linewidth=0.3)
        # Hatched in the square too (Mauritius), only if the square has one
        if w.iso3.isin(EXTRA).any():
            w[w.iso3.isin(EXTRA)].plot(ax=z, facecolor="none", edgecolor="white", hatch="//////", linewidth=0)
        units_ll.clip(box(bb[0], bb[2], bb[1], bb[3])).boundary.plot(ax=z, color="white", linewidth=0.3)
        z.set_xlim(bb[0], bb[1])
        z.set_ylim(bb[2], bb[3])
        z.set_xticks([])
        z.set_yticks([])
        for sp in z.spines.values():
            sp.set_color("#999999")
            sp.set_linewidth(0.6)
        z.set_title(name, fontsize=8, pad=2, color="#555555")

    # Legend: the groups (Egypt and Mauritius hatched), left of and below
    # Patagonia
    ax.legend(handles=[Patch(color=CARLETON_COL), Patch(color=INDIA_COL), Patch(color=NEW_COL),
                       Patch(facecolor=NEW_COL, hatch="//////", edgecolor="white"), Patch(color=PENDING_COL)],
              labels=["Carleton et al. sample\n(China: surveillance counties)", "India (Carleton et al. sample, no age groups)", "New countries",
                      "New countries, not yet in the estimates:\nEgypt, Mauritius",
                      "data pending:\nSouth Africa, Morocco, Niger, Rwanda"],
              handlelength=2.2, handletextpad=0.8,
              loc="lower left", bbox_to_anchor=(-0.03, -0.07), frameon=False, fontsize=10)
    # No white margin, so the map fills the slide
    fig.savefig(f"{OUT_DIR}/sample_map_2col.pdf", dpi=600, bbox_inches="tight", pad_inches=0.02)


def draw_years(y):
    """One bar per country: years in the panel, the update hatched."""
    fig, ax = plt.subplots(figsize=(11, 5.4))
    fig.subplots_adjust(left=0.04, right=0.86, top=0.97, bottom=0.2)

    # One bar per country for its years in the panel, then the update to 2024
    # hatched on top
    for i, r in y.iterrows():
        c = colour(r.row)
        ax.barh(i, r.end - r.start, left=r.start, height=0.62, color=c)
        if r.end_updated > r.end:
            ax.barh(i, r.end_updated - r.end, left=r.end, height=0.62, color=c, alpha=0.75, hatch="////",
                    edgecolor="white", linewidth=0)
            ax.text(r.end_updated + 0.6, i, "updated", va="center", fontsize=7, color=c)
        # USA and China: not updated, flagged at the end of the bar
        elif r.row in NOT_UPDATED:
            ax.text(r.end + 0.6, i, "update pending", va="center", fontsize=7, color="#888888", fontstyle="italic")
        # Egypt and Mauritius: cleaned but not yet in the estimates, noted left of
        # the bar (the end of the bar is next to the country names)
        elif r.row in EXTRA:
            ax.text(r.start - 0.6, i, "not yet in the estimates", va="center", ha="right", fontsize=7, color="#888888", fontstyle="italic")

    # Country names on the right, years 1955-2032 along the bottom
    ax.set_yticks(range(len(y)))
    ax.set_yticklabels(y.name, fontsize=11)
    ax.yaxis.tick_right()
    ax.invert_yaxis()
    ax.set_xlim(1955, 2032)
    ax.tick_params(axis="x", labelsize=10)
    ax.grid(axis="x", color="#EEEEEE")
    ax.set_axisbelow(True)
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)

    # Legend under the bars, and a note on the update
    ax.legend(handles=[Patch(color=CARLETON_COL), Patch(facecolor=CARLETON_COL, hatch="////", edgecolor="white"),
                       Patch(color=INDIA_COL), Patch(color=NEW_COL)],
              labels=["Carleton et al. sample", "updated to 2024", "India (no age groups)", "New countries"],
              handlelength=2.2, handletextpad=0.8,
              loc="upper left", bbox_to_anchor=(0, -0.08), frameon=False, fontsize=10, ncol=4)
    fig.text(0.04, 0.02, "Hatched: years added by updating the Carleton et al. countries to 2024. "
             "Update pending: USA (data requested), China (in progress).", fontsize=7.5, color="#666666")
    fig.savefig(f"{OUT_DIR}/sample_years_2col.pdf")


# -----------------------------
# Main
# -----------------------------

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    y = sample_years()

    # World outlines, without overseas territories drawn as separate countries
    # and without Antarctica
    world = gpd.read_file(WORLD).to_crs(4326)
    world = world[~world.COUNTRY.isin(["French Guiana", "Guadeloupe", "Martinique", "Reunion", "Mayotte", "Antarctica"])]
    world["iso3"] = world.ISO.map(ISO2)
    world["row"] = world.iso3.map(lambda i: "EUR" if i in EUROPE else i)

    # Countries in the sample get their group colour, pending ones sand, the
    # rest grey
    world["color"] = [colour(r) if r in set(y.row) else NO_DATA_COL for r in world.row]
    world.loc[world.iso3.isin(PENDING), "color"] = PENDING_COL
    # China grey as a country, its panel counties are drawn on top
    world.loc[world.iso3 == "CHN", "color"] = NO_DATA_COL

    # The two figures for the slides
    draw_map(world.clip(box(-180, -58, 180, 84)), admin_units())
    draw_years(y)
    print(y[["row", "start", "end", "end_updated"]].to_string(index=False))
    print(f"created {OUT_DIR}/sample_map_2col.pdf and sample_years_2col.pdf")


if __name__ == "__main__":
    main()
