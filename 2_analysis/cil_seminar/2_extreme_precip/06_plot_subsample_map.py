# ===============================================================================
# Map of the 3 nested profiles of poor, dense, urban and wet places
# (profiles 2, 12 and 16 of 03_regs.R --groups=subsample --version=grid_density,
# shown as profiles 1, 2 and 3), on the admin units of the panel.
# Profile 2 is the Wet Urban Poor profile.
# Profile 3, the strictest, is darkest.  Zoomed boxes on every country with profile
# units, with the number of profile admin units in each.
# With --only=2, the map of the Wet Urban Poor profile alone, in one colour.
#
# Options (--only, --profiles, --out): see "Options" below and ../paths.py.
#
# Output: subsample_map.pdf (3 profiles) or subsample_map_p2.pdf (--only=2)
# Run on a compute node:
#   python 06_plot_subsample_map.py
#   python 06_plot_subsample_map.py --only=2
# ===============================================================================


# -----------------
# Packages
# ----------------

import os
import sys

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import ConnectionPatch, Patch
from pyproj import Transformer
from shapely.geometry import Polygon, box


# -----------------------
# Paths and options
# -----------------------

# Output folder (see ../paths.py)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from paths import out_dir  # noqa: E402
OUT_DIR = out_dir("extreme_precip")

# The admin units of the panel, and the world's countries for the background
UNITS = "/project/cil/gcp/estimation/rainfall-mortality/admin_shapefiles/admin_units_simplified.gpkg"
WORLD = ("/project/cil/gcp/estimation/rainfall-mortality/era5land_domains/data/raw_shapefiles/"
         "World_Countries_Generalized/World_Countries_Generalized.shp")

# Options
# Who is in each profile, or another profiles file with --profiles=<path>
PROFILES = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--profiles=")),
                "../../../output/data/extreme_precip/global-annual/subsample/profiles.csv")

# With --only=2, just the Wet Urban Poor profile (Profile 2), in one colour
ONLY2 = "--only=2" in sys.argv


# -----------------------
# Profiles and colours
# -----------------------

# Profiles 1, 2, 3 = profiles 2, 12, 16 of the density version
LEVELS = {"Profile 1": 2, "Profile 2": 12, "Profile 3": 16}
COLS = {"Profile 1": "#9DBFDB", "Profile 2": "#4F86B5", "Profile 3": "#163A57"}

# Other admin units of the sample, and countries outside it
SAMPLE_COL, WORLD_COL = "#D6DAE0", "#F3F3F3"

# Pale ocean, and the outline of the sample countries
OCEAN_COL, OUTLINE_COL = "#EAF1F7", "#9AA6B2"

# Mumbai (Greater Bombay), marked apart in turquoise
MUMBAI, MUMBAI_COL = "IND_20_1", "#14A3A3"
NAMES = {"BRA": "Brazil", "CHL": "Chile", "CHN": "China", "COL": "Colombia", "CRI": "Costa Rica",
         "ECU": "Ecuador", "MEX": "Mexico", "PER": "Peru", "PHL": "Philippines"}

# Each admin unit's strictest profile (they are nested)
p = pd.read_csv(PROFILES)
p = p[(p.version == "grid_density") & p.in_profile]
level = {}
for name, k in LEVELS.items():
    for code in p[p.profile == k].admin_code:
        level[code] = name

# With --only=2, every Profile 2 admin unit (profile 12 includes Profile 3)
if ONLY2:
    level = {code: "Profile 2" for code in p[p.profile == LEVELS["Profile 2"]].admin_code}


# ---------------------
# Map layers
# ---------------------

# The admin units with their profile, and the world without Antarctica, both cut to the latitudes shown
units = gpd.read_file(UNITS)
units["level"] = units.admin_code.map(level)
world = gpd.read_file(WORLD).to_crs(4326)
world = world[world.COUNTRY != "Antarctica"].clip(box(-180, -58, 180, 84))

# Countries with admin units in the sample, outlined on the map: those with a point inside them that falls in a sample admin unit
inside = gpd.sjoin(gpd.GeoDataFrame(geometry=world.geometry.representative_point(), crs=4326),
                   units[["geometry"]], predicate="within")
world["in_sample"] = world.index.isin(inside.index)
units = units.clip(box(-180, -58, 180, 84))


def draw(ax, w, u, border, ocean=True):
    """Ocean, countries, the sample's other admin units (white borders), the
    profiles on top, then the outline of the sample countries."""
    if ocean:
        ax.set_facecolor(OCEAN_COL)
    w.plot(ax=ax, color=WORLD_COL, edgecolor="white", linewidth=0.4, rasterized=True)
    u[u.level.isna()].plot(ax=ax, color=SAMPLE_COL, edgecolor="white", linewidth=border, rasterized=True)
    w[w.in_sample].plot(ax=ax, facecolor="none", edgecolor=OUTLINE_COL, linewidth=0.35, zorder=4, rasterized=True)
    for name in LEVELS:
        sel = u[u.level == name]
        if len(sel):
            sel.plot(ax=ax, color=COLS[name], edgecolor=COLS[name], linewidth=0.4, rasterized=True)


# ---------------------
# World map
# ---------------------

# World map, Robinson projection
proj = "+proj=robin"
fig, ax = plt.subplots(figsize=(11, 5.4))

# The ocean as the curved outline of the projected world, not a rectangle
edge = [(x, -58) for x in np.linspace(-180, 180, 200)] + [(180, y) for y in np.linspace(-58, 84, 100)] + \
       [(x, 84) for x in np.linspace(180, -180, 200)] + [(-180, y) for y in np.linspace(84, -58, 100)]
gpd.GeoSeries([Polygon(edge)], crs=4326).to_crs(proj).plot(ax=ax, color=OCEAN_COL, linewidth=0)
draw(ax, world.to_crs(proj), units.to_crs(proj), 0.08, ocean=False)
ax.set_xticks([])
ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)


# ---------------------
# Zoomed boxes
# ---------------------

# Zoomed boxes: where each box sits on the map (axes fraction) and the countries it shows.
# The lon/lat extent fits the profile units of those countries, and a box with no profile units is left out
ZOOMS = [((0.11, 0.10, 0.14, 0.40), ["COL", "ECU", "PER"]),
         ((0.37, 0.06, 0.08, 0.12), ["CHL"]),
         ((0.285, 0.52, 0.08, 0.12), ["CRI"]),
         ((0.40, 0.28, 0.12, 0.22), ["BRA"]),
         ((0.01, 0.74, 0.18, 0.14), ["MEX"]),
         ((0.60, 0.70, 0.24, 0.28), ["CHN"]),
         ((0.865, 0.27, 0.13, 0.38), ["PHL"])]

# Brazil's profile units are spread over the whole country, so its box shows the Atlantic coast, where most of them are.
# Costa Rica's single unit is shown with the coast around it
FIXED = {"BRA": (-49.0, -34.3, -25.0, -6.5), "CRI": (-85.6, -84.0, 9.4, 10.6)}

# With Profile 2 alone, Brazil's box shows the south and south-east, where most of its units are
if ONLY2:
    FIXED["BRA"] = (-57.5, -40.5, -33.0, -17.0)


def extent(isos):
    """lon/lat box around the profile units of these countries, with a margin."""
    if len(isos) == 1 and isos[0] in FIXED:
        return FIXED[isos[0]]
    sel = units[units.iso.isin(isos) & units.level.notna()]
    if not len(sel):
        return None
    x0, y0, x1, y1 = sel.total_bounds
    pad = max(x1 - x0, y1 - y0) * 0.15 + 0.5
    return (x0 - pad, x1 + pad, y0 - pad, y1 + pad)


# Admin units on the map per country (all 3 profiles, or Profile 2 alone)
counts = units[units.level.notna()].iso.value_counts()

# lon/lat to the world map's projection, for the lines from the boxes
to_robin = Transformer.from_crs(4326, proj, always_xy=True)
for pos, isos in ZOOMS:
    bb = extent(isos)
    if bb is None:
        continue
    z = ax.inset_axes(pos)
    frame = box(bb[0], bb[2], bb[1], bb[3])
    draw(z, world.clip(frame), units.clip(frame), 0.3)
    z.set_xlim(bb[0], bb[1])
    z.set_ylim(bb[2], bb[3])

    # Keep the true shape of the place (no stretching to fit the box)
    z.set_aspect("equal", adjustable="box")
    z.set_xticks([])
    z.set_yticks([])
    for sp in z.spines.values():
        sp.set_color("#888888")
        sp.set_linewidth(0.6)

    # The country's admin units on the map, one line per country, in the  profile blue and bold with --only=2
    z.set_title("\n".join([f"{NAMES[i]}: {counts.get(i, 0)} unit{'s' if counts.get(i, 0) > 1 else ''}"
                            for i in isos if counts.get(i, 0)]),
                fontsize=7, pad=2, color=COLS["Profile 2"] if ONLY2 else "#444444",
                fontweight="bold" if ONLY2 else "normal")
    
    # A thin line from the side of the box facing the area it shows, ending in a small dot on the world map 
    cx, cy = to_robin.transform((bb[0] + bb[1]) / 2, (bb[2] + bb[3]) / 2)
    tx, ty = ax.transAxes.inverted().transform(ax.transData.transform((cx, cy)))
    px = min(max(tx, pos[0]), pos[0] + pos[2])
    py = min(max(ty, pos[1]), pos[1] + pos[3])
    start = ((px - pos[0]) / pos[2], (py - pos[1]) / pos[3])
    ax.add_artist(ConnectionPatch(xyA=start, coordsA=z.transAxes, xyB=(cx, cy), coordsB=ax.transData,
                                  color="#8A8A8A", linewidth=0.7, zorder=10))
    ax.scatter([cx], [cy], s=3, color="#8A8A8A", zorder=11)


# ---------------------
# Mumbai and legend
# ---------------------

# Mumbai: its admin unit in turquoise, with a dot and its name so it shows at world scale
mumbai = units[units.admin_code == MUMBAI].to_crs(proj)
mumbai.plot(ax=ax, color=MUMBAI_COL, edgecolor=MUMBAI_COL, linewidth=0.6, zorder=6)
mx, my = mumbai.geometry.iloc[0].centroid.coords[0]
ax.scatter([mx], [my], s=40, color=MUMBAI_COL, edgecolor="white", linewidth=1.2, zorder=7)
ax.annotate("Mumbai", (mx, my), xytext=(-6, -10), textcoords="offset points", ha="right", fontsize=8,
            color=MUMBAI_COL, fontweight="bold", zorder=7)

# Legend: the 3 profiles with their admin units, then the background.
# With --only=2, the Wet Urban Poor profile alone, and no legend title
n = units.level.value_counts()
handles = [Patch(color=COLS["Profile 3"]), Patch(color=COLS["Profile 2"]), Patch(color=COLS["Profile 1"]),
           Patch(color=SAMPLE_COL), Patch(color=WORLD_COL), Patch(color=MUMBAI_COL)]
labels = [f"Profile 3 ({n.get('Profile 3', 0)} admin units)", f"Profile 2 (+{n.get('Profile 2', 0)} admin units)",
          f"Profile 1 (+{n.get('Profile 1', 0)} admin units)", "other admin units in the sample", "outside the sample",
          "Mumbai (Greater Bombay)"]
if ONLY2:
    handles = handles[1:2] + handles[3:]
    labels = [f"Wet Urban Poor profile ({n.get('Profile 2', 0)} admin units)"] + labels[3:]
ax.legend(handles=handles, labels=labels,
          loc="upper center", bbox_to_anchor=(0.52, 0.02), fontsize=9, ncol=2, frameon=True, facecolor="white",
          edgecolor="none", framealpha=0.9, title=None if ONLY2 else "Poor, dense, urban and wet admin units",
          title_fontsize=9, alignment="left")

# Saved at high resolution, since the admin unit layers are rasterized
name = "subsample_map_p2.pdf" if ONLY2 else "subsample_map.pdf"
fig.savefig(f"{OUT_DIR}/{name}", dpi=600, bbox_inches="tight", pad_inches=0.02)
print(f"created {OUT_DIR}/{name}")
