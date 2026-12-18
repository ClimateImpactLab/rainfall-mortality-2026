#!/usr/bin/env python3
"""
01_spatial_join_groundsource.py

Spatially match Google Research Groundsource flood observations (2000-2025) to
the canonical mortality-panel administrative polygons defined in
`1_data/climate_data/climate_aggregation_global/era5land_admin/settings.py`.

Three spatial-footprint definitions are constructed for each (region_id, date):
  1. `local` : event area_km2 <= 50 km2 (~82% of Groundsource; median is 2.05 km2),
               matched by event representative point falling inside the admin polygon
               (each event maps to <= 1 unit; purest urban/flash-flood signal).
  2. `main`  : event area_km2 <= 1,000 km2 (~95.5% of Groundsource), matched if
               representative point is inside the admin polygon OR polygon overlap
               >= 10% of either the event footprint or the admin polygon (headline).
  3. `broad` : all Groundsource events (area_km2 <= 5,000 km2, 100% of catalog),
               same overlap criterion.

For each tier (`local`, `main`, `broad`), four daily series are recorded:
  - `n_articles_<tier>` : number of matched Groundsource records starting on `date`
  - `onset_<tier>`      : 1 if `n_articles_<tier> >= 1`, else 0
  - `episode_<tier>`    : 1 if `onset_<tier> == 1` and no `onset_<tier>` occurred
                          in `[date - 3d, date - 1d]` (3-day quiet-window cooldown
                          deduplicating multi-outlet / multi-day news echoes)
  - `active_<tier>`     : 1 if any matched event covers `date` (`start_date <= date <= end_date`,
                          with duration capped at 30 days)

Outputs (under `/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed/`):
  - `daily_floods_by_country/<CODE>_daily_floods.parquet` (sparse non-zero admin-days)
  - `admin_summaries/<CODE>_admin_flood_summary.csv`      (all admin units in <CODE>)
  - `country_summaries/<CODE>_match_summary.csv`          (per-country match summary; `country_match_summary.csv` when `--country ALL`)
  - `global_groundsource_year_area_summary.csv`           (global Groundsource descriptive stats)
"""

import argparse
from pathlib import Path
import sys
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapely
from shapely import STRtree


# ---------------------------------------------------------------------------
# Import canonical admin shapefile loader from era5land_admin
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[2]
ERA5_ADMIN_DIR = REPO_ROOT / "1_data/climate_data/climate_aggregation_global/era5land_admin"
sys.path.insert(0, str(ERA5_ADMIN_DIR))

from common import read_admins  # noqa: E402
from settings import country  # noqa: E402


SHAPEFILES_CURRENT = ERA5_ADMIN_DIR / "shapefiles_current.csv"


DEFAULT_PARQUET = Path(
    "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/groundsource_2026.parquet"
)
DEFAULT_OUT_DIR = Path(
    "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)

START_DATE = pd.Timestamp("2000-01-01")
END_DATE = pd.Timestamp("2025-12-31")
ALL_DATES = pd.date_range(START_DATE, END_DATE, freq="D")
N_DAYS = len(ALL_DATES)  # 9,497 days
DATE_STRINGS = ALL_DATES.strftime("%Y-%m-%d").to_numpy()

EXCLUDED_COUNTRIES = {"RWA"}
MAX_DURATION_DAYS = 30
OVERLAP_THRESHOLD = 0.10


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, default=DEFAULT_PARQUET)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument(
        "--country",
        type=str,
        default="ALL",
        help="Single country code (e.g. PHL, BRA, USA) or ALL (default: ALL).",
    )
    return parser.parse_args()


def load_groundsource(parquet_path: Path) -> gpd.GeoDataFrame:
    t0 = time.time()
    if not parquet_path.is_file():
        raise FileNotFoundError(f"Groundsource Parquet not found: {parquet_path}")

    print(f"Loading Groundsource from {parquet_path} ...", flush=True)
    try:
        gdf = gpd.read_parquet(parquet_path)
    except Exception as exc:
        print(f"gpd.read_parquet fell back ({exc}); decoding geometry via shapely...", flush=True)
        df = pq.read_table(parquet_path).to_pandas()
        sample = df["geometry"].dropna().iloc[0]
        if isinstance(sample, (bytes, bytearray, memoryview)):
            geom = shapely.from_wkb(df["geometry"].to_numpy())
        else:
            geom = shapely.from_wkt(df["geometry"].astype(str).to_numpy())
        gdf = gpd.GeoDataFrame(df.drop(columns=["geometry"]), geometry=geom, crs="EPSG:4326")

    if gdf.crs is None:
        gdf = gdf.set_crs("EPSG:4326")
    elif gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs("EPSG:4326")

    n_raw = len(gdf)
    gdf["start_dt"] = pd.to_datetime(gdf["start_date"], errors="coerce")
    gdf["end_dt"] = pd.to_datetime(gdf["end_date"], errors="coerce").fillna(gdf["start_dt"])
    bad_order = gdf["end_dt"] < gdf["start_dt"]
    if bad_order.any():
        gdf.loc[bad_order, "end_dt"] = gdf.loc[bad_order, "start_dt"]

    gdf["area_km2"] = pd.to_numeric(gdf["area_km2"], errors="coerce")

    valid_mask = (
        gdf["start_dt"].notna()
        & (gdf["end_dt"] >= START_DATE)
        & (gdf["start_dt"] <= END_DATE)
        & gdf.geometry.notna()
        & (~gdf.geometry.is_empty)
        & gdf["area_km2"].notna()
        & (gdf["area_km2"] >= 0)
    )
    gdf = gdf.loc[valid_mask].reset_index(drop=True)
    print(
        f"Loaded {n_raw:,} raw records -> {len(gdf):,} valid records in 2000-2025 "
        f"({time.time() - t0:.1f}s)",
        flush=True,
    )
    return gdf


def write_global_descriptives(gdf: gpd.GeoDataFrame, out_dir: Path) -> None:
    tmp = pd.DataFrame({
        "year": gdf["start_dt"].dt.year,
        "area_km2": gdf["area_km2"],
        "dur_days": (gdf["end_dt"] - gdf["start_dt"]).dt.days + 1,
    })
    tmp = tmp.loc[(tmp["year"] >= 2000) & (tmp["year"] <= 2025)]
    summary = (
        tmp.groupby("year", as_index=False)
        .agg(
            n_records=("area_km2", "size"),
            share_lt_50km2=("area_km2", lambda s: float((s <= 50).mean())),
            share_lt_500km2=("area_km2", lambda s: float((s <= 500).mean())),
            share_lt_2500km2=("area_km2", lambda s: float((s <= 2500).mean())),
            share_lt_10000km2=("area_km2", lambda s: float((s <= 10000).mean())),
            median_area_km2=("area_km2", "median"),
            p90_area_km2=("area_km2", lambda s: float(np.quantile(s, 0.90))),
            mean_duration_days=("dur_days", "mean"),
        )
        .sort_values("year")
    )
    out_path = out_dir / "global_groundsource_year_area_summary.csv"
    summary.to_csv(out_path, index=False)
    print(f"Wrote global year/area summary -> {out_path}", flush=True)


def safe_intersection_area(geoms_a: np.ndarray, geoms_b: np.ndarray) -> np.ndarray:
    try:
        return shapely.area(shapely.intersection(geoms_a, geoms_b))
    except Exception:
        va = shapely.make_valid(geoms_a)
        vb = shapely.make_valid(geoms_b)
        return shapely.area(shapely.intersection(va, vb))


def build_tier_arrays(
    n_admins: int,
    adm_idx: np.ndarray,
    start_day: np.ndarray,
    end_day: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build (n_articles, onset, episode_3d_cooldown, active) arrays of shape (n_admins, N_DAYS)."""
    n_articles = np.zeros((n_admins, N_DAYS), dtype=np.int32)
    valid_starts = (start_day >= 0) & (start_day < N_DAYS)
    if valid_starts.any():
        np.add.at(n_articles, (adm_idx[valid_starts], start_day[valid_starts]), 1)

    onset = (n_articles > 0).astype(np.int8)

    # 3-day cooldown: episode = 1 iff onset == 1 and no onset in [t-3, t-1]
    prev3 = np.zeros_like(onset, dtype=np.int8)
    prev3[:, 1:] += onset[:, :-1]
    prev3[:, 2:] += onset[:, :-2]
    prev3[:, 3:] += onset[:, :-3]
    episode = ((onset == 1) & (prev3 == 0)).astype(np.int8)

    # Active flood window [max(start_day, 0), min(end_day, N_DAYS - 1)] via difference array
    diff = np.zeros((n_admins, N_DAYS + 1), dtype=np.int32)
    s_clip = np.clip(start_day, 0, N_DAYS)
    e_clip = np.clip(end_day, -1, N_DAYS - 1)
    keep_span = s_clip <= e_clip
    if keep_span.any():
        np.add.at(diff, (adm_idx[keep_span], s_clip[keep_span]), 1)
        np.add.at(diff, (adm_idx[keep_span], e_clip[keep_span] + 1), -1)
    active = (np.cumsum(diff[:, :-1], axis=1) > 0).astype(np.int8)

    return n_articles, onset, episode, active


def process_country(
    code: str,
    ev_geoms_le10k: np.ndarray,
    ev_bounds_le10k: np.ndarray,
    ev_area_le10k: np.ndarray,
    ev_sday_le10k: np.ndarray,
    ev_eday_le10k: np.ndarray,
    gt10k_pts: np.ndarray,
    gt10k_bounds: np.ndarray,
    out_dir: Path,
) -> dict[str, object]:
    t0 = time.time()
    spec = country(code)
    admins = read_admins(spec)
    n_admins = len(admins)
    admin_geoms = admins.geometry.to_numpy()
    admin_area_km2 = admins.geometry.to_crs("EPSG:6933").area.to_numpy() / 1e6

    minx, miny, maxx, maxy = admins.total_bounds
    pad = 0.05
    in_bbox = (
        (ev_bounds_le10k[:, 2] >= minx - pad)
        & (ev_bounds_le10k[:, 0] <= maxx + pad)
        & (ev_bounds_le10k[:, 3] >= miny - pad)
        & (ev_bounds_le10k[:, 1] <= maxy + pad)
    )
    sub_idx = np.flatnonzero(in_bbox)

    # Count >10,000 km2 coarse events whose representative point falls inside this country
    in_bbox_gt10k = (
        (gt10k_bounds[:, 0] >= minx - pad)
        & (gt10k_bounds[:, 0] <= maxx + pad)
        & (gt10k_bounds[:, 1] >= miny - pad)
        & (gt10k_bounds[:, 1] <= maxy + pad)
    )
    admin_tree = STRtree(admin_geoms)
    if in_bbox_gt10k.any():
        pts_gt10k_sub = gt10k_pts[in_bbox_gt10k]
        q_gt10k = admin_tree.query(pts_gt10k_sub, predicate="intersects")
        n_dropped_gt10k = int(np.unique(q_gt10k[0]).size)
    else:
        n_dropped_gt10k = 0

    if sub_idx.size == 0:
        matched_ev = np.empty(0, dtype=np.int64)
        matched_adm = np.empty(0, dtype=np.int64)
        matched_rep_in = np.empty(0, dtype=bool)
    else:
        sub_geoms = ev_geoms_le10k[sub_idx]
        sub_pts = shapely.point_on_surface(sub_geoms)

        # 1. Representative point inside admin polygon (at most 1 admin unit; tie-break first)
        pt_q = admin_tree.query(sub_pts, predicate="intersects")
        if pt_q.shape[1] > 0:
            _, first_pos = np.unique(pt_q[0], return_index=True)
            rep_ev_local = pt_q[0, first_pos]
            rep_adm_local = pt_q[1, first_pos]
        else:
            rep_ev_local = np.empty(0, dtype=np.int64)
            rep_adm_local = np.empty(0, dtype=np.int64)

        rep_pairs = set(zip(rep_ev_local.tolist(), rep_adm_local.tolist()))

        # 2. Polygon intersection pairs
        poly_q = admin_tree.query(sub_geoms, predicate="intersects")
        if poly_q.shape[1] > 0:
            ev_loc = poly_q[0]
            adm_loc = poly_q[1]
            is_rep = np.array(
                [(int(e), int(a)) in rep_pairs for e, a in zip(ev_loc, adm_loc)],
                dtype=bool,
            )
            need_area = ~is_rep
            keep_pair = is_rep.copy()
            if need_area.any():
                e_chk = ev_loc[need_area]
                a_chk = adm_loc[need_area]
                inter_a = safe_intersection_area(sub_geoms[e_chk], admin_geoms[a_chk])
                ev_a = shapely.area(sub_geoms[e_chk])
                adm_a = np.maximum(shapely.area(admin_geoms[a_chk]), 1e-12)
                # For zero-area point geometries without rep match, inter_a == 0 -> False
                share_ev = np.where(ev_a > 1e-12, inter_a / ev_a, 0.0)
                share_adm = inter_a / adm_a
                keep_pair[need_area] = (share_ev >= OVERLAP_THRESHOLD) | (
                    share_adm >= OVERLAP_THRESHOLD
                )

            matched_ev = sub_idx[ev_loc[keep_pair]]
            matched_adm = adm_loc[keep_pair]
            matched_rep_in = is_rep[keep_pair]
        else:
            matched_ev = np.empty(0, dtype=np.int64)
            matched_adm = np.empty(0, dtype=np.int64)
            matched_rep_in = np.empty(0, dtype=bool)

    matched_area = ev_area_le10k[matched_ev]
    matched_sday = ev_sday_le10k[matched_ev]
    matched_eday = ev_eday_le10k[matched_ev]

    # Tier masks (Groundsource max area_km2 is ~4,999 km2; 82% are <= 50 km2)
    masks = {
        "local": matched_rep_in & (matched_area <= 50.0),
        "main": matched_area <= 1000.0,
        "broad": matched_area <= 5000.0,
    }

    tier_arrays = {}
    for tier, m in masks.items():
        tier_arrays[tier] = build_tier_arrays(
            n_admins,
            matched_adm[m],
            matched_sday[m],
            matched_eday[m],
        )

    # Sparse daily table: keep any (admin, day) where broad active > 0 or broad onset > 0
    _, onset_b, _, active_b = tier_arrays["broad"]
    nz_adm, nz_day = np.nonzero((onset_b > 0) | (active_b > 0))

    sparse_df = pd.DataFrame({
        "climate_country": code,
        "region_id": admins["region_id"].to_numpy()[nz_adm],
        "date": DATE_STRINGS[nz_day],
    })
    for tier in ("local", "main", "broad"):
        n_art, ons, epi, act = tier_arrays[tier]
        sparse_df[f"n_articles_{tier}"] = n_art[nz_adm, nz_day]
        sparse_df[f"onset_{tier}"] = ons[nz_adm, nz_day]
        sparse_df[f"episode_{tier}"] = epi[nz_adm, nz_day]
        sparse_df[f"active_{tier}"] = act[nz_adm, nz_day]

    daily_dir = out_dir / "daily_floods_by_country"
    daily_dir.mkdir(parents=True, exist_ok=True)
    daily_path = daily_dir / f"{code}_daily_floods.parquet"
    sparse_df.to_parquet(daily_path, index=False)

    # Per-admin summary across 2000-2025
    admin_sum = pd.DataFrame({
        "climate_country": code,
        "region_id": admins["region_id"].to_numpy(),
        "admin_area_km2": np.round(admin_area_km2, 3),
    })
    for tier in ("local", "main", "broad"):
        n_art, ons, epi, act = tier_arrays[tier]
        admin_sum[f"articles_{tier}"] = n_art.sum(axis=1)
        admin_sum[f"onset_days_{tier}"] = ons.sum(axis=1, dtype=np.int32)
        admin_sum[f"episodes_{tier}"] = epi.sum(axis=1, dtype=np.int32)
        admin_sum[f"active_days_{tier}"] = act.sum(axis=1, dtype=np.int32)

    sum_dir = out_dir / "admin_summaries"
    sum_dir.mkdir(parents=True, exist_ok=True)
    admin_sum.to_csv(sum_dir / f"{code}_admin_flood_summary.csv", index=False)

    elapsed = time.time() - t0
    row = {
        "climate_country": code,
        "admin_level": spec.level,
        "n_admins": n_admins,
        "median_admin_area_km2": float(np.median(admin_area_km2)),
        "unique_events_le5000": int(np.unique(matched_ev).size),
        "unique_events_le1000": int(np.unique(matched_ev[masks["main"]]).size),
        "unique_events_local50": int(np.unique(matched_ev[masks["local"]]).size),
        "dropped_coarse_gt10k": n_dropped_gt10k,
        "admin_episodes_local": int(admin_sum["episodes_local"].sum()),
        "admin_episodes_main": int(admin_sum["episodes_main"].sum()),
        "admin_episodes_broad": int(admin_sum["episodes_broad"].sum()),
        "share_admins_ever_flooded_main": float((admin_sum["episodes_main"] > 0).mean()),
        "nonzero_admin_days_saved": int(len(sparse_df)),
        "seconds": round(elapsed, 1),
    }
    csum_dir = out_dir / "country_summaries"
    csum_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([row]).to_csv(csum_dir / f"{code}_match_summary.csv", index=False)

    print(
        f"[{code:3s}] {n_admins:5d} units | unique events (main <=1000 km2): "
        f"{row['unique_events_le1000']:7,d} | admin episodes (main): "
        f"{row['admin_episodes_main']:7,d} | ever-flooded units: "
        f"{100 * row['share_admins_ever_flooded_main']:5.1f}% | {elapsed:.1f}s",
        flush=True,
    )
    return row


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    gdf = load_groundsource(args.parquet)
    if args.country.upper() in ("ALL", "0", "ARG") or not (args.out_dir / "global_groundsource_year_area_summary.csv").is_file():
        write_global_descriptives(gdf, args.out_dir)

    # Integer day offsets from 2000-01-01, capping duration at MAX_DURATION_DAYS
    sday_all = (gdf["start_dt"] - START_DATE).dt.days.to_numpy(dtype=np.int32)
    eday_raw = (gdf["end_dt"] - START_DATE).dt.days.to_numpy(dtype=np.int32)
    eday_all = np.minimum(eday_raw, sday_all + MAX_DURATION_DAYS)
    area_all = gdf["area_km2"].to_numpy(dtype=np.float64)
    geoms_all = gdf.geometry.to_numpy()

    le10k = area_all <= 10000.0
    ev_geoms_le10k = geoms_all[le10k]
    ev_bounds_le10k = shapely.bounds(ev_geoms_le10k)
    ev_area_le10k = area_all[le10k]
    ev_sday_le10k = sday_all[le10k]
    ev_eday_le10k = eday_all[le10k]

    gt10k_geoms = geoms_all[~le10k]
    gt10k_pts = shapely.point_on_surface(gt10k_geoms) if gt10k_geoms.size else np.empty(0, dtype=object)
    gt10k_bounds = shapely.bounds(gt10k_pts) if gt10k_geoms.size else np.empty((0, 4), dtype=np.float64)

    print(
        f"Prepared {ev_geoms_le10k.size:,} polygons <= 10,000 km2 "
        f"(excluded {gt10k_geoms.size:,} coarse polygons > 10,000 km2).",
        flush=True,
    )

    maps_df = pd.read_csv(SHAPEFILES_CURRENT)
    active_codes = sorted(c for c in maps_df["country"].astype(str) if c not in EXCLUDED_COUNTRIES)
    if args.country.upper() == "ALL":
        codes = active_codes
    elif args.country.isdigit():
        codes = [active_codes[int(args.country)]]
    else:
        codes = [args.country.upper()]

    summary_rows = []
    for code in codes:
        summary_rows.append(
            process_country(
                code,
                ev_geoms_le10k,
                ev_bounds_le10k,
                ev_area_le10k,
                ev_sday_le10k,
                ev_eday_le10k,
                gt10k_pts,
                gt10k_bounds,
                args.out_dir,
            )
        )

    summary_df = pd.DataFrame(summary_rows)
    if args.country.upper() == "ALL":
        sum_path = args.out_dir / "country_match_summary.csv"
        summary_df.to_csv(sum_path, index=False)
        print(f"\nWrote 21-country match summary -> {sum_path}", flush=True)
        print(
            f"TOTAL across {len(codes)} countries ({summary_df['n_admins'].sum():,} admin units): "
            f"{summary_df['admin_episodes_main'].sum():,} main flood episodes, "
            f"{summary_df['admin_episodes_local'].sum():,} local (<=50 km2) episodes.",
            flush=True,
        )


if __name__ == "__main__":
    main()
