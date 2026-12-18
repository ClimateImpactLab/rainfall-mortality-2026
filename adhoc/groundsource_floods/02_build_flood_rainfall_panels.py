#!/usr/bin/env python3
"""
02_build_flood_rainfall_panels.py

Merge sparse daily Groundsource admin flood series (from `01_spatial_join_groundsource.py`)
with daily admin-level ERA5-Land (1999-2025) and CHIRPS (1999-2025) precipitation,
1981-2010 local extreme-rainfall thresholds, and (where available) monthly routed
river flow (`hydro/monthly/`).

Run per country (`--country CODE` or `--task 0..20` via Slurm array):
  1. `strata_daily/<CODE>_strata_daily.parquet`
     - 100% of active `(region_id, year, month)` strata with >= 1 flood (`is_active_stratum = 1`,
       `sample_wt = 1.0`), which gives the EXACT full-panel conditional Poisson
       (`fixest::fepois(... | region_id^year^month)`) likelihood with zero approximation.
     - Plus a deterministic 5% random sample of zero-flood `(region_id, year, month)`
       strata (`is_active_stratum = 0`, `sample_wt = 20.0`), enabling full-panel
       weighted LPM (`feols(..., weights = ~sample_wt)`) checks.
     - Includes exact continuous-calendar daily lags `t-1..t-17`, leads `t+1..t+10`,
       and rolling 3-day / 7-day / antecedent-7-day totals for ERA5-Land and CHIRPS.
  2. `bin_counts/<CODE>_daily_bin_counts.parquet`
     - Exact sufficient-statistic counts across 100% of valid admin-days in 2000-2025
       (no sampling), grouped by `(climate_country, region_id, period, era5_mm_bin,
       era5_rel_bin, chirps_mm_bin)` for exact unconditional flood-probability curves.
  3. `monthly_by_country/<CODE>_monthly_panel.parquet`
     - Balanced `region_id x year x month` panel (312 months/unit, 2000-2025) with
       monthly flood counts/indicators, ERA5-Land & CHIRPS extreme-day counts and
       maxima, and monthly routed river flow (`flow_pop_p1`, `upstream_pop_p1`)
       where available.
"""

import argparse
import hashlib
from pathlib import Path
import time

import numpy as np
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
ERA5_MAPS_CSV = (
    REPO_ROOT / "1_data/climate_data/climate_aggregation_global/era5land_admin/shapefiles_current.csv"
)
CHIRPS_MAPS_CSV = (
    REPO_ROOT / "1_data/climate_data/climate_aggregation_global/chirps_admin/shapefiles_chirps.csv"
)
CHIRPS_ROOT = Path("/project/cil/gcp/estimation/rainfall-mortality/climate_data/CHIRPS")
THRESHOLDS_CSV = Path(
    "/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL/"
    "combined/daily_rain_extremes/era5land_daily_rain_extremes_thresholds.csv"
)
DEFAULT_OUT_DIR = Path(
    "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)

EXCLUDED_COUNTRIES = {"RWA"}

# Calendar grid: 1999-01-01 to 2025-12-31 (1999 provides exact lags for Jan 2000)
CAL_START = pd.Timestamp("1999-01-01")
AN_START = pd.Timestamp("2000-01-01")
CAL_END = pd.Timestamp("2025-12-31")

FULL_DATES = pd.date_range(CAL_START, CAL_END, freq="D")
N_FULL = len(FULL_DATES)  # 9,862
D0 = int((AN_START - CAL_START).days)  # 365
AN_DATES = FULL_DATES[D0:]
N_AN = len(AN_DATES)  # 9,497
AN_DATE_STR = AN_DATES.strftime("%Y-%m-%d").to_numpy()
AN_YEARS = AN_DATES.year.to_numpy(dtype=np.int16)
AN_MONTHS = AN_DATES.month.to_numpy(dtype=np.int8)
AN_MONTH_IDX = ((AN_YEARS - 2000) * 12 + (AN_MONTHS - 1)).astype(np.int16)  # 0..311

# Absolute daily precipitation bins (mm):
# 0: [0, 0.1), 1: [0.1, 5), 2: [5, 10), 3: [10, 25), 4: [25, 50),
# 5: [50, 75), 6: [75, 100), 7: [100, 150), 8: [150, inf)
MM_EDGES = np.array([0.1, 5.0, 10.0, 25.0, 50.0, 75.0, 100.0, 150.0], dtype=np.float32)

CONTROL_SAMPLE_RATE = 0.05


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", type=str, default="")
    parser.add_argument("--task", type=int, default=-1)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--list", action="store_true")
    return parser.parse_args()


def active_countries() -> pd.DataFrame:
    maps = pd.read_csv(ERA5_MAPS_CSV)
    maps = maps.loc[~maps["country"].isin(EXCLUDED_COUNTRIES)].sort_values("country").reset_index(drop=True)
    return maps


def load_daily_matrix(
    folder: Path,
    years: range,
    region_to_idx: dict[str, int],
    value_cols: list[str],
) -> dict[str, np.ndarray]:
    """Load daily CSVs for `years` into (n_regions, N_FULL + 10) float32 arrays (10 trailing NaNs for leads)."""
    n_reg = len(region_to_idx)
    mats = {col: np.full((n_reg, N_FULL + 10), np.nan, dtype=np.float32) for col in value_cols}
    daily_dir = folder / "daily"
    if not daily_dir.is_dir():
        return mats

    for yr in years:
        matches = sorted(daily_dir.glob(f"*_daily_{yr}.csv"))
        if not matches:
            continue
        df = pd.read_csv(
            matches[0],
            usecols=["date", "region_id", *value_cols],
            dtype={"date": "string", "region_id": "string"},
        )
        r_idx = df["region_id"].map(region_to_idx).to_numpy()
        valid_r = pd.notna(r_idx)
        if not valid_r.all():
            df = df.loc[valid_r]
            r_idx = r_idx[valid_r]
        r_idx = r_idx.astype(np.int32)
        d_idx = (pd.to_datetime(df["date"]) - CAL_START).dt.days.to_numpy(dtype=np.int32)
        in_range = (d_idx >= 0) & (d_idx < N_FULL)
        if not in_range.all():
            df = df.loc[in_range]
            r_idx = r_idx[in_range]
            d_idx = d_idx[in_range]
        for col in value_cols:
            mats[col][r_idx, d_idx] = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=np.float32)

    return mats


def rolling_window_sum(mat_full: np.ndarray, window: int, lag_start: int = 0) -> np.ndarray:
    """
    Exact rolling sum of length `window` ending at `t - lag_start` for analysis days `D0 .. D0 + N_AN - 1`.
    Requires all `window` days in the window to be finite; otherwise NaN.
    """
    # Slice needed from mat_full[:, :N_FULL]
    acc = np.zeros((mat_full.shape[0], N_AN), dtype=np.float32)
    valid = np.ones((mat_full.shape[0], N_AN), dtype=bool)
    for k in range(lag_start, lag_start + window):
        sl = mat_full[:, D0 - k : D0 + N_AN - k]
        fin = np.isfinite(sl)
        valid &= fin
        acc += np.where(fin, sl, 0.0)
    acc[~valid] = np.nan
    return acc


def load_thresholds(code: str, region_ids: np.ndarray, prcp_era5_an: np.ndarray) -> pd.DataFrame:
    """Load 1981-2010 local thresholds for `region_ids`, falling back to empirical 2000-2025 quantiles if absent."""
    thr_cols = ["p95_mm", "p99_mm", "p999_mm", "rl2_mm", "rl5_mm", "rl10_mm"]
    base = pd.DataFrame({"region_id": region_ids})
    if THRESHOLDS_CSV.is_file():
        tdf = pd.read_csv(THRESHOLDS_CSV, dtype={"climate_country": "string", "region_id": "string"})
        tdf = tdf.loc[tdf["climate_country"] == code, ["region_id", *thr_cols]].drop_duplicates("region_id")
        base = base.merge(tdf, on="region_id", how="left")
    else:
        for c in thr_cols:
            base[c] = np.nan

    # Fallback only for any region missing thresholds that actually has daily precip
    missing = base["p99_mm"].isna().to_numpy()
    if missing.any():
        for idx in np.flatnonzero(missing):
            vals = prcp_era5_an[idx]
            vals = vals[np.isfinite(vals)]
            if vals.size >= 365:
                base.loc[idx, ["p95_mm", "p99_mm", "p999_mm"]] = np.quantile(vals, [0.95, 0.99, 0.999])
                # Annual maxima across 2000-2025
                df_y = pd.DataFrame({"y": AN_YEARS, "p": prcp_era5_an[idx]})
                amax = df_y.groupby("y")["p"].max().dropna().to_numpy()
                if amax.size >= 10:
                    base.loc[idx, ["rl2_mm", "rl5_mm", "rl10_mm"]] = np.quantile(amax, [0.5, 0.8, 0.9])
    return base


def load_monthly_flow(era5_folder: Path, region_ids: np.ndarray):
    """Load monthly routed river flow (`flow_pop`, `flow_pop_p1`, `upstream_pop_p1`) for 2000-2025 if present."""
    flow_dir = era5_folder / "hydro" / "monthly"
    if not flow_dir.is_dir():
        return None
    frames = []
    want_cols = ["month", "region_id", "flow_pop", "flow_pop_p1", "upstream_pop_p1"]
    for yr in range(2000, 2026):
        matches = sorted(flow_dir.glob(f"*_flow_monthly_{yr}.csv"))
        if not matches:
            continue
        df = pd.read_csv(matches[0], dtype={"month": "string", "region_id": "string"})
        keep = [c for c in want_cols if c in df.columns]
        df = df.loc[df["region_id"].isin(region_ids), keep]
        frames.append(df)
    if not frames:
        return None
    out = pd.concat(frames, ignore_index=True)
    if out.empty:
        return None
    ym = out["month"].str.split("-", expand=True)
    out["year"] = ym[0].astype(np.int16)
    out["month_num"] = ym[1].astype(np.int8)
    out = out.drop(columns=["month"]).rename(columns={"month_num": "month"})
    return out


def build_country(code: str, out_dir: Path) -> None:
    t0 = time.time()
    maps = active_countries()
    row = maps.loc[maps["country"] == code]
    if row.empty:
        raise ValueError(f"Unknown active country code: {code}")
    era5_folder = Path(row["climate_folder"].iloc[0])

    # Load region list from admin flood summary written by step 01
    admin_sum_path = out_dir / "admin_summaries" / f"{code}_admin_flood_summary.csv"
    if not admin_sum_path.is_file():
        raise FileNotFoundError(f"Run 01_spatial_join_groundsource.py first; missing {admin_sum_path}")
    admin_sum = pd.read_csv(admin_sum_path, dtype={"region_id": "string"}).sort_values("region_id").reset_index(drop=True)
    region_ids = admin_sum["region_id"].to_numpy(dtype=str)
    n_reg = len(region_ids)
    region_to_idx = {rid: i for i, rid in enumerate(region_ids)}

    print(f"[{code}] Loading ERA5-Land daily (1999-2025) for {n_reg} regions...", flush=True)
    era5_mats = load_daily_matrix(
        era5_folder,
        range(1999, 2026),
        region_to_idx,
        ["prcp_pop_p1", "prcp_area_p1", "tmean_pop_p1"],
    )
    prcp_full = era5_mats["prcp_pop_p1"]
    prcp_area_full = era5_mats["prcp_area_p1"]
    tmean_full = era5_mats["tmean_pop_p1"]

    # Load CHIRPS daily (1999-2025) if country is in shapefiles_chirps.csv
    chirps_maps = pd.read_csv(CHIRPS_MAPS_CSV, dtype=str)
    crow = chirps_maps.loc[chirps_maps["country"] == code]
    if not crow.empty:
        sub = crow["output_subfolder"].iloc[0]
        chirps_folder = CHIRPS_ROOT / code / (sub if pd.notna(sub) and sub else "")
        print(f"[{code}] Loading CHIRPS daily (1999-2025) from {chirps_folder}...", flush=True)
        chirps_mats = load_daily_matrix(chirps_folder, range(1999, 2026), region_to_idx, ["prcp_pop_p1"])
        chirps_full = chirps_mats["prcp_pop_p1"]
    else:
        chirps_full = np.full((n_reg, N_FULL + 10), np.nan, dtype=np.float32)

    # Load sparse daily floods (2000-2025)
    flood_path = out_dir / "daily_floods_by_country" / f"{code}_daily_floods.parquet"
    flood_df = pd.read_parquet(flood_path)

    ep_main = np.zeros((n_reg, N_AN), dtype=np.int8)
    ep_local = np.zeros((n_reg, N_AN), dtype=np.int8)
    ep_broad = np.zeros((n_reg, N_AN), dtype=np.int8)
    on_main = np.zeros((n_reg, N_AN), dtype=np.int8)
    on_broad = np.zeros((n_reg, N_AN), dtype=np.int8)
    ac_main = np.zeros((n_reg, N_AN), dtype=np.int8)
    ac_broad = np.zeros((n_reg, N_AN), dtype=np.int8)
    art_main = np.zeros((n_reg, N_AN), dtype=np.int32)

    if not flood_df.empty:
        fr = flood_df["region_id"].astype(str).map(region_to_idx).to_numpy(dtype=np.int32)
        fd = (pd.to_datetime(flood_df["date"]) - AN_START).dt.days.to_numpy(dtype=np.int32)
        ep_main[fr, fd] = flood_df["episode_main"].to_numpy(dtype=np.int8)
        ep_local[fr, fd] = flood_df["episode_local"].to_numpy(dtype=np.int8)
        ep_broad[fr, fd] = flood_df["episode_broad"].to_numpy(dtype=np.int8)
        on_main[fr, fd] = flood_df["onset_main"].to_numpy(dtype=np.int8)
        on_broad[fr, fd] = flood_df["onset_broad"].to_numpy(dtype=np.int8)
        ac_main[fr, fd] = flood_df["active_main"].to_numpy(dtype=np.int8)
        ac_broad[fr, fd] = flood_df["active_broad"].to_numpy(dtype=np.int8)
        art_main[fr, fd] = flood_df["n_articles_main"].to_numpy(dtype=np.int32)

    # Slice 2000-2025 analysis window
    prcp_an = prcp_full[:, D0 : D0 + N_AN]
    prcp_area_an = prcp_area_full[:, D0 : D0 + N_AN]
    tmean_an = tmean_full[:, D0 : D0 + N_AN]
    chirps_an = chirps_full[:, D0 : D0 + N_AN]

    prcp_3d = rolling_window_sum(prcp_full, window=3, lag_start=0)
    prcp_7d = rolling_window_sum(prcp_full, window=7, lag_start=0)
    prcp_prev7d = rolling_window_sum(prcp_full, window=7, lag_start=1)
    chirps_3d = rolling_window_sum(chirps_full, window=3, lag_start=0)

    # Local 1981-2010 thresholds
    thr_df = load_thresholds(code, region_ids, prcp_an)
    p95 = thr_df["p95_mm"].to_numpy(dtype=np.float32)[:, None]
    p99 = thr_df["p99_mm"].to_numpy(dtype=np.float32)[:, None]
    p999 = thr_df["p999_mm"].to_numpy(dtype=np.float32)[:, None]
    rl2 = thr_df["rl2_mm"].to_numpy(dtype=np.float32)[:, None]
    rl5 = thr_df["rl5_mm"].to_numpy(dtype=np.float32)[:, None]
    rl10 = thr_df["rl10_mm"].to_numpy(dtype=np.float32)[:, None]

    # ------------------------------------------------------------------
    # 1. Active + 5%-sampled zero-flood (region_id, year, month) strata
    # ------------------------------------------------------------------
    n_months = 312
    stratum_active = np.zeros((n_reg, n_months), dtype=bool)
    stratum_has_era5 = np.zeros((n_reg, n_months), dtype=bool)
    any_flood_day = (on_broad > 0) | (ac_broad > 0)
    era5_fin = np.isfinite(prcp_an)

    for m in range(n_months):
        dmask = AN_MONTH_IDX == m
        stratum_active[:, m] = any_flood_day[:, dmask].any(axis=1)
        stratum_has_era5[:, m] = era5_fin[:, dmask].all(axis=1)

    seed = int(hashlib.md5(code.encode("utf-8")).hexdigest()[:8], 16)
    rng = np.random.default_rng(seed)
    zero_candidates = (~stratum_active) & stratum_has_era5
    sampled_zero = zero_candidates & (rng.random((n_reg, n_months)) < CONTROL_SAMPLE_RATE)
    keep_stratum = stratum_active | sampled_zero

    # Expand kept strata to (region_idx, day_idx)
    keep_day_mask = keep_stratum[:, AN_MONTH_IDX] & era5_fin
    kr, kd = np.nonzero(keep_day_mask)
    is_act = stratum_active[kr, AN_MONTH_IDX[kd]].astype(np.int8)
    swt = np.where(is_act == 1, 1.0, float(1.0 / CONTROL_SAMPLE_RATE)).astype(np.float32)

    strata_cols: dict[str, np.ndarray] = {
        "climate_country": np.repeat(code, kr.size),
        "region_id": region_ids[kr],
        "date": AN_DATE_STR[kd],
        "year": AN_YEARS[kd],
        "month": AN_MONTHS[kd],
        "is_active_stratum": is_act,
        "sample_wt": swt,
        "episode_main": ep_main[kr, kd],
        "episode_local": ep_local[kr, kd],
        "episode_broad": ep_broad[kr, kd],
        "onset_main": on_main[kr, kd],
        "active_main": ac_main[kr, kd],
        "n_articles_main": art_main[kr, kd],
        "prcp_era5": prcp_an[kr, kd],
        "prcp_era5_area": prcp_area_an[kr, kd],
        "tmean_era5": tmean_an[kr, kd],
        "prcp_era5_3d": prcp_3d[kr, kd],
        "prcp_era5_7d": prcp_7d[kr, kd],
        "prcp_era5_prev7d": prcp_prev7d[kr, kd],
        "prcp_chirps": chirps_an[kr, kd],
        "prcp_chirps_3d": chirps_3d[kr, kd],
    }

    for lead in range(1, 11):
        strata_cols[f"prcp_era5_lead{lead}"] = prcp_full[kr, D0 + kd + lead]
    for lag in range(1, 18):
        strata_cols[f"prcp_era5_lag{lag}"] = prcp_full[kr, D0 + kd - lag]

    for lead in (1, 2):
        strata_cols[f"prcp_chirps_lead{lead}"] = chirps_full[kr, D0 + kd + lead]
    for lag in range(1, 8):
        strata_cols[f"prcp_chirps_lag{lag}"] = chirps_full[kr, D0 + kd - lag]

    strata_df = pd.DataFrame(strata_cols)
    strata_dir = out_dir / "strata_daily"
    strata_dir.mkdir(parents=True, exist_ok=True)
    strata_df.to_parquet(strata_dir / f"{code}_strata_daily.parquet", index=False)

    # ------------------------------------------------------------------
    # 2. Exact all-days bin counts across 100% of finite ERA5-Land days
    # ------------------------------------------------------------------
    vr, vd = np.nonzero(era5_fin)
    p_val = prcp_an[vr, vd]
    era5_mm_bin = np.digitize(p_val, MM_EDGES).astype(np.int8)

    # Relative local-threshold bins (mutually exclusive, ordered by severity):
    # 0: <= max(p95, 10mm) [normal/light]
    # 1: > max(p95, 10mm) and <= max(p99, 20mm)
    # 2: > max(p99, 20mm) and <= max(p999, 20mm)
    # 3: > max(p999, 20mm) and <= max(rl10, 20mm)
    # 4: > max(rl10, p999, 20mm) [> 1-in-10-yr & > p99.9]
    th_p95 = np.maximum(p95[vr, 0], 10.0)
    th_p99 = np.maximum(p99[vr, 0], 20.0)
    th_p999 = np.maximum(p999[vr, 0], 20.0)
    th_rl10 = np.maximum(np.maximum(rl10[vr, 0], th_p999), 20.0)

    rel_bin = np.full(vr.size, -1, dtype=np.int8)
    has_thr = np.isfinite(p99[vr, 0]) & np.isfinite(rl10[vr, 0])
    rel_bin[has_thr] = 0
    rel_bin[has_thr & (p_val > th_p95)] = 1
    rel_bin[has_thr & (p_val > th_p99)] = 2
    rel_bin[has_thr & (p_val > th_p999)] = 3
    rel_bin[has_thr & (p_val > th_rl10)] = 4

    c_val = chirps_an[vr, vd]
    c_fin = np.isfinite(c_val)
    chirps_mm_bin = np.full(vr.size, -1, dtype=np.int8)
    if c_fin.any():
        chirps_mm_bin[c_fin] = np.digitize(c_val[c_fin], MM_EDGES).astype(np.int8)

    yr_v = AN_YEARS[vd]
    period_code = np.where(yr_v < 2010, 0, np.where(yr_v < 2020, 1, 2)).astype(np.int8)
    period_labels = np.array(["2000-2009", "2010-2019", "2020-2025"])

    bins_raw = pd.DataFrame({
        "r": vr,
        "period_code": period_code,
        "era5_mm_bin": era5_mm_bin,
        "era5_rel_bin": rel_bin,
        "chirps_mm_bin": chirps_mm_bin,
        "prcp_sum": p_val.astype(np.float64),
        "ep_main": ep_main[vr, vd].astype(np.int32),
        "ep_local": ep_local[vr, vd].astype(np.int32),
        "ep_broad": ep_broad[vr, vd].astype(np.int32),
        "on_main": on_main[vr, vd].astype(np.int32),
        "ac_main": ac_main[vr, vd].astype(np.int32),
        "art_main": art_main[vr, vd].astype(np.int64),
    })
    bin_agg = (
        bins_raw.groupby(
            ["r", "period_code", "era5_mm_bin", "era5_rel_bin", "chirps_mm_bin"],
            as_index=False,
            observed=True,
        )
        .agg(
            n_days=("ep_main", "size"),
            sum_prcp_era5=("prcp_sum", "sum"),
            n_episode_main=("ep_main", "sum"),
            n_episode_local=("ep_local", "sum"),
            n_episode_broad=("ep_broad", "sum"),
            n_onset_main=("on_main", "sum"),
            n_active_main=("ac_main", "sum"),
            sum_articles_main=("art_main", "sum"),
        )
    )
    bin_agg.insert(0, "climate_country", code)
    bin_agg.insert(1, "region_id", region_ids[bin_agg["r"].to_numpy()])
    bin_agg["period"] = period_labels[bin_agg["period_code"].to_numpy()]
    bin_agg = bin_agg.drop(columns=["r", "period_code"])

    bin_dir = out_dir / "bin_counts"
    bin_dir.mkdir(parents=True, exist_ok=True)
    bin_agg.to_parquet(bin_dir / f"{code}_daily_bin_counts.parquet", index=False)

    # ------------------------------------------------------------------
    # 3. Balanced monthly panel (n_regions x 312 months, 2000-2025)
    # ------------------------------------------------------------------
    gt_p95_f20 = prcp_an > np.maximum(p95, 20.0)
    gt_p99_f20 = prcp_an > np.maximum(p99, 20.0)
    gt_p999_f20 = prcp_an > np.maximum(p999, 20.0)
    gt_rl2 = prcp_an > rl2
    gt_rl5 = prcp_an > rl5
    gt_rl10 = prcp_an > rl10

    month_records = []
    for m in range(n_months):
        yr_m = 2000 + (m // 12)
        mo_m = (m % 12) + 1
        dm = AN_MONTH_IDX == m
        n_d = int(dm.sum())

        p_m = prcp_an[:, dm]
        p3_m = prcp_3d[:, dm]
        tm_m = tmean_an[:, dm]
        c_m = chirps_an[:, dm]
        c3_m = chirps_3d[:, dm]

        e_comp = np.isfinite(p_m).sum(axis=1) == n_d
        c_comp = np.isfinite(c_m).sum(axis=1) == n_d
        thr_ok = e_comp & np.isfinite(p99[:, 0]) & np.isfinite(rl10[:, 0])

        with np.errstate(all="ignore"):
            p_tot = np.where(e_comp, np.nansum(p_m, axis=1), np.nan)
            p_max1 = np.where(e_comp, np.nanmax(np.where(np.isfinite(p_m), p_m, -1.0), axis=1), np.nan)
            p_max3 = np.where(
                np.isfinite(p3_m).all(axis=1),
                np.nanmax(np.where(np.isfinite(p3_m), p3_m, -1.0), axis=1),
                np.nan,
            )
            tm_mean = np.where(np.isfinite(tm_m).all(axis=1), np.nanmean(tm_m, axis=1), np.nan)

            c_tot = np.where(c_comp, np.nansum(c_m, axis=1), np.nan)
            c_max1 = np.where(c_comp, np.nanmax(np.where(np.isfinite(c_m), c_m, -1.0), axis=1), np.nan)
            c_max3 = np.where(
                np.isfinite(c3_m).all(axis=1),
                np.nanmax(np.where(np.isfinite(c3_m), c3_m, -1.0), axis=1),
                np.nan,
            )

        ep_m_cnt = ep_main[:, dm].sum(axis=1, dtype=np.int16)
        ep_l_cnt = ep_local[:, dm].sum(axis=1, dtype=np.int16)
        ep_b_cnt = ep_broad[:, dm].sum(axis=1, dtype=np.int16)

        mdf = pd.DataFrame({
            "climate_country": code,
            "region_id": region_ids,
            "year": np.int16(yr_m),
            "month": np.int8(mo_m),
            "episodes_main": ep_m_cnt,
            "episodes_local": ep_l_cnt,
            "episodes_broad": ep_b_cnt,
            "any_episode_main": (ep_m_cnt > 0).astype(np.int8),
            "any_episode_local": (ep_l_cnt > 0).astype(np.int8),
            "any_episode_broad": (ep_b_cnt > 0).astype(np.int8),
            "onset_days_main": on_main[:, dm].sum(axis=1, dtype=np.int16),
            "active_days_main": ac_main[:, dm].sum(axis=1, dtype=np.int16),
            "articles_main": art_main[:, dm].sum(axis=1, dtype=np.int32),
            "prcp_total_mm": p_tot.astype(np.float32),
            "prcp_max1d_mm": p_max1.astype(np.float32),
            "prcp_max3d_mm": p_max3.astype(np.float32),
            "tmean_c": tm_mean.astype(np.float32),
            "days_gt_25mm": np.where(e_comp, (p_m > 25.0).sum(axis=1), np.nan).astype(np.float32),
            "days_gt_50mm": np.where(e_comp, (p_m > 50.0).sum(axis=1), np.nan).astype(np.float32),
            "days_gt_100mm": np.where(e_comp, (p_m > 100.0).sum(axis=1), np.nan).astype(np.float32),
            "days_gt_150mm": np.where(e_comp, (p_m > 150.0).sum(axis=1), np.nan).astype(np.float32),
            "days_gt_p95_f20": np.where(thr_ok, gt_p95_f20[:, dm].sum(axis=1), np.nan).astype(np.float32),
            "days_gt_p99_f20": np.where(thr_ok, gt_p99_f20[:, dm].sum(axis=1), np.nan).astype(np.float32),
            "days_gt_p999_f20": np.where(thr_ok, gt_p999_f20[:, dm].sum(axis=1), np.nan).astype(np.float32),
            "days_gt_rl2": np.where(thr_ok, gt_rl2[:, dm].sum(axis=1), np.nan).astype(np.float32),
            "days_gt_rl5": np.where(thr_ok, gt_rl5[:, dm].sum(axis=1), np.nan).astype(np.float32),
            "days_gt_rl10": np.where(thr_ok, gt_rl10[:, dm].sum(axis=1), np.nan).astype(np.float32),
            "chirps_total_mm": c_tot.astype(np.float32),
            "chirps_max1d_mm": c_max1.astype(np.float32),
            "chirps_max3d_mm": c_max3.astype(np.float32),
            "chirps_days_gt_25mm": np.where(c_comp, (c_m > 25.0).sum(axis=1), np.nan).astype(np.float32),
            "chirps_days_gt_50mm": np.where(c_comp, (c_m > 50.0).sum(axis=1), np.nan).astype(np.float32),
            "chirps_days_gt_100mm": np.where(c_comp, (c_m > 100.0).sum(axis=1), np.nan).astype(np.float32),
            "chirps_days_gt_150mm": np.where(c_comp, (c_m > 150.0).sum(axis=1), np.nan).astype(np.float32),
        })
        month_records.append(mdf)

    monthly_df = pd.concat(month_records, ignore_index=True)

    # Attach monthly routed river flow if available
    flow_df = load_monthly_flow(era5_folder, region_ids)
    if flow_df is not None:
        monthly_df = monthly_df.merge(flow_df, on=["region_id", "year", "month"], how="left")
        has_flow = int(monthly_df["flow_pop_p1"].notna().sum()) if "flow_pop_p1" in monthly_df else 0
    else:
        monthly_df["flow_pop"] = np.nan
        monthly_df["flow_pop_p1"] = np.nan
        monthly_df["upstream_pop_p1"] = np.nan
        has_flow = 0

    mon_dir = out_dir / "monthly_by_country"
    mon_dir.mkdir(parents=True, exist_ok=True)
    monthly_df.to_parquet(mon_dir / f"{code}_monthly_panel.parquet", index=False)

    # Save country thresholds used
    thr_out_dir = out_dir / "thresholds_by_country"
    thr_out_dir.mkdir(parents=True, exist_ok=True)
    thr_df.insert(0, "climate_country", code)
    thr_df.to_parquet(thr_out_dir / f"{code}_thresholds.parquet", index=False)

    print(
        f"[{code}] Done in {time.time() - t0:.1f}s | active strata: {int(stratum_active.sum()):,}, "
        f"sampled zero strata: {int(sampled_zero.sum()):,} ({len(strata_df):,} daily rows) | "
        f"bin rows: {len(bin_agg):,} | monthly flow rows: {has_flow:,}",
        flush=True,
    )


def main() -> None:
    args = parse_args()
    maps = active_countries()
    codes = maps["country"].tolist()
    if args.list:
        for i, c in enumerate(codes):
            print(f"{i}\t{c}")
        return

    if args.country:
        code = args.country.upper()
    elif args.task >= 0:
        if args.task >= len(codes):
            raise ValueError(f"--task {args.task} out of range (0..{len(codes) - 1})")
        code = codes[args.task]
    else:
        raise SystemExit("Provide either --country CODE or --task 0..20 (or --list)")

    build_country(code, args.out_dir)


if __name__ == "__main__":
    main()
