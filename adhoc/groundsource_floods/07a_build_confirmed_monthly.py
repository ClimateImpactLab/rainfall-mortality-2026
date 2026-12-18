#!/usr/bin/env python3
"""
07a_build_confirmed_monthly.py

Builds exact daily cross-product (ERA5-Land vs. CHIRPS) confirmation summaries
and balanced monthly extreme-rainfall panels (2000-2025) for validating extreme
rainfall specifications used in `2_analysis/index/`:

  1. Exact 1981-2010 CHIRPS local thresholds (`chirps_p95_mm`, `chirps_p99_mm`,
     `chirps_p999_mm`, `chirps_rl2_mm`, `chirps_rl5_mm`, `chirps_rl10_mm`) per
     `region_id` (matching `07_daily_rain_extremes.R` on ERA5-Land).
  2. Exact 100%-of-days cross-product (+/- 1 day window) event partition and
     Groundsource flood-onset rates (`confirmed_daily_summaries/<CODE>_daily_confirm_summary.csv`):
       - Absolute deluges (T = 80 mm, 100 mm, 150 mm):
           * `confirmed_both` (`(ERA5 >= T and max_{t-1..t+1} CHIRPS >= T) or (CHIRPS >= T and max_{t-1..t+1} ERA5 >= T)` in disjoint daily buckets; `agree_daysT = ERA5 >= T and max_{t-1..t+1} CHIRPS >= T` in monthly panel)
           * `era5_only_mod`  (ERA5 >= T and 25 <= max_{t-1..t+1} CHIRPS < T)
           * `era5_phantom`   (ERA5 >= T and max_{t-1..t+1} CHIRPS < 25 mm)
           * `chirps_only`    (CHIRPS >= T and max_{t-1..t+1} ERA5 < T)
           * `neither`
       - Locally relative tail events (`> p99.9` and `> RL10`, 20 mm floor):
           * `confirmed_both`, `era5_only`, `chirps_only`, `neither`
  3. Balanced monthly panel (`confirmed_monthly_by_country/<CODE>_confirmed_monthly.parquet`)
     containing all cross-product confirmed vs. unconfirmed counts, CHIRPS local
     extreme-day counts, and 100mm-scaled grid-cell cubic polynomials (`era5_poly_1..3`,
     `chirps_poly_1..3` from `monthly/`).
"""

import argparse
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
DEFAULT_OUT_DIR = Path(
    "/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource/processed"
)

EXCLUDED_COUNTRIES = {"RWA"}

# Calendar grid for analysis + boundary leads/lags: 1999-01-01 to 2025-12-31
CAL_START = pd.Timestamp("1999-01-01")
AN_START = pd.Timestamp("2000-01-01")
CAL_END = pd.Timestamp("2025-12-31")

FULL_DATES = pd.date_range(CAL_START, CAL_END, freq="D")
N_FULL = len(FULL_DATES)  # 9,862
D0 = int((AN_START - CAL_START).days)  # 365
AN_DATES = FULL_DATES[D0:]
N_AN = len(AN_DATES)  # 9,497
AN_YEARS = AN_DATES.year.to_numpy(dtype=np.int16)
AN_MONTHS = AN_DATES.month.to_numpy(dtype=np.int8)
AN_MONTH_IDX = ((AN_YEARS - 2000) * 12 + (AN_MONTHS - 1)).astype(np.int16)  # 0..311


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country", type=str, default="")
    parser.add_argument("--task", type=int, default=-1)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    return parser.parse_args()


def active_countries():
    maps = pd.read_csv(ERA5_MAPS_CSV)
    maps = maps.loc[~maps["country"].isin(EXCLUDED_COUNTRIES)].sort_values("country").reset_index(drop=True)
    return maps


def load_daily_prcp(folder, years, region_to_idx, cal_start, n_days):
    """Load daily `prcp_pop_p1` into `(n_regions, n_days)` float32 matrix."""
    n_reg = len(region_to_idx)
    mat = np.full((n_reg, n_days), np.nan, dtype=np.float32)
    daily_dir = folder / "daily"
    if not daily_dir.is_dir():
        return mat

    for yr in years:
        matches = sorted(daily_dir.glob(f"*_daily_{yr}.csv"))
        if not matches:
            continue
        df = pd.read_csv(
            matches[0],
            usecols=["date", "region_id", "prcp_pop_p1"],
            dtype={"date": "string", "region_id": "string"},
        )
        r_idx = df["region_id"].map(region_to_idx).to_numpy()
        valid_r = pd.notna(r_idx)
        if not valid_r.all():
            df = df.loc[valid_r]
            r_idx = r_idx[valid_r]
        r_idx = r_idx.astype(np.int32)
        d_idx = (pd.to_datetime(df["date"]) - cal_start).dt.days.to_numpy(dtype=np.int32)
        in_range = (d_idx >= 0) & (d_idx < n_days)
        if not in_range.all():
            df = df.loc[in_range]
            r_idx = r_idx[in_range]
            d_idx = d_idx[in_range]
        mat[r_idx, d_idx] = pd.to_numeric(df["prcp_pop_p1"], errors="coerce").to_numpy(dtype=np.float32)
    return mat


def compute_chirps_thresholds(chirps_folder, region_ids, region_to_idx):
    """Compute exact 1981-2010 CHIRPS local thresholds (`p95`, `p99`, `p999`, `rl2`, `rl5`, `rl10`)."""
    n_reg = len(region_ids)
    cols = ["chirps_p95_mm", "chirps_p99_mm", "chirps_p999_mm",
            "chirps_rl2_mm", "chirps_rl5_mm", "chirps_rl10_mm"]
    out = pd.DataFrame({"region_id": region_ids})
    for c in cols:
        out[c] = np.nan

    if chirps_folder is None or not (chirps_folder / "daily").is_dir():
        return out

    base_start = pd.Timestamp("1981-01-01")
    base_end = pd.Timestamp("2010-12-31")
    base_dates = pd.date_range(base_start, base_end, freq="D")
    n_base = len(base_dates)
    base_years = base_dates.year.to_numpy(dtype=np.int16)

    mat = load_daily_prcp(chirps_folder, range(1981, 2011), region_to_idx, base_start, n_base)

    # Annual maxima per region x year (30 years)
    yr_list = np.arange(1981, 2011, dtype=np.int16)
    amax = np.full((n_reg, len(yr_list)), np.nan, dtype=np.float32)
    for j, y in enumerate(yr_list):
        ym = base_years == y
        sl = mat[:, ym]
        has_y = np.isfinite(sl).sum(axis=1) >= 330
        with np.errstate(all="ignore"):
            mx = np.nanmax(np.where(np.isfinite(sl), sl, -1.0), axis=1)
        amax[has_y, j] = mx[has_y]

    for i in range(n_reg):
        v = mat[i]
        v = v[np.isfinite(v)]
        if v.size >= 3650:
            q = np.quantile(v, [0.95, 0.99, 0.999])
            out.loc[i, ["chirps_p95_mm", "chirps_p99_mm", "chirps_p999_mm"]] = q
        am = amax[i]
        am = am[np.isfinite(am)]
        if am.size >= 15:
            rq = np.quantile(am, [0.50, 0.80, 0.90])
            out.loc[i, ["chirps_rl2_mm", "chirps_rl5_mm", "chirps_rl10_mm"]] = rq

    return out


def load_monthly_polys(folder, region_ids, prefix):
    """Load 2000-2025 monthly grid-cell precipitation powers p1..p3, scaled by 100^k."""
    out_cols = [f"{prefix}_poly_1", f"{prefix}_poly_2", f"{prefix}_poly_3"]
    if folder is None or not (folder / "monthly").is_dir():
        return None
    m_dir = folder / "monthly"
    frames = []
    req = ["month", "region_id", "prcp_pop_p1", "prcp_pop_p2", "prcp_pop_p3"]
    for yr in range(2000, 2026):
        matches = sorted(m_dir.glob(f"*_monthly_{yr}.csv"))
        if not matches:
            continue
        df = pd.read_csv(matches[0], dtype={"month": "string", "region_id": "string"})
        if not all(c in df.columns for c in req):
            continue
        df = df.loc[df["region_id"].isin(region_ids), req].copy()
        frames.append(df)
    if not frames:
        return None
    all_m = pd.concat(frames, ignore_index=True)
    if all_m.empty:
        return None
    ym = all_m["month"].str.split("-", expand=True)
    all_m["year"] = ym[0].astype(np.int16)
    all_m["month_num"] = ym[1].astype(np.int8)
    all_m[out_cols[0]] = (pd.to_numeric(all_m["prcp_pop_p1"], errors="coerce") / 100.0).astype(np.float32)
    all_m[out_cols[1]] = (pd.to_numeric(all_m["prcp_pop_p2"], errors="coerce") / 10000.0).astype(np.float32)
    all_m[out_cols[2]] = (pd.to_numeric(all_m["prcp_pop_p3"], errors="coerce") / 1000000.0).astype(np.float32)
    return all_m[["region_id", "year", "month_num", *out_cols]].rename(columns={"month_num": "month"})


def rolling_pm1_max(mat_padded):
    """Exact max over (d-1, d, d+1) for analysis days D0 .. D0 + N_AN - 1."""
    m_prev = mat_padded[:, D0 - 1 : D0 + N_AN - 1]
    m_curr = mat_padded[:, D0 : D0 + N_AN]
    m_next = mat_padded[:, D0 + 1 : D0 + N_AN + 1]
    stack = np.stack([m_prev, m_curr, m_next], axis=0)
    any_fin = np.isfinite(stack).any(axis=0)
    filled = np.where(np.isfinite(stack), stack, -1.0)
    mx = np.max(filled, axis=0)
    return np.where(any_fin, mx, np.nan).astype(np.float32)


def summarize_bucket(code, regime_name, bucket_arr, valid_mask, ep_main, ep_local, ep_broad, labels_map):
    """Aggregate exact 100%-of-days flood counts by cross-product confirmation bucket & period."""
    rows = []
    periods = [
        ("2000-2025", np.ones(N_AN, dtype=bool)),
        ("2013-2019", (AN_YEARS >= 2013) & (AN_YEARS <= 2019)),
        ("2020-2025", AN_YEARS >= 2020),
    ]
    for p_lab, p_day_mask in periods:
        pm = valid_mask & p_day_mask[None, :]
        if not pm.any():
            continue
        b_v = bucket_arr[pm]
        em_v = ep_main[pm]
        el_v = ep_local[pm]
        eb_v = ep_broad[pm]
        for b_code, b_name in labels_map.items():
            sel = b_v == b_code
            n_d = int(sel.sum())
            if n_d == 0:
                continue
            rows.append({
                "climate_country": code,
                "regime": regime_name,
                "period": p_lab,
                "bucket_code": int(b_code),
                "bucket": b_name,
                "n_days": n_d,
                "n_ep_main": int(em_v[sel].sum()),
                "n_ep_local": int(el_v[sel].sum()),
                "n_ep_broad": int(eb_v[sel].sum()),
            })
    return rows


def build_country(code, out_dir):
    t0 = time.time()
    maps = active_countries()
    row = maps.loc[maps["country"] == code]
    if row.empty:
        raise ValueError(f"Unknown country code: {code}")
    era5_folder = Path(row["climate_folder"].iloc[0])

    # Load region list and ERA5 1981-2010 thresholds already written in Step 02
    era5_thr_path = out_dir / "thresholds_by_country" / f"{code}_thresholds.parquet"
    thr_era5 = pd.read_parquet(era5_thr_path).sort_values("region_id").reset_index(drop=True)
    region_ids = thr_era5["region_id"].astype(str).to_numpy()
    n_reg = len(region_ids)
    region_to_idx = {rid: i for i, rid in enumerate(region_ids)}

    # Locate CHIRPS folder if covered
    chirps_maps = pd.read_csv(CHIRPS_MAPS_CSV, dtype=str)
    crow = chirps_maps.loc[chirps_maps["country"] == code]
    if not crow.empty:
        sub = crow["output_subfolder"].iloc[0]
        chirps_folder = CHIRPS_ROOT / code / (sub if pd.notna(sub) and sub else "")
    else:
        chirps_folder = None

    print(f"[{code}] Computing 1981-2010 CHIRPS thresholds ({n_reg} units)...", flush=True)
    thr_chirps = compute_chirps_thresholds(chirps_folder, region_ids, region_to_idx)
    thr_chirps_dir = out_dir / "chirps_thresholds_by_country"
    thr_chirps_dir.mkdir(parents=True, exist_ok=True)
    thr_chirps_out = thr_chirps.copy()
    thr_chirps_out.insert(0, "climate_country", code)
    thr_chirps_out.to_parquet(thr_chirps_dir / f"{code}_chirps_thresholds.parquet", index=False)

    # Load 1999-2025 daily ERA5-Land and CHIRPS (+ 1 trailing NaN column for 2025-12-31 lead1)
    print(f"[{code}] Loading 1999-2025 daily ERA5-Land & CHIRPS...", flush=True)
    e_raw = load_daily_prcp(era5_folder, range(1999, 2026), region_to_idx, CAL_START, N_FULL)
    e_pad = np.full((n_reg, N_FULL + 1), np.nan, dtype=np.float32)
    e_pad[:, :N_FULL] = e_raw

    if chirps_folder is not None:
        c_raw = load_daily_prcp(chirps_folder, range(1999, 2026), region_to_idx, CAL_START, N_FULL)
    else:
        c_raw = np.full((n_reg, N_FULL), np.nan, dtype=np.float32)
    c_pad = np.full((n_reg, N_FULL + 1), np.nan, dtype=np.float32)
    c_pad[:, :N_FULL] = c_raw

    pe = e_pad[:, D0 : D0 + N_AN]
    pc = c_pad[:, D0 : D0 + N_AN]
    pe_pm1 = rolling_pm1_max(e_pad)
    pc_pm1 = rolling_pm1_max(c_pad)

    # Load sparse daily Groundsource floods
    flood_df = pd.read_parquet(out_dir / "daily_floods_by_country" / f"{code}_daily_floods.parquet")
    ep_main = np.zeros((n_reg, N_AN), dtype=np.int8)
    ep_local = np.zeros((n_reg, N_AN), dtype=np.int8)
    ep_broad = np.zeros((n_reg, N_AN), dtype=np.int8)
    if not flood_df.empty:
        fr = flood_df["region_id"].astype(str).map(region_to_idx).to_numpy(dtype=np.int32)
        fd = (pd.to_datetime(flood_df["date"]) - AN_START).dt.days.to_numpy(dtype=np.int32)
        ep_main[fr, fd] = flood_df["episode_main"].to_numpy(dtype=np.int8)
        ep_local[fr, fd] = flood_df["episode_local"].to_numpy(dtype=np.int8)
        ep_broad[fr, fd] = flood_df["episode_broad"].to_numpy(dtype=np.int8)

    # Threshold vectors (n_reg, 1)
    e_p99 = np.maximum(thr_era5["p99_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]
    e_p999 = np.maximum(thr_era5["p999_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]
    e_rl10 = np.maximum(thr_era5["rl10_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]

    c_p95 = np.maximum(thr_chirps["chirps_p95_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]
    c_p99 = np.maximum(thr_chirps["chirps_p99_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]
    c_p999 = np.maximum(thr_chirps["chirps_p999_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]
    c_rl10 = np.maximum(thr_chirps["chirps_rl10_mm"].to_numpy(dtype=np.float32), 20.0)[:, None]

    both_fin = np.isfinite(pe) & np.isfinite(pc) & np.isfinite(pe_pm1) & np.isfinite(pc_pm1)
    c_fin = np.isfinite(pc)
    c_thr_ok = c_fin & np.isfinite(c_p99) & np.isfinite(c_rl10)
    both_thr_ok = both_fin & np.isfinite(e_rl10) & np.isfinite(c_rl10) & np.isfinite(e_p999) & np.isfinite(c_p999)

    # ------------------------------------------------------------------
    # 1. Exact 100%-of-days cross-product confirmation summary
    # ------------------------------------------------------------------
    abs_labels = {
        0: "Neither >= T",
        1: "ERA5-only phantom (CHIRPS +-1d < 25 mm)",
        2: "ERA5-only moderate (CHIRPS +-1d 25..T mm)",
        3: "CHIRPS-only (ERA5 +-1d < T)",
        4: "Confirmed by both (+-1d)",
    }
    rel_labels = {
        0: "Neither > threshold",
        1: "ERA5-only unconfirmed",
        2: "CHIRPS-only unconfirmed",
        3: "Confirmed by both (+-1d)",
    }
    sum_rows = []
    for T, rname in [(80.0, "abs_80mm"), (100.0, "abs_100mm"), (150.0, "abs_150mm")]:
        b = np.zeros((n_reg, N_AN), dtype=np.int8)
        e_hi = pe >= T
        c_hi = pc >= T
        e_conf = e_hi & (pc_pm1 >= T)
        c_conf = c_hi & (pe_pm1 >= T)
        conf_any = e_conf | c_conf
        e_only = e_hi & (~e_conf)
        c_only = c_hi & (~c_conf) & (~e_only)
        b[e_only & (pc_pm1 < 25.0)] = 1
        b[e_only & (pc_pm1 >= 25.0)] = 2
        b[c_only] = 3
        b[conf_any] = 4
        sum_rows.extend(summarize_bucket(code, rname, b, both_fin, ep_main, ep_local, ep_broad, abs_labels))

    for (eth, cth, rname) in [(e_p999, c_p999, "rel_p999"), (e_rl10, c_rl10, "rel_rl10")]:
        b = np.zeros((n_reg, N_AN), dtype=np.int8)
        e_hi = pe > eth
        c_hi = pc > cth
        e_conf = e_hi & (pc_pm1 > cth)
        c_conf = c_hi & (pe_pm1 > eth)
        conf_any = e_conf | c_conf
        e_only = e_hi & (~e_conf)
        c_only = c_hi & (~c_conf) & (~e_only)
        b[e_only] = 1
        b[c_only] = 2
        b[conf_any] = 3
        sum_rows.extend(summarize_bucket(code, rname, b, both_thr_ok, ep_main, ep_local, ep_broad, rel_labels))

    sum_dir = out_dir / "confirmed_daily_summaries"
    sum_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(sum_rows).to_csv(sum_dir / f"{code}_daily_confirm_summary.csv", index=False)

    # ------------------------------------------------------------------
    # 2. Balanced monthly confirmed & CHIRPS extreme-day panel (2000-2025)
    # ------------------------------------------------------------------
    # Precompute boolean daily indicators
    ag50 = (pe >= 50.0) & (pc_pm1 >= 50.0)
    ag80 = (pe >= 80.0) & (pc_pm1 >= 80.0)
    ag100 = (pe >= 100.0) & (pc_pm1 >= 100.0)
    ag150 = (pe >= 150.0) & (pc_pm1 >= 150.0)

    e_only80 = (pe >= 80.0) & (pc_pm1 < 80.0)
    e_only100 = (pe >= 100.0) & (pc_pm1 < 100.0)
    e_phan100 = (pe >= 100.0) & (pc_pm1 < 25.0)

    c_only80 = (pc >= 80.0) & (pe_pm1 < 80.0)
    c_only100 = (pc >= 100.0) & (pe_pm1 < 100.0)

    c_gt80 = pc >= 80.0
    e_gt80 = pe >= 80.0

    c_gt_p95 = pc > c_p95
    c_gt_p99 = pc > c_p99
    c_gt_p999 = pc > c_p999
    c_gt_rl10 = pc > c_rl10

    ag_p999 = (pe > e_p999) & (pc_pm1 > c_p999)
    e_only_p999 = (pe > e_p999) & (pc_pm1 <= c_p999)
    c_only_p999 = (pc > c_p999) & (pe_pm1 <= e_p999)

    ag_rl10 = (pe > e_rl10) & (pc_pm1 > c_rl10)
    e_only_rl10 = (pe > e_rl10) & (pc_pm1 <= c_rl10)
    c_only_rl10 = (pc > c_rl10) & (pe_pm1 <= e_rl10)

    m_recs = []
    for m in range(312):
        yr_m = 2000 + (m // 12)
        mo_m = (m % 12) + 1
        dm = AN_MONTH_IDX == m
        n_d = int(dm.sum())

        bf_ok = both_fin[:, dm].sum(axis=1) == n_d
        cf_ok = c_fin[:, dm].sum(axis=1) == n_d
        ef_ok = np.isfinite(pe[:, dm]).sum(axis=1) == n_d
        ct_ok = c_thr_ok[:, dm].sum(axis=1) == n_d
        bt_ok = both_thr_ok[:, dm].sum(axis=1) == n_d

        def mcnt(arr, ok):
            return np.where(ok, arr[:, dm].sum(axis=1), np.nan).astype(np.float32)

        m_recs.append(pd.DataFrame({
            "climate_country": code,
            "region_id": region_ids,
            "year": np.int16(yr_m),
            "month": np.int8(mo_m),
            "era5_days_gt_80mm": mcnt(e_gt80, ef_ok),
            "chirps_days_gt_80mm": mcnt(c_gt80, cf_ok),
            "agree_days50": mcnt(ag50, bf_ok),
            "agree_days80": mcnt(ag80, bf_ok),
            "agree_days100": mcnt(ag100, bf_ok),
            "agree_days150": mcnt(ag150, bf_ok),
            "era5_only_days80": mcnt(e_only80, bf_ok),
            "era5_only_days100": mcnt(e_only100, bf_ok),
            "era5_phantom_days100": mcnt(e_phan100, bf_ok),
            "chirps_only_days80": mcnt(c_only80, bf_ok),
            "chirps_only_days100": mcnt(c_only100, bf_ok),
            "chirps_days_gt_p95_f20": mcnt(c_gt_p95, ct_ok),
            "chirps_days_gt_p99_f20": mcnt(c_gt_p99, ct_ok),
            "chirps_days_gt_p999_f20": mcnt(c_gt_p999, ct_ok),
            "chirps_days_gt_rl10": mcnt(c_gt_rl10, ct_ok),
            "agree_days_p999": mcnt(ag_p999, bt_ok),
            "era5_only_p999": mcnt(e_only_p999, bt_ok),
            "chirps_only_p999": mcnt(c_only_p999, bt_ok),
            "agree_days_rl10": mcnt(ag_rl10, bt_ok),
            "era5_only_rl10": mcnt(e_only_rl10, bt_ok),
            "chirps_only_rl10": mcnt(c_only_rl10, bt_ok),
        }))

    mon_df = pd.concat(m_recs, ignore_index=True)

    # Merge grid-cell monthly cubic polynomials (ERA5-Land & CHIRPS)
    e_poly = load_monthly_polys(era5_folder, region_ids, "era5")
    if e_poly is not None:
        mon_df = mon_df.merge(e_poly, on=["region_id", "year", "month"], how="left")
    else:
        for k in (1, 2, 3):
            mon_df[f"era5_poly_{k}"] = np.nan

    c_poly = load_monthly_polys(chirps_folder, region_ids, "chirps")
    if c_poly is not None:
        mon_df = mon_df.merge(c_poly, on=["region_id", "year", "month"], how="left")
    else:
        for k in (1, 2, 3):
            mon_df[f"chirps_poly_{k}"] = np.nan

    cmon_dir = out_dir / "confirmed_monthly_by_country"
    cmon_dir.mkdir(parents=True, exist_ok=True)
    mon_df.to_parquet(cmon_dir / f"{code}_confirmed_monthly.parquet", index=False)

    n_ag100 = int(np.nansum(mon_df["agree_days100"].to_numpy()))
    n_eo100 = int(np.nansum(mon_df["era5_only_days100"].to_numpy()))
    n_co100 = int(np.nansum(mon_df["chirps_only_days100"].to_numpy()))
    print(
        f"[{code}] Done in {time.time() - t0:.1f}s | >=100mm days (2000-25): "
        f"confirmed={n_ag100:,}, ERA5-only={n_eo100:,}, CHIRPS-only={n_co100:,}",
        flush=True,
    )


def main():
    args = parse_args()
    maps = active_countries()
    codes = maps["country"].tolist()
    if args.country:
        code = args.country.upper()
    elif args.task >= 0:
        if args.task >= len(codes):
            raise ValueError(f"--task {args.task} out of range")
        code = codes[args.task]
    else:
        raise SystemExit("Provide --country CODE or --task 0..20")
    build_country(code, args.out_dir)


if __name__ == "__main__":
    main()
