#!/bin/bash
# ==============================================================================
# 00_download_groundsource.sh
#
# Download and verify the Google Research Groundsource flood dataset from Zenodo
# (DOI: 10.5281/zenodo.18647054; GEE: projects/sat-io/open-datasets/groundsource_2026).
#
# Writes to a temporary file first, verifies MD5 checksum and Parquet/geometry
# schema, and atomically moves into the shared flood_data folder on RCC.
# Safe to rerun: skips download if the existing file passes checks.
# ==============================================================================

set -euo pipefail

RECORD_ID=${GROUNDSOURCE_ZENODO_ID:-18647054}
DEST_DIR=${GROUNDSOURCE_DEST_DIR:-/project/cil/gcp/estimation/rainfall-mortality/flood_data/groundsource}
PYTHON=${PYTHON:-/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python}

mkdir -p "$DEST_DIR"
chmod g+ws "$DEST_DIR" 2>/dev/null || true

meta_json="${DEST_DIR}/zenodo_${RECORD_ID}_metadata.json"
echo "Fetching Zenodo metadata for record ${RECORD_ID}..."
curl --fail --silent --show-error --location --retry 3 --connect-timeout 30 \
    "https://zenodo.org/api/records/${RECORD_ID}" --output "$meta_json"
chmod g+w "$meta_json" 2>/dev/null || true

# Extract filename, download URL, expected size, and MD5 checksum
read -r FILE_KEY DOWNLOAD_URL EXPECTED_SIZE EXPECTED_MD5 < <("$PYTHON" - "$meta_json" "$RECORD_ID" <<'PY'
import json
import sys

meta_path, rec_id = sys.argv[1], sys.argv[2]
with open(meta_path, "r", encoding="utf-8") as fh:
    data = json.load(fh)

files = data.get("files", [])
parquet_files = [f for f in files if f.get("key", "").endswith(".parquet")]
if not parquet_files:
    raise SystemExit(f"No .parquet file found in Zenodo record {rec_id}: {[f.get('key') for f in files]}")

f = parquet_files[0]
key = f["key"]
links = f.get("links", {})
url = links.get("content") or f"https://zenodo.org/records/{rec_id}/files/{key}?download=1"
size = int(f.get("size", 0))
checksum = f.get("checksum", "")
md5 = checksum.split(":", 1)[1] if checksum.startswith("md5:") else ""
print(key, url, size, md5)
PY
)

echo "Target file : ${FILE_KEY}"
echo "Download URL: ${DOWNLOAD_URL}"
echo "Expected MB : $(awk "BEGIN {printf \"%.2f\", ${EXPECTED_SIZE}/1048576}") MB (md5: ${EXPECTED_MD5})"

final="${DEST_DIR}/${FILE_KEY}"
tmp="${final}.tmp.${SLURM_JOB_ID:-$$}"

verify_parquet() {
    local target="$1"
    "$PYTHON" - "$target" "$EXPECTED_SIZE" "$EXPECTED_MD5" "${DEST_DIR}/groundsource_summary.txt" <<'PY'
import hashlib
import json
import os
import sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

path, exp_size, exp_md5, summary_out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]

actual_size = os.path.getsize(path)
if exp_size > 0 and actual_size != exp_size:
    raise AssertionError(f"Size mismatch: got {actual_size}, expected {exp_size}")

if exp_md5:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(16 * 1024 * 1024):
            h.update(chunk)
    actual_md5 = h.hexdigest()
    if actual_md5.lower() != exp_md5.lower():
        raise AssertionError(f"MD5 mismatch: got {actual_md5}, expected {exp_md5}")

pf = pq.ParquetFile(path)
schema = pf.schema_arrow
meta = schema.metadata or {}
geo_meta = json.loads(meta[b"geo"].decode("utf-8")) if b"geo" in meta else None

cols = [f.name for f in schema]
non_geom_cols = [c for c in cols if c != "geometry" and not c.startswith("__index_level_")]
df = pq.read_table(path, columns=non_geom_cols).to_pandas()

lines = []
lines.append(f"File: {path}")
lines.append(f"Size bytes: {actual_size:,} (MD5 verified: {bool(exp_md5)})")
lines.append(f"Row groups: {pf.num_row_groups}, Total rows: {pf.metadata.num_rows:,}")
lines.append("Arrow schema:")
for field in schema:
    lines.append(f"  - {field.name}: {field.type}")
if geo_meta:
    lines.append(f"GeoParquet metadata keys: {list(geo_meta.keys())}")
    lines.append(f"Primary geometry column: {geo_meta.get('primary_column')}")
    col_info = geo_meta.get("columns", {}).get(geo_meta.get("primary_column", "geometry"), {})
    lines.append(f"Geometry encoding: {col_info.get('encoding')}, types: {col_info.get('geometry_types')}, crs: {bool(col_info.get('crs'))}")

for c in non_geom_cols:
    s = df[c]
    lines.append(f"Column '{c}' (dtype={s.dtype}, nulls={int(s.isna().sum()):,}): min={s.min()}, max={s.max()}")

if "area_km2" in df.columns:
    q = np.quantile(df["area_km2"].dropna(), [0, 0.1, 0.25, 0.5, 0.75, 0.8, 0.9, 0.95, 0.99, 0.999, 1.0])
    q_str = ", ".join(f"{p}:{v:.2f}" for p, v in zip([0, 0.1, 0.25, 0.5, 0.75, 0.8, 0.9, 0.95, 0.99, 0.999, 1.0], q))
    lines.append(f"area_km2 quantiles: {q_str}")

if "start_date" in df.columns:
    sd = pd.to_datetime(df["start_date"], errors="coerce")
    ed = pd.to_datetime(df["end_date"], errors="coerce") if "end_date" in df.columns else sd
    dur = (ed - sd).dt.days
    lines.append(f"start_date valid: {int(sd.notna().sum()):,}, range: {sd.min()} to {sd.max()}")
    lines.append(f"duration (end - start) days quantiles [0, 0.5, 0.9, 0.99, max]: {np.quantile(dur.dropna(), [0, 0.5, 0.9, 0.99, 1.0]).tolist()}")
    yr_counts = sd.dt.year.value_counts().sort_index()
    lines.append("Events by year: " + ", ".join(f"{int(y)}:{int(n)}" for y, n in yr_counts.items()))

report = "\n".join(lines)
print(report)
with open(summary_out, "w", encoding="utf-8") as out_fh:
    out_fh.write(report + "\n")
PY
}

if [[ -s "$final" ]]; then
    echo "Existing file found at ${final}; verifying..."
    if verify_parquet "$final"; then
        echo "Existing file verified: ${final}"
        exit 0
    else
        echo "Existing file failed verification; re-downloading..."
    fi
fi

# Check if a complete temp download already exists on disk and passes verification
for cand in "${final}".tmp.*; do
    if [[ -s "$cand" ]]; then
        echo "Found completed temp download ${cand}; verifying..."
        if verify_parquet "$cand"; then
            mv "$cand" "$final"
            chmod g+w "$final" 2>/dev/null || true
            chmod g+w "${DEST_DIR}/groundsource_summary.txt" 2>/dev/null || true
            echo "Adopted and verified existing download: ${final}"
            exit 0
        fi
    fi
done

rm -f "$tmp"
echo "Downloading ${DOWNLOAD_URL} -> ${tmp} ..."
curl --fail --location --retry 5 --retry-delay 10 --connect-timeout 60 \
    --output "$tmp" "$DOWNLOAD_URL"

echo "Verifying downloaded Parquet file..."
verify_parquet "$tmp"

mv "$tmp" "$final"
chmod g+w "$final" 2>/dev/null || true
chmod g+w "${DEST_DIR}/groundsource_summary.txt" 2>/dev/null || true
echo "Successfully downloaded and verified: ${final}"
