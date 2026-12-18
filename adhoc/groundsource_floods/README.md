# Groundsource Flood & Extreme-Rainfall Validation (`adhoc/groundsource_floods/`)

Validates extreme-rainfall functional forms, **ERA5-Land vs. CHIRPS v2.0** tail divergence, local pluvial rainfall vs. upstream routed river flow, and flood-vulnerability covariates (`2_analysis/index/`) against observed floods in Google Research's **Groundsource** global news-derived flood catalog ([Zenodo DOI `10.5281/zenodo.18647054`](https://zenodo.org/records/18647054); GEE `projects/sat-io/open-datasets/groundsource_2026`) across **21 countries** (`19,913` administrative units, `188.3M` admin-days, 2000–2025).

## Slide Decks (`output/slides/`)

- **`output/slides/groundsource_flood_validation.pdf`** (`groundsource_flood_validation.tex`) — Main 16:9 Bearpark Beamer validation deck (daily & monthly flood responses, ERA5-Land vs. CHIRPS extreme-tail & horse-race analysis, pluvial vs. fluvial mechanisms, cross-product confirmation, flood covariate heterogeneity, and monthly `03_panel_full_rainfall.parquet` `Poly 3` & CHIRPS functional-form comparisons).
- **`output/slides/pluvial_vs_fluvial_groundsource.pdf`** (`pluvial_vs_fluvial_groundsource.tex`) — Standalone 4-slide coauthor brief on local pluvial rainfall vs. upstream routed river flow across flood footprint sizes and `Urban × HAND < 5m` terrain archetypes.

## Pipeline Overview (1:1 Script-to-Slurm Mapping)

| Script | Slurm Wrapper (`jobs/`) | Role |
|---|---|---|
| `00_download_groundsource.sh` | *(login node)* | Downloads `groundsource_2026.parquet` (~636 MB, `2,646,302` records) from Zenodo, verifies MD5 checksum and GeoParquet schema, and writes `groundsource_summary.txt`. |
| `01_spatial_join_groundsource.py` | `01_spatial_join.sbatch` (`0-20`) | Matches Groundsource polygons (`2000–2025`) to canonical admin polygons (`shapefiles_current.csv`, excl. `RWA`). Builds three footprint tiers (`local <= 50 km²` rep-point, `main <= 1,000 km²`, `broad <= 5,000 km²`) and 3-day cooldown episode onsets (`episode_*`). |
| `02_build_flood_rainfall_panels.py` | `02_build_panels.sbatch` (`0-20`) | Merges daily flood episodes with daily ERA5-Land (`1999–2025`), daily CHIRPS (`1999–2025`), 1981–2010 local thresholds (`p95`, `p99`, `p99.9`, `rl2/5/10`), continuous `t-10..t+17` leads/lags, and monthly routed river flow (`hydro/monthly/` across 20 countries). |
| `03_analyze_rainfall_floods.R` | `03_analyze.sbatch` | Runs core `fixest` daily & monthly flood regressions on the **Full Sample** (`tab01..tab03b`, `tab05a..tab06b`) and saves the canonical unit crosswalk & traits (`unit_crosswalk_and_traits.parquet`). |
| `05_extra_tests.R` | `05_extra_tests.sbatch` | Estimates pluvial vs. fluvial mechanisms on monthly floods across footprint tiers (`tab07a`), simultaneous 4-trait interactions (`tab07b`), and 4 `Urban × HAND` terrain archetypes (`tab07c`). |
| `06_build_deck_assets.R` | `06_build_deck.sbatch` | Builds all 16:9 vector PDFs (`fig_deck_*.pdf`), `booktabs` LaTeX tables (`tex/tab_*.tex`), and `facts_groundsource.tex`, and compiles `output/slides/groundsource_flood_validation.pdf`. |
| `07a_build_confirmed_monthly.py` | `07a_confirmed_monthly.sbatch` (`0-20`) | Computes 1981–2010 CHIRPS local thresholds (`p95`, `p99`, `p99.9`, `rl2/5/10`), exact 100%-of-days `±1 day` ERA5-Land vs. CHIRPS confirmation summaries, and monthly confirmed deluge & cubic polynomial panels. |
| `07b_validate_rain_and_index.R` | `07b_validate_rain_and_index.sbatch` | Evaluates `±1 day` cross-product confirmation (`tab10a..c`), candidate extreme-rainfall functional forms & upstream flow (`tab11a..b`), and flood conversion across the 5 vulnerability-index concepts & terrain profiles (`tab12a..b`) on the **CHIRPS Global Sample**. |
| `08a_pluvial_fluvial_brief_assets.R` | `08a_pluvial_fluvial_brief.sbatch` | Builds `ADM1 × ym` FE & full-panel LPM robustness (`tab14`), `fig_coauthor_pluvial_fluvial.pdf`, and `facts_pluvial_fluvial.tex`, and compiles `output/slides/pluvial_vs_fluvial_groundsource.pdf`. |
| `08b_monthly_temp_panel_floods.R` | `08b_prep_and_flood.sbatch` | Collapses Groundsource floods to month-admin units on the **Monthly Deaths Sample** (`03_panel_full_rainfall.parquet`), estimates `Poly 3` flood curves (`tab15a..d.csv`), and compares 26 CHIRPS extreme-rainfall functional forms with `df`/BIC penalties & incremental tests over `Poly 3` (`tab18a..c.csv`). |
| `09_era5_vs_chirps_extremes.R` | `09_era5_vs_chirps_extremes.sbatch` | Quantifies ERA5-Land vs. CHIRPS extreme-tail divergence (`tab17a..b`, `tab17f`) and runs single & joint (`Flood ~ ERA5 + CHIRPS`) flood-prediction horse-races across daily (`tab17c..e`), 20-country monthly (`tab17g`), and `03_panel_full_rainfall` `Poly 3` (`tab17h..j`) specifications. |

## Running on RCC (`cil` partition)

```bash
# 1. Download/verify raw Groundsource GeoParquet (on a node with outbound HTTPS)
bash adhoc/groundsource_floods/00_download_groundsource.sh

# 2. Submit the full chained 10-job Slurm DAG (--account=cil --partition=cil)
bash adhoc/groundsource_floods/submit_pipeline.sh
```
