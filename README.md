# rainfall-mortality-2026

How rainfall affects mortality across countries: heavy rain days (extreme precipitation), dry spells
(drought) and river flow, and which places are most affected.
The analysis runs on an annual panel of deaths by admin unit and age group (0-4, 5-64, 65+) for
the countries of Carleton et al. (2022) plus new ones, with ERA5-Land and CHIRPS rainfall.

## Folders

| folder | what it holds |
|---|---|
| [0_utils/](0_utils/) | shared paths and regression functions |
| [1_data/](1_data/) | data building: climate aggregation, mortality cleaning, heterogeneity variables, and the [panel build](1_data/panel_build/README.md) that merges them |
| [2_analysis/](2_analysis/README.md) | the analysis, one folder per hazard (extreme precipitation, drought, flow), plus the seminar figures and the vulnerability index |
| [hydro/](hydro/README.md), hydro2/ | river routing of ERA5-Land rainfall, for the flow variables |
| [adhoc/](adhoc/README.md) | side studies: Philippines response functions and heterogeneity, ERA5-Land wind vs tropical cyclone mortality, robustness of the extreme precip results and the vulnerability index |
| output/ | results, tables and figures (not on GitHub) |

## Data

Inputs and the built panels are on RCC, in `/project/cil/gcp/estimation/rainfall-mortality/`
(the main panel is `mortality_data/annual/panel_update/combined_panel/03_panel_full.rds`).
The cleaned country mortality files are in battuta
(`/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/data/0_data_cleaning/`).

## Running the code

Paths are set in `0_utils/paths.R` and in each folder's `paths.R`.
The R scripts use the `mortality-rainfall-env` environment, heavy jobs run through the `sbatch`
files in each folder (commands in each README).
