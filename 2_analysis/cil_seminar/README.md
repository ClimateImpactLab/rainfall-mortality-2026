# Seminar deck

Code for the figures and tables of the seminar deck.

For now only `1_descriptives` is here: the sample map, rainfall by country,
heavy days, and the distributions of the heterogeneity variables. The extreme
precip and drought subfolders, with the scripts for the results section, will
be pushed in the next commit.

## 1_descriptives

| script | makes |
|---|---|
| `01_plot_sample_map.py` | map of the sample countries, and the years each country covers |
| `02_build_admin_rainfall.R` | annual rainfall and wettest day per admin unit, ERA5-Land and CHIRPS, 1981-2010. One country per run, `run_02_build_admin_rainfall.sbatch` runs them all |
| `03_plot_precip_descriptives.R` | annual rainfall and wettest day by country, from 02 |
| `04_plot_het_distributions.R` | histograms of the heterogeneity variables |
| `05_plot_heavy_days.R` | each country's share of the 100+ and 200+ mm days |
| `06_tables_daily_rain.R` | daily rainfall and heavy day tables, ERA5-Land vs CHIRPS. Reads the output of `01_agreement_windows.R` and `02_daily_distribution.R` in `extreme_precip/global_annual/checks/` |

## Run

From `1_descriptives`, on a compute node (`srun -A cil -p cil --mem=24G`):

    python 01_plot_sample_map.py
    sbatch run_02_build_admin_rainfall.sbatch
    Rscript 03_plot_precip_descriptives.R
    Rscript 04_plot_het_distributions.R
    Rscript 05_plot_heavy_days.R
    Rscript 06_tables_daily_rain.R

Figures go to `output/figures/cil_seminar/`.

Python: `/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python`.
R: `/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript`.
