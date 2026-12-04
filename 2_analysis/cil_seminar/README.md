# Seminar deck

Code for the figures and tables of the seminar deck.

`1_descriptives` has the sample map, rainfall by country, heavy days, and the distributions of the
heterogeneity variables.
`2_extreme_precip` has the extreme precip results: the pooled response, the heterogeneity by
tercile and the Wet Urban Poor profile.
`3_drought` has the drought results: the pooled response, the heterogeneity by tercile and drought
in usually hot months.
`4_temperature` has the temperature response.

## 1_descriptives

| script | makes |
|---|---|
| `01_plot_sample_map.py` | map of the sample countries, and the years each country covers |
| `02_build_admin_rainfall.R` | annual rainfall and wettest day per admin unit, ERA5-Land and CHIRPS, 1981-2010. One country per run, `run_02_build_admin_rainfall.sbatch` runs them all |
| `03_plot_precip_descriptives.R` | annual rainfall and wettest day by country, from 02 |
| `04_plot_het_distributions.R` | histograms of the heterogeneity variables |
| `05_plot_heavy_days.R` | each country's share of the 100+ and 200+ mm days |
| `06_tables_daily_rain.R` | daily rainfall and heavy day tables, ERA5-Land vs CHIRPS. Reads the output of `01_agreement_windows.R` and `02_daily_distribution.R` in `extreme_precip/global_annual/checks/` |

## 2_extreme_precip

All scripts here read saved regression results from `extreme_precip/global_annual/`, none runs a regression.

| script | makes |
|---|---|
| `01_plot_pooled_response.R` | pooled response curves by age group: ERA5-Land with saturated FE, saturated vs Carleton FE, ERA5-Land vs CHIRPS, effect and placebo |
| `02_table_cross_product.R` | table of the correlation between ERA5-Land and CHIRPS after the FE. Reads the output of `03_cross_product_agreement.R` in `extreme_precip/global_annual/checks/` |
| `03_plot_het_terciles.R` | effect of a 200 mm day in each tercile of the heterogeneity variables, main and appendix figures |
| `04_het_placebo_trends.R` | urban share terciles with the placebo and admin-unit trends, the drift test, and the income and composition tables |
| `05_plot_subsample_curves.R` | response curves and points of the Wet Urban Poor profile and the looser and stricter profiles, vs all other admin units |
| `06_plot_subsample_map.py` | map of the 3 profiles, or of the Wet Urban Poor profile alone with `--only=2` |
| `07_plot_subsample_appendix.R` | the 3 profiles with the placebo and with admin-unit trends |

## 3_drought

All scripts here read saved regression results from `drought/global_annual/`, none runs a regression.

| script | makes |
|---|---|
| `01_plot_drought_pooled.R` | pooled drought response by age group: saturated FE, t-1 and t with Carleton and saturated FE, ERA5-Land vs CHIRPS, effect and placebo |
| `02_plot_drought_agreement.R` | table of how much ERA5-Land and CHIRPS agree on dry years, by country |
| `03_plot_drought_het.R` | drought effect by tercile of urban share, income and irrigated share, drought in usually cold, middle and hot months, and the appendix figures |

## 4_temperature

The temperature response by age group, on the Carleton sample and on our full panel. Unlike the other folders, 01 runs its own regs.

| script | makes |
|---|---|
| `01_temperature_response.R` | the temperature response by age group, Poisson and OLS, on the Carleton sample and on the full panel, with Carleton and saturated FE. One run per task, `run_01_temperature_response.sbatch` runs all 8 |
| `02_temperature_support.R` | how many admin unit-days fall at each daily temperature, one country per task, `run_02_temperature_support.sbatch` runs them all |
| `03_plot_temperature_response.R` | the response curves, one figure per model, with the share of days at each temperature under them |

## Run

From each folder, on a compute node (`srun -A cil -p cil --mem=24G`):

    # 1_descriptives
    python 01_plot_sample_map.py
    sbatch run_02_build_admin_rainfall.sbatch
    Rscript 03_plot_precip_descriptives.R   # same for 04 to 06

    # 2_extreme_precip
    Rscript 01_plot_pooled_response.R       # same for 02 to 05 and 07
    python 06_plot_subsample_map.py         # add --only=2 for the Wet Urban Poor map

    # 3_drought
    Rscript 01_plot_drought_pooled.R        # same for 02 and 03

    # 4_temperature
    sbatch run_01_temperature_response.sbatch
    sbatch run_02_temperature_support.sbatch
    Rscript 03_plot_temperature_response.R

Figures go to `output/figures/cil_seminar/`.

Python: `/project/cil/home_dirs/mdefranciosi/envs/era5land/bin/python`.
R: `/project/cil/home_dirs/mdefranciosi/envs/mortality-rainfall-env/bin/Rscript`.
