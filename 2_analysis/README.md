# Rainfall-mortality analysis

Analysis scripts for the rainfall-mortality panel. They read the panel built in `1_data/panel_build/`
and write results, tables and figures to the repo-level `output/` folder.

The analysis is now organised by hazard: extreme precipitation, drought and river flow each have
their own folder, with their own regressions, checks and README.
Drought and extreme precip stay separate for now.

Next, each of them will be able to run with the
precip version of its variables, the flow version, or both.

## Folders

| folder | what it holds |
|---|---|
| [extreme_precip/](extreme_precip/global_annual/README.md) | heavy rainfall days and mortality: pooled response, heterogeneity, the Wet Urban Poor profile, the bins test and the checks (global annual, global monthly in the works), and the wind checks (whether heavy rain days are also high-wind days) |
| [drought/](drought/README.md) | drought and mortality: global annual, and Brazil annual and monthly |
| [flows/](flows/) | river flow measures, regressions and the cross-validation of flow vs precip |
| [index/](index/) | vulnerability indices for drought and extreme rain, built from fixed admin unit characteristics and tested against the mortality regressions |
| [cil_seminar/](cil_seminar/README.md) | the figures and tables of the seminar deck, read from the saved results of the folders above |
| regressions/ | `00_prep_analysis_panel.R` only: admin unit IDs, the capped death rate and the climate product, used by the Brazil drought and flow scripts. It will eventually be removed |
| archive/ | older scripts kept for reference, including the first version of the analysis (`first_round/`: main response, urban share groups, the original Mumbai profiles, wind controls, on the older panel) and the Carleton et al. (2022) precip scripts |

Two side studies live in [`adhoc/`](../adhoc/README.md): the Philippines municipality-level response
functions and the ERA5-Land wind validation.
