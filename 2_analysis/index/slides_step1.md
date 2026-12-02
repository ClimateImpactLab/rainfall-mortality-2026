# Step 1 slides: drought index variables and candidate indices

For the Mac session building section 1 of `output/slides/drought_vulnerability_index.tex`
(Bearpark beamer theme, `beamer-talk` skill). Figures/tables in `output/figures/drought_vi/`
(`\graphicspath{{../figures/drought_vi/}}`, tables via `\input{../figures/drought_vi/tables/...}`).
Made by `2_analysis/index/01_step1.sbatch` (`01_describe_variables.R`, `02_candidate_indices.R`).

Sample: the drought reg sample, 16,737 admin units; 16,370 with all 7 variables (indices and
correlations use these), 19 country groups. "Country" = Marine's `country_group` (EU = one group).
Every variable is a percentile rank, signed so higher = more vulnerable.

## Slides

1. **Variables** - `tables/tab_variables.tex`: concept, variable, source, direction, p10/p50/p90.
2. **Maps** (one slide each, 7) - `map_<var>.png`: world + Brazil, Mexico, US. Colour = rank,
   darker = more vulnerable; legend labels are raw values at p10/p50/p90.
   Note on urban share: 38% of units are at 0, so they all share the darkest rank.
3. **Correlations** - `cor_heatmap.pdf` (Spearman, countries weighted equally; all units | within country).
   - Mostly weak (|rho| < 0.4): the six concepts are distinct.
   - Cropland and rainfed: 0.73 (0.63 within).
   - Dry and erratic: 0.38 (0.45 within). Drier places have more erratic rain
     (raw CV vs raw rainfall -0.49), so CV with a + sign adds weight to "dry".
   - Poor and dry: -0.40 across units (-0.15 within). Poor places are wet ones (north Brazil, PHL),
     so the two signals point at different places, mostly between countries.
   - Rural and unirrigated: 0.36.
4. **Most related pairs** - `cor_pairs.png` (binned scatter of ranks + loess).
5. **Between vs within countries** - `between_share.pdf` / `tables/tab_between_share.tex`:
   income 67% between countries, rainfall 50%, irrigation 32%, CV 25%, cropland 24%, rainfed 21%,
   urban 13%. Pooling the EU makes no difference (iso gives the same).
   Ranking income or rainfall over all units mostly compares countries.
6. **Does irrigated share double-count rainfed share?** - `rainfed_vs_cropland_irr.png`.
   SPAM rainfed vs EarthStat cropland x (1 - HID irrigated): Spearman 0.68, R² 0.45: related,
   far from identical. In ranks, rainfed tracks cropland (0.73) but not irrigated share (0.03),
   so keeping irrigated_share as its own concept adds information rather than double-counting.
7. **Index schemes** - how each is built (see the header of `02_candidate_indices.R`).
   Farming PC1 has equal loadings (0.71, 0.71; 87% of variance), so "PCA within concept" is just the
   mean of cropland and rainfed ranks.
8. **One-level PCA** - `tables/tab_pca_loadings.tex`. PC1 explains 27%. Across all units it is a
   "farming, poor, *wet*" axis: cropland +0.55, rainfed +0.63, poor +0.30, but dry -0.38,
   erratic -0.24. It ranks wet places as more vulnerable: it picks up the main covariance, not
   drought vulnerability. Within country the signs are similar for dry/erratic.
9. **Agreement between schemes** - `scheme_cor.pdf`, `tables/tab_all_vs_within.tex`.
   Equal average ≈ concepts additive (0.97); bundle 0.90; flags 0.80; weakest link 0.59;
   one-level PCA 0.30. Same scheme, all-units vs within-country cut: 0.39 (flags) to 0.67.
10. **Who is in the top quintile** - `top_quintile_by_country.pdf` (all-units cut; flags = 4+ of 6).
    Botswana 53% (equal) to 91% (additive), Brazil 33-41%, Mexico 17-29%, US 8-16%;
    EU, France, Japan, Korea, Peru about 0. One-level PCA instead: PHL 90%, THA 44%, BWA 0%.
11. **Index maps** - `map_indices_all.png`, `map_indices_within.png` (2 x 3 grid each).

## For the review gate (Claude's suggestion)

- **Directions:** keep CV as + ("erratic") but note it overlaps "dry", or merge the two into one
  climate concept.
- **irrigated_share:** keep. In ranks it doesn't overlap rainfed.
- **Carry forward:** concepts-additive (≈ equal average), bundle, and weakest link as the contrast.
  Drop one-level PCA: it points the wrong way on dry.
