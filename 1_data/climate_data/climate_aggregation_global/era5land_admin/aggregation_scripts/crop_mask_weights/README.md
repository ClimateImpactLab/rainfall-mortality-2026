# Crop mask

Rainfed crop hectares in each ERA5-Land cell of each admin unit, by calendar
month, from MIRCA2000.

Used in [../pixel_spi/](../pixel_spi/README.md) to average precip or SPI over
the cells where crops grow instead of where people live, and summed over cells
to build the crop calendar (`heterogeneity_data/1_data_cleaning/06_crop_calendar`).

## Source

MIRCA2000 v1.1 (Portmann, Siebert and Doll 2010): for each 5 arc-minute cell
(1/12 degree), crop class (26), rainfed or irrigated, and month, the hectares
of the crop growing in that month, around the year 2000.

A crop counts from its planting month to its harvest month, and perennials (coffee, sugarcane,
oil palm etc.) count in all 12 months. The raw MIRCA2000 grids are in
`/project/cil/gcp/estimation/rainfall-mortality/heterogeneity_data/06_crop_calendar/raw/mirca2000/monthly_growing_area_grids/monthly_growing_area_grids`.

Rainfed hectares are summed over three groups of classes:

* `rainfed`: all classes except fodder grasses. 
* `annual`: without perennials (sugarcane, oil palm, citrus, date palm,
  grapes, cocoa, coffee, other perennials), which are in the ground all year
* `staples6`: the 6 crops of the ag paer (wheat, maize, rice\, sorghum, soybeans, cassava)

## How cells are assigned

MIRCA cells are 1/12 degree and ERA5-Land cells 0.1 degree, so they don't
line up. Both are multiples of 1/120 degree (about 0.9 km): each MIRCA cell is split into
10 x 10 sub-cells with 1/100 of its hectares each, and a sub-cell goes to the
admin unit and the ERA5-Land cell that contain its center.

Crop hectares are kept only in cells already in the unit's population weights
([01_make_weights.py](../01_make_weights.py)), so both weights use the same
cells. Hectares in other cells are droppedk, the script prints their share 
(in Brazil it's very small: 0.006%).

## Run

From the climate aggregation folder, one job per country:

```bash
cd /path/to/rainfall-mortality-2026/1_data/climate_data/climate_aggregation_global
sbatch era5land_admin/jobs/aggregation/crop_mask_weights/01_make_crop_mask_weights.sbatch BRA
```

It only needs the country's weights from 01_make_weights.py, not the aggregated
climate data.

## Output

```text
/project/cil/gcp/estimation/rainfall-mortality/climate_data/ERA5-LAND-GLOBAL/<COUNTRY>/crop_mask_weights/
└── era5land_<country>_<level>_cell_crop_weights_mirca2000.csv
```

One row per admin unit and cell with rainfed crop area: unit ids,
`grid_row`, `grid_column`, `latitude`, `longitude`, the hectares growing in
each calendar month for each group (`rainfed_ha_m01` to `rainfed_ha_m12`,
then `annual_ha_m..` and `staples6_ha_m..`) and the rainfed mean over the 12
months (`rainfed_ha_mean`, the SPI weights). Units with no rainfed crop area
just don't appear in that filef. 



