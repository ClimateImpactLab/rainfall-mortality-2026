# Crop calendar

The crop calendar gives, for each admin unit and calendar month, the share of
its rainfed crop area in the ground, relative to the peak month. It's used to
split drought into crop-season and off-season drought, to test whether
drought raises deaths through harvests. The calendar is the same every year.

## Source

MIRCA2000 (Portmann et al. 2010) maps where each crop grows and in which
months, around the year 2000. For 26 crop classes, rainfed and irrigated
separately, it gives the hectares growing in each month on a 5 arc-minute grid
(about 9 km). A crop counts as growing from its planting month to its harvest
month. A crop grown twice a year counts in both seasons.

The crop mask script of the climate aggregation code
([crop_mask_weights/](../../../climate_data/climate_aggregation_global/era5land_admin/aggregation_scripts/crop_mask_weights/README.md))
puts these hectares on each admin unit's ERA5-Land cells: the rainfed hectares
of each crop, per cell and month. The crop calendar adds them up over the
unit's cells and over the crops of each group below.

We build crop calendars for three groups of crops (rainfed only, since
irrigated crops don't depend on local rain):

- `crop_season_weight_all`: all MIRCA classes except fodder grasses
- `crop_season_weight_annual`: without perennials (sugarcane, oil palm, citrus, date
  palm, grapes, cocoa, coffee, other perennials). Perennials are in the
  ground all year, so they make every month count and flatten the calendar
- `crop_season_weight_staples6`: the 6 crops of the ag paper (wheat,
  maize, rice, sorghum, soybeans, cassava)

A unit with no area in a group gets 0 in every month for that group, so all
its drought counts as off-season.

## How the weights are built

1. For each month, add up the rainfed crop hectares growing that month, over
   the crops of the group and the unit's cells
2. The biggest of the 12 monthly totals is the peak
3. Each month's weight is its total over the peak

```text
c_m = rainfed crop hectares growing in month m
      / rainfed crop hectares growing in the peak month
```

c_m is 1 in the peak month, 0 in months with no crops growing, and between 0
and 1 when some of the peak area is growing. The weights are shares of the
peak, not of the year, so the 12 of them don't add up to 1.

For one crop in one MIRCA cell, a month is either in its growing season or
not. Weights between 0 and 1 come from adding up crops and cells with
different seasons.

## Crop season and off-season

We measure drought in month m as d_m = max(0, -SPI1_m), which is 0 when the
month is normal or wet. We split it in two with the month's weight:
crop-season drought is c_m x d_m and off-season drought is (1 - c_m) x d_m.
The two add up to d_m, so over a year they add up to the year's total
drought:

```text
sum_m d_m = sum_m c_m d_m  +  sum_m (1 - c_m) d_m
```

- crop-season drought: drought in the months when crops are growing. It can
  damage the harvest, and it can also affect health in other ways (water,
  disease, heat)
- off-season drought: drought in the months when few or no crops are
  growing, mostly the dry season. It can't damage the harvest

The names can be a bit confusing since a month can count partly as crop
season and partly as off-season. That's because a unit grows several crops,
in several places, and they don't all grow in the same months. For ex in a
month when the maize is growing but the beans aren't planted yet, only part
of the unit's crop area is growing, so only part of that month's drought
counts as crop season.

If drought raises deaths through harvests, crop-season drought should matter
more than off-season drought.

## How to use it

- Monthly panel: the three weights are merged in, as
  `crop_season_weight_all`, `crop_season_weight_annual` and
  `crop_season_weight_staples6`, by admin unit and calendar month. With
  d = max(0, -`spi1_ERA5LAND`) and w one of the weights, crop-season drought
  is w x d and off-season drought is (1 - w) x d
- Annual panel: the weights aren't in it. The annual drought regs build the
  split themselves, in `2_analysis/drought/global_annual/04_temp_interaction_regs.R`.
  They read the calendar files of this folder (see Output), and for each
  admin unit and year they sum crop-season drought, w x d, and off-season
  drought, (1 - w) x d, over the year's 12 months. This gives `dry_crop` and
  `dry_offseason`, at t, t-1 and t+1. The split runs with the option
  `--spec=crop`, and the calendar is picked with `--calendar=all`,
  `--calendar=annual` or `--calendar=staples6`

## Caveats

- MIRCA gives one calendar per crop for large areas, often a whole country or
  state, so the calendars are coarse: in Mexico the staples harvest is in
  October almost everywhere
- The calendars are around the year 2000 and fixed over time
- `crop_season_weight_staples6` includes soybeans and wheat, which in Brazil
  are mostly cash crops (soy mostly exported) rather than food crops consumed
  locally

## Run

`build_crop_calendar.py` needs each country's crop mask (see
[crop_mask_weights/](../../../climate_data/climate_aggregation_global/era5land_admin/aggregation_scripts/crop_mask_weights/README.md)).
It's submitted from this folder, for one country or, as an array, for all 22
countries of
[shapefiles_current.csv](../../../climate_data/climate_aggregation_global/era5land_admin/shapefiles_current.csv):

```bash
sbatch build_crop_calendar.sbatch BRA
sbatch --array=1-22 build_crop_calendar.sbatch
```

Each job takes seconds.

## Output

```text
/project/cil/gcp/estimation/rainfall-mortality/heterogeneity_data/06_crop_calendar/<COUNTRY>/current_boundaries/crop_calendar_<country>.csv
```

Each file has one row per admin unit and calendar month (1-12), with the unit
ids (`region_id` and the country's own id columns), `month` and the three
weights.
