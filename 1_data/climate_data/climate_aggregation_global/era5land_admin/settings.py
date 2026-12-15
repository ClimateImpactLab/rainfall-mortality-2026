"""
settings.py

Country settings for the global ERA5-Land admin files.

This file tells the ERA5-Land scripts where to find each country shapefile,
which columns identify the admin units, and which years to run. The raw
ERA5-Land files come from the monthly global folder defined below.

The global code covers weights, daily/monthly/annual precipitation and
temperature, and annual wind. Panel-ready scripts are separate from the main
aggregation run.

LandScan 2011 is used for population weights. The GPW 2010 land-area point
table is used for area weights.

A new shapefile or ID column for a country means rerunning its weights and
climate.
"""

from dataclasses import dataclass
from dataclasses import field
from pathlib import Path


# -----------------------------
# Shared Paths
# -----------------------------

# climate_aggregation_global folder of the repo
ROOT = Path(__file__).resolve().parents[1]

# Where the admin climate files are written
OUTPUT_ROOT = Path("/project/cil/gcp/estimation/rainfall-mortality/climate_data")

# Raw daily ERA5-Land files, whole globe
CLIMATE_ROOT = Path("/project/cil/gcp/climate/ERA5-LAND-GLOBAL/raw/daily/global")

# Product name, used in the output folder and file names
PRODUCT = "ERA5-LAND-GLOBAL"

# LandScan 2011 population raster, for the population weights
LANDSCAN = Path(
    "/project/cil/battuta_shares/gcp/social/sources/Landscan2011/"
    "RasterGISbinary/lspop2011.flt"
)
# GPW 2010 land area points, for the area weights
GPW_LAND_AREA = Path("/project/cil/gcp/temp_data/gpw_2010_land_area_points")

# MIRCA2000 monthly growing area grids, for the crop weights in aggregation_scripts/crop_mask_weights
MIRCA_GROWING_AREA = Path(
    "/project/cil/gcp/estimation/rainfall-mortality/heterogeneity_data/06_crop_calendar/raw/"
    "mirca2000/monthly_growing_area_grids/monthly_growing_area_grids"
)


# -----------------------------
# Country settings
# -----------------------------


@dataclass(frozen=True)
class Country:
    code: str
    level: str
    first_year: int
    last_year: int
    shapefile: Path
    id_columns: tuple[str, ...]
    name_columns: tuple[str, ...]
    id_widths: dict[str, int]
    grid_year: int
    column_aliases: dict[str, str] = field(default_factory=dict)
    shapefile_encoding: str | None = None
    # Reviewed units with no source points, entirely inside one climate cell.
    single_cell_ids: tuple[str, ...] = ()
    # Keep reruns for changed boundaries separate from the previous files.
    output_subfolder: str = ""


COUNTRIES = {
    # Cabo Verde: 21 units, Ribeira Brava and Tarrafal de Sao Nicolau combined as 31_32
    "CPV": Country(
        code="CPV",
        level="adm1",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/CPV/"
            "Shapefile/1_Clean/CPV_adm1_21_units.gpkg"
        ),
        id_columns=("admin_id",),
        name_columns=("admin_name",),
        id_widths={},
        grid_year=2000,
    ),
    # Thailand: 74 provinces, Nong Khai and Bueng Kan combined as TH38_43, and 50 Bangkok khet 
    "THA": Country(
        code="THA",
        level="mixed",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/THA/"
            "Shapefiles/1_Clean/THA_public_panel_mixed_adm1_adm2.gpkg"
        ),
        id_columns=("admin_id",),
        name_columns=("admin_name",),
        id_widths={},
        grid_year=2000,
        output_subfolder="current_boundaries",
    ),
    # Rwanda: 30 districts, as in the mortality file
    "RWA": Country(
        code="RWA",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/RWA/"
            "Shapefiles/0_Raw/rwa_adm_2006_nisr_wgs1984_20181002_shp/"
            "rwa_adm2_2006_NISR_WGS1984_20181002.shp"
        ),
        id_columns=("adm2_id",),
        name_columns=("adm2_name",),
        id_widths={},
        grid_year=2000,
        column_aliases={"adm2_id": "ADM2_PCODE", "adm2_name": "ADM2_EN"},
    ),
    # Canada: 293 census divisions from 2021
    "CAN": Country(
        code="CAN",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/CAN/"
            "Shapefiles/lcd_000b21a_e.zip"
        ),
        id_columns=("adm2_id",),
        name_columns=("adm2_name",),
        id_widths={"adm2_id": 4},
        grid_year=2000,
        column_aliases={"adm2_id": "CDUID", "adm2_name": "CDNAME"},
    ),
    # Argentina: 24 provinces with Buenos Aires city
    "ARG": Country(
        code="ARG",
        level="adm1",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/ARG/"
            "Shapefiles/provincia/provinciaPolygon.shp"
        ),
        id_columns=("province_code",),
        name_columns=("province_name",),
        id_widths={"province_code": 2},
        grid_year=2000,
        column_aliases={"province_code": "in1", "province_name": "nam"},
    ),
    # Costa Rica: 463 fixed zones from the 2024 districts (needed merged units for boundary changes)
    "CRI": Country(
        code="CRI",
        level="fixed",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/CRI/"
            "Shapefiles/1_Clean/CRI_fixed_zones_2024.gpkg"
        ),
        id_columns=("fixed_code",),
        name_columns=("fixed_name",),
        id_widths={"fixed_code": 5},
        grid_year=2000,
        # These small zones contain no LandScan or GPW points.
        single_cell_ids=("CRI_40301", "CRI_10802"),
    ),
    # Botswana: 519 ADM3 units from 2011 
    "BWA": Country(
        code="BWA",
        level="adm3",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/BWA/"
            "Shapefiles/0_Raw/HDX_COD_AB_BWA/bwa_admbnda_adm3_2011.shp"
        ),
        id_columns=("ADM3_PCODE",),
        name_columns=("ADM3_EN",),
        id_widths={},
        grid_year=2000,
    ),
    # Brazil: 5474 "stable" IBGE municipalities (some merged to account for boundary changes), the map of the current panel
    "BRA": Country(
        code="BRA",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/BRA/Shapefile/"
            "IBGE_2010_Stable_1997_2024/"
            "BRA_IBGE_2010_stable_municipalities.gpkg"
        ),
        id_columns=("stable_admin_id",),
        name_columns=("stable_admin_name",),
        id_widths={"stable_admin_id": 6},
        grid_year=2000,
    ),
    # Brazil: the old Carleton (GADM) shapefile 
    "BRA_OLD": Country(
        code="BRA_OLD",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/BRA/Shapefile/BRA_adm2.shp"
        ),
        id_columns=("ID_0", "ID_1", "ID_2"),
        name_columns=("NAME_1", "NAME_2"),
        id_widths={"ID_0": 3, "ID_1": 2, "ID_2": 4},
        grid_year=2000,
    ),
    # Chile: Carleton comunas (no boundary change handling required :) ) 
    "CHL": Country(
        code="CHL",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/CHL/Shapefile/cl_comunas_geo_mortality_adm2.shp"
        ),
        id_columns=("adm1_id", "adm2_id"),
        name_columns=(),
        id_widths={"adm1_id": 2, "adm2_id": 3},
        grid_year=2000,
    ),
    # China: Carleton counties (need to assess if update will require changes)
    "CHN": Country(
        code="CHN",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/CHN/Shapefile/china00.shp"
        ),
        id_columns=("PROVGB", "CITYGB", "CNTYGB"),
        name_columns=("EPROV", "ECITY", "ECNTY"),
        id_widths={"PROVGB": 2, "CITYGB": 4, "CNTYGB": 6},
        grid_year=2000,
    ),
    # Colombia: 1009 parent zones, municipalities merged for boundary changes
    "COL": Country(
        code="COL",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/COL/"
            "Admin_Geocodes/3_Boundary_Changes/parent_zone_units.gpkg"
        ),
        id_columns=("parent_zone_id",),
        name_columns=("parent_zone_name",),
        id_widths={"parent_zone_id": 5},
        grid_year=2000,
        output_subfolder="current_boundaries",
    ),
    # Australia: 2011 SA3 areas, with the SA3 code as adm2_id
    "AUS": Country(
        code="AUS",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/AUS/Shapefiles/1_Clean/"
            "AUS_sa3_2011.gpkg"
        ),
        id_columns=("adm2_id",),
        name_columns=("adm2",),
        id_widths={"adm2_id": 5},
        grid_year=2010,
    ),
    # Ecuador: 162 canton groups, merged for boundary changes
    "ECU": Country(
        code="ECU",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/ECU/"
            "Admin_Geocodes/3_Boundary_Changes/reviewed_groups_20261111/"
            "ECU_adm2_grouped_2010/ECU_adm2_grouped_2010.shp"
        ),
        id_columns=("adm2_id",),
        name_columns=("adm2_name",),
        id_widths={"adm2_id": 4},
        grid_year=2000,
        column_aliases={
            "adm2_id": "admin_id",
            "adm2_name": "admin_name",
        },
        output_subfolder="current_boundaries",
    ),
    # Europe: Carleton NUTS2 regions (will need special handling with post-2010, not looking forward to it)
    "EU": Country(
        code="EU",
        level="nuts2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/EU/Shapefile/NUTS2_RG_60M_2013_mortality.shp"
        ),
        id_columns=("NUTS_ID",),
        name_columns=(),
        id_widths={},
        grid_year=2000,
    ),
    # France: 93 units, 3 departments grouped as for boundary changes
    "FRA": Country(
        code="FRA",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/FRA/Shapefile/1_Clean/"
            "FRA_department_groups.gpkg"
        ),
        id_columns=("admin_id",),
        name_columns=("admin_name",),
        id_widths={},
        grid_year=2000,
    ),
    # India: Carleton 1961 districts (need to assess if update requires changes)
    "IND": Country(
        code="IND",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/IND/Shapefile/1961_districts/1961_districts_final.shp"
        ),
        id_columns=("UNID",),
        name_columns=("STATE_UT", "NAME"),
        id_widths={"UNID": 3},
        grid_year=2000,
    ),
    # Japan: Carleton prefectures  (need to assess if update requires changes)
    "JPN": Country(
        code="JPN",
        level="adm1",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/JPN/Shapefile/JPN_adm1.shp"
        ),
        id_columns=("ID_0", "ID_1"),
        name_columns=("NAME_1",),
        id_widths={"ID_0": 3, "ID_1": 2},
        grid_year=2000,
    ),
    # South Korea: Carleton si-gun-gu (will require changes with update)
    "KOR": Country(
        code="KOR",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/KOR/Mortality/dta/shapefile/korea_adm2.shp"
        ),
        id_columns=("adm2_n_",),
        name_columns=("adm_nam",),
        id_widths={"adm2_n_": 5},
        grid_year=2000,
        shapefile_encoding="CP949",
    ),
    # Mexico: 2310 municipality groups, merged for boundary changes
    "MEX": Country(
        code="MEX",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/MEX/Shapefile/1_Clean/"
            "MEX_panel_groups.gpkg"
        ),
        id_columns=("GEOID",),
        name_columns=("LABEL",),
        id_widths={"GEOID": 9},
        grid_year=2000,
    ),
    # USA: Carleton counties (probably stable post-2010) 
    "USA": Country(
        code="USA",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/norgay/Global_ACP/MORTALITY/Replication_2018/2_Data/Raw/"
            "Countries/USA/Shapefile/tl_2016_us_county_mortality.shp"
        ),
        id_columns=("ID_0", "ID_1", "ID_2"),
        name_columns=("NAME", "NAMELSAD"),
        id_widths={"ID_0": 3, "ID_1": 2, "ID_2": 3},
        grid_year=2000,
    ),
    # Philippines: 1509 parent zones without BARMM, municipalities merged for boundary changes
    "PHL": Country(
        code="PHL",
        level="adm3",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/PHL/"
            "Admin_Geocodes/3_Boundary_Changes/parent_zone_units.gpkg"
        ),
        id_columns=("parent_zone_id",),
        name_columns=("parent_zone_name",),
        id_widths={"parent_zone_id": 10},
        grid_year=2010,
        output_subfolder="current_boundaries",
    ),
    # Peru: 196 provinces, full MINAM polygons 
    "PER": Country(
        code="PER",
        level="adm2",
        first_year=1950,
        last_year=2025,
        shapefile=Path(
            "/project/cil/battuta_shares/gcp/estimation/mortality/release_2020/"
            "data/0_data_cleaning/1_raw/Countries/New_Countries/PER/"
            "Shapefiles/1_Clean/PER_adm2_panel.geojson"
        ),
        id_columns=("shp_adm2_code",),
        name_columns=("shp_adm2_name",),
        id_widths={"shp_adm2_code": 4},
        grid_year=2020,
        output_subfolder="current_boundaries",
    ),
}


# -----------------------------
# Derived Paths
# -----------------------------


# The settings of one country, from its code (for ex "fra" or "FRA")
def country(code: str) -> Country:
    code = code.upper()
    if code not in COUNTRIES:
        raise ValueError(f"Unknown country: {code}")
    return COUNTRIES[code]


# January of one year, for scripts that only need the ERA5-Land grid
def climate_file(spec: Country, variable: str, year: int) -> Path:
    return monthly_climate_file(variable, year, 1)


# One raw ERA5-Land file: one variable and one month for the whole globe, for ex
# global/tp_total/era5land_global_tp_total_2020_01.nc4
def monthly_climate_file(variable: str, year: int, month: int) -> Path:
    return (
        CLIMATE_ROOT
        / variable
        / f"era5land_global_{variable}_{year}_{month:02d}.nc4"
    )


# Folder of a country's weights
def weights_dir(spec: Country) -> Path:
    return OUTPUT_ROOT / "weights/landscan2011" / PRODUCT / spec.code / spec.output_subfolder


# Weights: population and land area of each grid cell inside each admin unit
def weights_file(spec: Country) -> Path:
    slug = spec.code.lower()
    return (
        weights_dir(spec)
        / f"era5land_{slug}_{spec.level}_segment_weights_landscan2011.csv"
    )


# Summary by admin unit: population and area covered by the grid cells, number of cells
def admin_file(spec: Country) -> Path:
    slug = spec.code.lower()
    return weights_dir(spec) / f"era5land_{slug}_{spec.level}_admin_summary.csv"


# Folder of a country's climate files (daily, monthly, annual, wind)
def result_dir(spec: Country) -> Path:
    return OUTPUT_ROOT / PRODUCT / spec.code / spec.output_subfolder
