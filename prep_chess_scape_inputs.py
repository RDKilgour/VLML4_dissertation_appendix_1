"""This script assembles one growing year of wheat-model inputs for one CHESS-SCAPE scenario & member combo
It calls on chess_scape_calendar.py for the 360-day calendar.
N.b. there's a key rsds conversion from MJ m-2 day-1 to W m-2 (x 1e6/86400) before the net-SW albedo step.
"""
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.warp import reproject

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "lib"))
import chess_scape_calendar as csc  

# Define various paths & variables
VALID_CELLS_NC = PROJECT_ROOT / "data" / "derived" / "wheat_valid_cells_chess_scape_1km.nc"
ALBEDO_NC = PROJECT_ROOT / "data" / "derived" / "albedo_monthly_scotland_1km.nc"
AWC_TIF = PROJECT_ROOT / "data" / "awc" / "MaxWet1.tif"
CO2_DIR = PROJECT_ROOT / "data" / "co2"
OUT_ROOT = PROJECT_ROOT / "data" / "derived" / "chess_scape_inputs"
# This is map projection for AWC raster
AWC_CRS = "EPSG:27700"
#This is the critical rsds conversion!
RSDS_MJ_TO_W = 1e6 / 86400.0  # == 1/0.0864
# Sourced from original CMIP download for each scenario.
CO2_FILE = {
    "rcp85": CO2_DIR / "RCP85_MIDYR_CONC.DAT",
    "rcp45": CO2_DIR / "RCP45_MIDYR_CONC.DAT",
    "rcp60": CO2_DIR / "RCP6_MIDYR_CONC.DAT",
}

# Functions for various reference data

def load_valid_cells():
    """Load the valid-cell mask for CHESS-SCAPE 1km grid"""
    ds = nc.Dataset(VALID_CELLS_NC)
    row_index = ds.variables["row_index"][:].astype(int)
    col_index = ds.variables["col_index"][:].astype(int)
    easting = ds.variables["easting"][:].astype(float)
    northing = ds.variables["northing"][:].astype(float)
    ds.close()
    return row_index, col_index, easting, northing

# 
def resample_awc_full_grid(easting, northing):
    """Resample AWC source raster to CHESS-SCAPE 1km grid, returning array of AWC values"""
    res = 1000.0
    x_min = float(easting[0] - res / 2)
    y_max = float(northing[0] + res / 2)
    dst_transform = from_origin(x_min, y_max, res, res)
    dst_shape = (len(northing), len(easting))
    with rasterio.open(AWC_TIF) as src:
        src_arr = src.read(1).astype("float32")
        if src.nodata is not None:
            src_arr[src_arr == src.nodata] = np.nan
        dst_arr = np.full(dst_shape, np.nan, dtype="float32")
        reproject(
            source=src_arr, destination=dst_arr,
            src_transform=src.transform, src_crs=AWC_CRS,
            dst_transform=dst_transform, dst_crs=AWC_CRS,
            resampling=Resampling.bilinear,
            src_nodata=src.nodata, dst_nodata=np.nan,
        )
    return dst_arr

# Create dictionary of CO2 tables for each scenario to cache in memory
_CO2_TABLE_CACHE = {}

# Fetch Co2 data
def load_co2_table(scenario):
    if scenario in _CO2_TABLE_CACHE:
        return _CO2_TABLE_CACHE[scenario]
    path = CO2_FILE[scenario]
    df = pd.read_csv(path, sep=r"\s+", skiprows=39, header=None)
    table = dict(zip(df[0].astype(int), df[3].astype(float)))
    _CO2_TABLE_CACHE[scenario] = table
    return table

def get_co2(scenario, year):
    table = load_co2_table(scenario)
    return table[year]



# Now accessing and caching albedo data. Albedo data provided by Dalle Piagge (2023)
_ALBEDO_CACHE = None

def load_albedo_compact(row_index, col_index):
    global _ALBEDO_CACHE
    if _ALBEDO_CACHE is None:
        ds = nc.Dataset(ALBEDO_NC)
        albedo = np.ma.filled(ds.variables["albedo"][:], np.nan)  
        ds.close()
        _ALBEDO_CACHE = albedo
    albedo = _ALBEDO_CACHE
    return albedo[:, row_index, col_index].T  

def compute_lats(easting, northing, row_index, col_index):
    x = easting[col_index]
    y = northing[row_index]
    transformer = Transformer.from_crs("EPSG:27700", "EPSG:4326", always_xy=True)
    lon, lat = transformer.transform(x, y)
    return np.asarray(lat, dtype="float64")

# Growing-year assembly

def build_growing_year(scenario, member, year, verbose=True, out_suffix=""):
    """Function assembles the growing year for (scenario, member) and writes to
    data/derived/chess_scape_inputs/{scenario}/{member}/gy_{year}.nc.
    Will throw an error if source year is missing."""
    
    raw = {}
    month_day_ref = None
    for var in csc.ALL_VARS:
        arr, month_day = csc.growing_year_window(scenario, member, var, year)
        if month_day_ref is None:
            month_day_ref = month_day
        else:
            # Each variable's file carries its own time axis; assert they agree
            # rather than assuming, since combination is positional.
            assert month_day == month_day_ref, (
                f"{var} (month,day) sequence differs from {csc.ALL_VARS[0]}, "
                f"{scenario}/{member}/gy{year}"
            )
        # This is where I fix the NaNs being wrongly masked in precipitation download to be 0s
        arr, n_restored, n_cells, max_run = csc.restore_masked_zeros(arr, var)
        raw[var] = arr
        if verbose:
            if n_restored == 0 and n_cells:
                print(f"    WARNING: {n_cells} cells have NaNs in {var}, which is NOT prec")

    T = len(month_day_ref)
    # Check calendar length actually is 360
    assert T == 360

    date_strs, _ = csc.growing_year_date_strings(month_day_ref)
   
    month_idx0 = np.array([m - 1 for m, _ in month_day_ref])  

    row_index, col_index, easting, northing = load_valid_cells()
    n_valid = len(row_index)

    def compact(arr):
        return arr[:, row_index, col_index].T  # Bit of a catch that this flip is needed b/c functions return 
                                               # in different orders i.e.(T, N_valid) -> (N_valid, T)
                                               
    tas_c = compact(raw["tas"])
    prec_c = compact(raw["prec"])
    rsds_c = compact(raw["rsds"]) * RSDS_MJ_TO_W  # MJ/m2/day -> W/m2
    tasmin_c = compact(raw["tasmin"])
    tasmax_c = compact(raw["tasmax"])

    # Net SW: rss = rsds_Wm2 * (1 - alpha[month]) — same method as Hayman et al. (2024)
    alpha_compact = load_albedo_compact(row_index, col_index) 
    alpha_seq = alpha_compact[:, month_idx0]  # (N_valid, T)
    net_sw_c = rsds_c * (1 - alpha_seq)

    awc_full = resample_awc_full_grid(easting, northing)
    awc_c = awc_full[row_index, col_index]

    lats_c = compute_lats(easting, northing, row_index, col_index)

    cconc = get_co2(scenario, year)

    # Enforce the static-validity assumption at the point it matters.
    for name, arr_c in [("tas", tas_c), ("tasmin", tasmin_c), ("tasmax", tasmax_c),
                         ("prec", prec_c), ("net_sw", net_sw_c)]:
        assert np.isfinite(arr_c).all(), (
            f"NaN at valid cells: {name}, {scenario}/{member}, growing year {year}"
        )

    # Edited this so a sensitivity run can run concurrently with main runs for same scenario/member.
    out_dir = OUT_ROOT / f"{scenario}{out_suffix}" / member
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"gy_{year}.nc"
    out = nc.Dataset(out_path, "w", format="NETCDF4")
    out.createDimension("n_valid", n_valid)
    out.createDimension("time", T)

    def add_compact(name, arr):
        v = out.createVariable(name, "f4", ("n_valid", "time"), zlib=True, complevel=4)
        v[:, :] = arr

    add_compact("tas", tas_c)
    add_compact("tasmin", tasmin_c)
    add_compact("tasmax", tasmax_c)
    add_compact("prec", prec_c)
    add_compact("net_sw", net_sw_c)

    v_lats = out.createVariable("lats", "f8", ("n_valid",))
    v_lats[:] = lats_c

    v_awc = out.createVariable("awc", "f4", ("n_valid",))
    v_awc[:] = awc_c

    v_dates = out.createVariable("dates", str, ("time",))
    for i, s in enumerate(date_strs):
        v_dates[i] = s

    v_cconc = out.createVariable("cconc", "f8")
    v_cconc[:] = cconc

    # This is required by wheat_driver_scape.R
    out.n_valid = n_valid

    out.close()
