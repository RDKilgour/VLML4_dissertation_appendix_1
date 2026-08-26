"""360-day-calendar growing-year assembly for CHESS-SCAPE.

Units : tas/tasmin/tasmax degC, pr mm/day, rsds MJ m-2 day-1. rsds is converted in prep_chess_scape_inputs.py.
"""
from datetime import date, timedelta
from pathlib import Path

import netCDF4 as nc
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
CHESS_SCAPE_1KM_DIR = PROJECT_ROOT / "data" / "climate" / "chess_scape_1km"

VAR_FILE_NAME = {
    "tas": "tas",
    "tasmin": "tasmin",
    "tasmax": "tasmax",
    "prec": "pr",
    "rsds": "rsds",
}
ALL_VARS = list(VAR_FILE_NAME.keys())

FIRST_CALENDAR_YEAR, LAST_CALENDAR_YEAR = 1981, 2079

# Just used to turn (month, day) into a strptime-parseable string for GAI() function in wheat model
REFERENCE_YEAR = 2001

_CUMDAYS_BEFORE_MONTH = [0, 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]


def month_day_to_yday(month, day):
    """360-day (month, day) -> Gregorian yday by cumulative arithmetic.
    """
    assert 1 <= month <= 12 and 1 <= day <= 30
    return _CUMDAYS_BEFORE_MONTH[month] + day


def month_day_to_date_string(month, day):
    yday = month_day_to_yday(month, day)
    assert 1 <= yday <= 365, f"yday {yday} out of range for a non-leap reference year"
    d = date(REFERENCE_YEAR, 1, 1) + timedelta(days=yday - 1)
    return d.strftime("%Y%m%d")


def _file_path(scenario, member, var, calendar_year):
    file_var = VAR_FILE_NAME[var]
    return (CHESS_SCAPE_1KM_DIR / scenario / member / file_var /
            f"scot1km_{scenario}_{member}_{file_var}_{calendar_year}.nc")


def file_exists(scenario, member, var, calendar_year):
    return _file_path(scenario, member, var, calendar_year).exists()


def load_calendar_year(scenario, member, var, calendar_year):
    """Returns (arr, month_day_list). arr is (360, northing_desc, easting);
    (month, day) comes from the file's own values, not array position."""
    path = _file_path(scenario, member, var, calendar_year)
    if not path.exists():
        raise FileNotFoundError(str(path))
    ds = nc.Dataset(path)
    file_var = VAR_FILE_NAME[var]
    arr = np.ma.filled(ds.variables[file_var][:], np.nan)
    tv = ds.variables["time"]
    assert getattr(tv, "calendar", None) == "360_day", f"expected 360_day calendar in {path}"
    dates = nc.num2date(tv[:], units=tv.units, calendar=tv.calendar)
    y = ds.variables["y"][:]
    ds.close()
    arr = arr[:, ::-1, :]  
    month_day = [(d.month, d.day) for d in dates]
    return arr, month_day


def growing_year_window(scenario, member, var, year):
    """Oct-Dec of file (year-1) + Jan-Sep of file (year) = 360 days exactly.
    Raises FileNotFoundError if either source file is missing."""
    arr_prev, md_prev = load_calendar_year(scenario, member, var, year - 1)
    arr_curr, md_curr = load_calendar_year(scenario, member, var, year)

    idx_prev = [i for i, (m, _) in enumerate(md_prev) if m in (10, 11, 12)]
    idx_curr = [i for i, (m, _) in enumerate(md_curr) if m in range(1, 10)]

    arr_360 = np.concatenate([arr_prev[idx_prev], arr_curr[idx_curr]], axis=0)
    md_360 = [md_prev[i] for i in idx_prev] + [md_curr[i] for i in idx_curr]
    return arr_360, md_360


def growing_year_date_strings(month_day_360):
    date_strs = np.array([month_day_to_date_string(m, d) for m, d in month_day_360])
    ydays = np.array([month_day_to_yday(m, d) for m, d in month_day_360])
    return date_strs, ydays

# An original mistake in the data download masked exactly zero precipitation as NaNs. This is obviously incorrect & following a check on original data,
# I am restoring it here to be 0s.
RESTORE_VALUE = {"prec": 0.0}

def _max_run(mask):
    """Longest consecutive-True run along axis 0, per cell."""
    run = np.zeros(mask.shape[1:], dtype=np.int32)
    best = np.zeros(mask.shape[1:], dtype=np.int32)
    for t in range(mask.shape[0]):
        run = np.where(mask[t], run + 1, 0)
        np.maximum(best, run, out=best)
    return best


def restore_masked_zeros(arr, var):
    """Restore masked-out dry days for variables in RESTORE_VALUE.
    Only cells inside the mask are touched as outside of this cells that are NaN at
    every timestep are sea or non-agricultural land.

    Returns (arr_out, n_restored, n_cells_affected, max_run_days), counted over
    in-footprint cells only. arr_out is a new array.
    """
    nan_mask = np.isnan(arr)
    if not nan_mask.any():
        return arr.copy(), 0, 0, 0

    in_footprint = ~nan_mask.all(axis=0)
    fillable = nan_mask & in_footprint

    n_fillable = int(fillable.sum())
    n_cells_affected = int(fillable.any(axis=0).sum())
    max_run_days = int(_max_run(fillable).max()) if n_fillable else 0

    fill = RESTORE_VALUE.get(var)
    if fill is None or n_fillable == 0:
        return arr.copy(), 0, n_cells_affected, max_run_days

    out = arr.copy()
    out[fillable] = fill
    return out, n_fillable, n_cells_affected, max_run_days

