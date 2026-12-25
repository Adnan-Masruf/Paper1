"""Reading the XY_prime.nc files, and small csv helpers."""
import csv
import os

import numpy as np
import xarray as xr

import config as cfg
from core import cases


# =============================================================================
# NETCDF
# =============================================================================
def open_case(case):
    return xr.open_dataset(cases.case_file(case))


def coordinates(ds):
    y = np.asarray(ds["y"].values, dtype=float)
    x = np.asarray(ds["x"].values, dtype=float)
    return y, x


def n_valid_snapshots(ds):
    """Number of leading snapshots that were really written.  Unwritten tail snapshots hold the NetCDF fill value
    (9.969e36) in time, u, v, w (seen in P_Sx20_le_1_94: 775 valid of 1076)."""
    n = ds.sizes["time"]
    t = np.asarray(ds["time"].values, dtype=float)
    ok = np.isfinite(t) & (np.abs(t) < cfg.ABS_LIMIT * 1e20)
    # also test one cell of u, so a bad time axis cannot hide filled data
    u0 = np.asarray(ds["u"].isel(y=ds.sizes["y"] // 2, x=ds.sizes["x"] // 2).values, dtype=float)
    ok = ok & np.isfinite(u0) & (np.abs(u0) < cfg.ABS_LIMIT)
    bad = np.where(~ok)[0]
    if bad.size == 0:
        return n
    first = int(bad[0])                     # valid data = the snapshots before the first bad one
    if ok[first:].any():
        print(f"    WARNING: bad snapshots are not only a tail ({bad.size} bad, first at {first}); "
              f"using the leading {first} snapshots.")
    else:
        print(f"    NOTE: file has {n} snapshots but only the first {first} were written (rest = fill value); "
              f"window taken from the first {first}.")
    return first


def select_window(n_total):
    """Index of the first snapshot of the N_STEPS window."""
    if n_total < cfg.N_STEPS:
        raise ValueError(f"Only {n_total} valid snapshots; N_STEPS = {cfg.N_STEPS}.")
    if cfg.WINDOW_POSITION == "last":
        return n_total - cfg.N_STEPS
    if cfg.WINDOW_POSITION == "first":
        return 0
    return int(cfg.WINDOW_POSITION)


def read_block(ds, name, start, t0, t1):
    """Snapshots t0..t1-1 of the window, shape (time, y, x), float32."""
    block = ds[name].isel(time=slice(start + t0, start + t1))
    return block.transpose("time", "y", "x").values.astype(np.float32)


def read_rows(ds, name, start, rows):
    """All snapshots of the window on the y rows listed in `rows`, shape (time, len(rows), x), float32."""
    block = ds[name].isel(time=slice(start, start + cfg.N_STEPS), y=list(rows))
    return block.transpose("time", "y", "x").values.astype(np.float32)


def time_step(ds, start):
    dt = float(np.median(np.diff(ds["time"].values[start:start + cfg.N_STEPS])))
    if not np.isfinite(dt) or dt <= 0.0:
        print(f"WARNING: unusable time step ({dt}) in the time coordinate; using dt = {cfg.EXPECTED_DT} s.")
        dt = cfg.EXPECTED_DT
    return dt


# =============================================================================
# CSV
# =============================================================================
def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def fmt(value):
    """Floats with 5 significant digits, everything else as it is."""
    if isinstance(value, (float, np.floating)):
        return f"{value:.5g}"
    return value


def write_csv(path, header, rows):
    """rows = list of lists, written as they are."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)


def read_summary_csv(path):
    """penetration_depth_summary.csv -> list of dicts; numbers as float, 'case' and 'class' as text."""
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for record in csv.DictReader(f):
            row = {}
            for key, value in record.items():
                if key in ("case", "class"):
                    row[key] = value
                else:
                    row[key] = to_float(value)
            rows.append(row)
    return rows


def read_jackson_d(path):
    """Jackson displacement height d per (Sx, le) from the y0 summary csv; empty if there is no file."""
    d = {}
    if not path or not os.path.isfile(path):
        return d
    with open(path, newline="", encoding="utf-8") as f:
        for record in csv.DictReader(f):
            try:
                key = (round(float(record["Sx"]), 2), round(float(record["le"]), 2))
                d[key] = float(record["d"])
            except (KeyError, ValueError, TypeError):
                continue
    return d
