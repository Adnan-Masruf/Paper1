"""Reading the time-averaged .nc files (core/io.py + core/preprocessing.py), the grid axes, and csv helpers."""
import csv
import os

import numpy as np

import config as cfg
from core.io import load_case
from core.preprocessing import preprocess


# =============================================================================
# READING ONE CASE
# =============================================================================
def find_case_path(case):
    """CASE_DIR/<name>/<name>.nc, else CASE_DIR/<name>, else None."""
    nc_path = os.path.join(cfg.CASE_DIR, case["name"], case["name"] + ".nc")
    if os.path.exists(nc_path):
        return nc_path
    folder = os.path.join(cfg.CASE_DIR, case["name"])
    if os.path.exists(folder):
        return folder
    return None


def available_cases(case_list):
    """The cases whose data exist; the others are reported and skipped."""
    found = []
    for case in case_list:
        if find_case_path(case) is None:
            print(f"SKIP: {case['label']} -- no data in {os.path.join(cfg.CASE_DIR, case['name'])}")
        else:
            found.append(case)
    return found


def read_case(case):
    """load_case + preprocess of one case: dict of fields ordered (x, y, z), panel cells = NaN."""
    return preprocess(load_case(find_case_path(case)), rho_threshold=cfg.RHO_THRESHOLD)


def first_existing(data, names, quantity):
    """The first of `names` that is in data, as a float array."""
    for name in names:
        if name in data:
            return np.asarray(data[name], dtype=float)
    raise KeyError(f"Could not find {quantity}; tried {names}.")


# =============================================================================
# GRID
# =============================================================================
def prescribed_y(case):
    """y axis of the time-averaged files (the stored y is not in metres)."""
    if np.isclose(case["le"], 3.88) and np.isclose(case["Sx"], 6.6):
        return np.linspace(0.0, 39.6, 330)
    if np.isclose(case["le"], 3.88):
        return np.linspace(0.0, 45.0, 376)
    for sx in cfg.Y_39_6_SX:
        if np.isclose(case["Sx"], sx):
            return np.linspace(0.0, 39.6, 330)
    return np.linspace(0.0, 40.0, 334)


def grid_axes(data, case):
    """Physical x, y, z [m].  y from prescribed_y(); x and z use the same spacing dy, starting at 0."""
    y_raw = np.asarray(data["y"], dtype=float).squeeze()
    y_ref = prescribed_y(case)
    if len(y_ref) == len(y_raw):
        y = y_ref.copy()
    else:
        y = np.linspace(y_ref[0], y_ref[-1], len(y_raw))
    dy = float(np.nanmedian(np.diff(y)))
    nx = len(np.asarray(data["x"]).squeeze())
    nz = len(np.asarray(data["z"]).squeeze())
    x = np.arange(nx, dtype=float) * dy
    z = np.arange(nz, dtype=float) * dy
    return x, y, z


def mean_over_z(field):
    """Mean over the last axis (z), ignoring NaN; an all-NaN column stays NaN (no warning)."""
    field = np.asarray(field, dtype=float)
    count = np.sum(np.isfinite(field), axis=-1)
    total = np.nansum(field, axis=-1)
    out = np.full(total.shape, np.nan)
    has_data = count > 0
    out[has_data] = total[has_data] / count[has_data]
    return out


# =============================================================================
# CSV
# =============================================================================
def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def write_csv(path, header, rows):
    """rows = list of lists, written as they are."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)


def read_csv(path):
    """csv -> list of dicts; numbers as float, 'case' and 'label' as text."""
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for record in csv.DictReader(f):
            row = {}
            for key, value in record.items():
                if key in ("case", "label"):
                    row[key] = value
                else:
                    row[key] = to_float(value)
            rows.append(row)
    return rows
