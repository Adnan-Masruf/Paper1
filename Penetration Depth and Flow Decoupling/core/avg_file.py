"""
Reading the 3-D time-averaged file of a case (AVG_DIR / <Sx.._le.._u4> / <Sx.._le.._u4>.nc), self-contained.

This does what your post_processing load_case + preprocess do (non-heated cases, no velocity rescaling), but reads only
the variables and y-rows that are needed (the full fields are large):
    fields in the file are ordered (x, y, z): u, v, w, p, rho, uu, vv, ww, uv, uw, vw
    air cells: rho >= RHO_THRESHOLD;  the other cells (the panels) are set to NaN, as preprocess does ("<name>_air").
"""
import os

import numpy as np
from netCDF4 import Dataset

import config as cfg


def case_name(case):
    """P_Sx6_6_le_1_94 -> Sx6_6_le1_94_u4 (name of the time-averaged case)."""
    return case["name"].replace("P_", "", 1).replace("_le_", "_le") + "_u4"


def path(case):
    name = case_name(case)
    return os.path.join(cfg.AVG_DIR, name, f"{name}.nc")


def coordinates(case, x_xy):
    """Physical x and y [m] of the time-averaged file, from its own x and y variables.
    x_xy = x of the XY_prime plane (same periodic domain), used as a check: if the file's x does not span the same length
    (e.g. it holds grid indices), the file's grid is rescaled to the XY_prime length (same spacing in x and y) with a warning.
    Returns (x_avg, y_avg)."""
    nc = Dataset(path(case))
    x_avg = np.array(nc.variables["x"][:], dtype=float)
    y_avg = np.array(nc.variables["y"][:], dtype=float)
    nc.close()
    dx_xy = float(np.median(np.diff(x_xy)))
    length_xy = len(x_xy) * dx_xy                             # periodic length of the XY_prime plane
    dx_avg = float(np.median(np.diff(x_avg)))
    length_avg = len(x_avg) * dx_avg
    if abs(length_avg - length_xy) > 0.05 * length_xy:
        d = length_xy / len(x_avg)
        print(f"    WARNING: the time-averaged file's x spans {length_avg:.2f}, the XY_prime plane {length_xy:.2f} m; "
              f"using a uniform {d:.4f} m grid for the time-averaged file instead of its x and y variables.")
        x_avg = x_xy[0] - 0.5 * dx_xy + (np.arange(len(x_avg)) + 0.5) * d
        y_avg = (np.arange(len(y_avg)) + 0.5) * d
    print(f"    time-averaged grid: x {x_avg[0]:.2f} .. {x_avg[-1]:.2f} m ({len(x_avg)} points), "
          f"y {y_avg[0]:.2f} .. {y_avg[-1]:.2f} m ({len(y_avg)} points)")
    return x_avg, y_avg


def read_density(case):
    """rho (x, y, z) of the whole file, or None if the file is missing."""
    p = path(case)
    if not os.path.isfile(p):
        print(f"    time-averaged file: {p} not found.")
        return None
    nc = Dataset(p)
    rho = np.array(nc.variables["rho"][:], dtype=float)
    nc.close()
    return rho


def read_rows(case, names, rows):
    """The variables `names` on the y-rows `rows`, each (x, len(rows), z), panel cells NaN (rho < RHO_THRESHOLD).
    None if the file is missing."""
    p = path(case)
    if not os.path.isfile(p):
        print(f"    time-averaged file: {p} not found.")
        return None
    nc = Dataset(p)
    rho = np.array(nc.variables["rho"][:, rows, :], dtype=float)
    air = rho >= cfg.RHO_THRESHOLD
    out = {}
    for name in names:
        field = np.array(nc.variables[name][:, rows, :], dtype=float)
        out[name] = np.where(air, field, np.nan)
    nc.close()
    return out


def exists(case):
    return os.path.isfile(path(case))
