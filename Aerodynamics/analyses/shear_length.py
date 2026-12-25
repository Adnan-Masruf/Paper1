"""
Shear length scale L_s of every case.

    1. Plane-averaged U(y) (mean over x and z)
    2. Inflection point y_inf: largest dU/dy in [INFLECTION_YMIN_OVER_H h, INFLECTION_YMAX_OVER_H h],
       refined to the zero crossing of d2U/dy2 with a neighbour (linear interpolation)
    3. L_s = U(y_inf) / dU/dy(y_inf),  L_s / h  and  L_s / l_p  (l_p = h - le - LE_OFFSET, as in d'/l_p)
"""
import os

import numpy as np

import config as cfg
from core import cases, data_io
from plotting import shear_length_plots
from reports import shear_length_tables

TITLE = "Shear length L_s at the inflection point"


def output_dir():
    return cfg.SHEAR_LENGTH_DIR


def vertical_profile(field):
    """Mean over x and z of a field (x, y, z) -> profile over y."""
    field = np.asarray(field, dtype=float)
    if field.ndim == 3:
        return np.nanmean(field, axis=(0, 2))
    if field.ndim == 2:
        return np.nanmean(field, axis=0)
    return field


def safe_ratio(top, bottom):
    """top / bottom if both are finite and bottom > 0, else NaN."""
    if np.isfinite(top) and np.isfinite(bottom) and bottom > 0:
        return top / bottom
    return np.nan


def inflection_point(y, u, h):
    """y_inf, U(y_inf), dU/dy(y_inf) and L_s = U(y_inf) / dU/dy(y_inf)."""
    dudy = np.gradient(u, y, edge_order=2)
    d2udy2 = np.gradient(dudy, y, edge_order=2)

    search = (y >= cfg.INFLECTION_YMIN_OVER_H * h) & (y <= cfg.INFLECTION_YMAX_OVER_H * h)
    if not np.any(search):
        search = (y >= 0.0) & (y <= 2.0 * h)
    index = np.where(search)[0]
    k = index[np.nanargmax(dudy[index])]           # largest dU/dy in the search window

    y_inf = y[k]
    if 0 < k < len(y) - 1:
        for step in (-1, 1):                       # zero crossing of d2U/dy2 with the lower, then the upper neighbour
            j = k + step
            if np.sign(d2udy2[k]) != np.sign(d2udy2[j]) and d2udy2[j] != d2udy2[k]:
                y_inf = y[k] - d2udy2[k] * (y[j] - y[k]) / (d2udy2[j] - d2udy2[k])
                break

    u_inf = float(np.interp(y_inf, y, u))
    dudy_inf = float(np.interp(y_inf, y, dudy))
    ls = safe_ratio(u_inf, dudy_inf)
    return float(y_inf), u_inf, dudy_inf, ls


def compute_case(case):
    data = data_io.read_case(case)
    u = data_io.first_existing(data, ["u_air", "u", "U", "ubar", "u_mean"], "mean streamwise velocity")
    u_prof = vertical_profile(u)
    y_axis = data_io.prescribed_y(case)
    n = min(len(y_axis), len(u_prof))
    y = y_axis[:n]
    u_prof = u_prof[:n]
    valid = np.isfinite(y) & np.isfinite(u_prof)
    y = y[valid]
    u_y = u_prof[valid]
    h = case["h"]

    y_inf, u_inf, dudy_inf, ls = inflection_point(y, u_y, h)

    record = dict(case)
    record["lambda_p"] = cases.lambda_p(case["Sx"])
    record["l_p"] = cases.panel_extent(case)
    record["y_inf"] = y_inf
    record["y_inf_over_h"] = y_inf / h
    record["U_inf"] = u_inf
    record["dudy_inf"] = dudy_inf
    record["L_s"] = ls
    record["Ls_over_h"] = ls / h
    record["Ls_over_lp"] = ls / record["l_p"]
    return record


def run(case_list):
    os.makedirs(cfg.SHEAR_LENGTH_DIR, exist_ok=True)
    records = []
    for case in data_io.available_cases(case_list):
        print(f"  {case['label']} ...")
        records.append(compute_case(case))
    if not records:
        print("No cases processed.")
        return records
    shear_length_tables.print_summary(records)
    shear_length_tables.write_csv(records)
    shear_length_plots.plot_shear_length(records)
    return records


def replot():
    """Figure again from shear_length_summary.csv of an earlier run (the .nc files are not read)."""
    path = os.path.join(cfg.SHEAR_LENGTH_DIR, shear_length_tables.SUMMARY_NAME)
    records = data_io.read_csv(path)
    print(f"Read {len(records)} cases from {path}")
    shear_length_plots.plot_shear_length(records)
    return records
