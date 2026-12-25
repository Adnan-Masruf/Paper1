"""
Jackson displacement height d of every case, and its normalised forms against lambda_p:

    d / h                                  displacement height over panel top
    (d - le) / h                           displacement above the clearance, over panel top
    d_rel = (d - le'') / (h - le'')        internal relative displacement, le'' = le + LE_OFFSET

The method (control volumes and pressure integrals) is in core/jackson.py.
"""
import os

import numpy as np

import config as cfg
from core import cases, data_io, jackson
from plotting import displacement_plots
from reports import displacement_tables

TITLE = "Jackson displacement height d"


def output_dir():
    return cfg.DISPLACEMENT_DIR


def compute_case(case, drop_last_cv):
    """d of one case; also draws the CV check figure if the case is in CV_CHECK_CASES."""
    data = data_io.read_case(case)
    x, y, z = data_io.grid_axes(data, case)
    pressure = data_io.first_existing(data, ["p_air", "p", "P"], "pressure")
    density = data_io.first_existing(data, ["rho_air", "rho"], "density")

    factor = 1.0
    if cases.must_scale(case):
        factor = cfg.F
    pressure = factor**2 * pressure

    match_faces = np.isclose(case["le"], 0.0)          # ground-mounted panels: matched lower / upper faces
    d, geometry = jackson.displacement_height(pressure, density, x, y, z, cases.cv_buffers(case), match_faces, drop_last_cv)

    if case["label"] in cfg.CV_CHECK_CASES:
        u = factor * data_io.first_existing(data, ["u_air", "u", "U", "u_mean"], "mean streamwise velocity")
        v = factor * data_io.first_existing(data, ["v_air", "v", "V", "v_mean"], "mean vertical velocity")
        displacement_tables.print_cv_check(case, geometry)
        displacement_plots.plot_cv_check(u, v, x, y, case, geometry, d)
    return d


def make_record(case, d):
    """One row of the summary: the case, lambda_p, d and its normalised forms."""
    h = case["h"]
    le = case["le"]
    record = dict(case)
    record["lambda_p"] = cases.lambda_p(case["Sx"])
    record["d"] = d
    record["d_over_h"] = np.nan
    record["d_minus_le_over_h"] = np.nan
    record["d_rel"] = np.nan
    if np.isfinite(d) and h > 0.0:
        record["d_over_h"] = d / h
        record["d_minus_le_over_h"] = (d - le) / h
    lp = cases.panel_extent(case)
    if np.isfinite(d) and lp > 0.0:
        record["d_rel"] = (d - (le + cfg.LE_OFFSET)) / lp
    return record


def run(case_list):
    os.makedirs(cfg.DISPLACEMENT_DIR, exist_ok=True)
    records = []
    for case in case_list:
        if data_io.find_case_path(case) is None:
            print(f"SKIP: {case['label']} -- no data in {os.path.join(cfg.CASE_DIR, case['name'])}")
            continue
        print(f"  {case['label']} ...")
        drop_last_cv = case["label"] in cfg.DROP_LAST_CV_CASES
        d = compute_case(case, drop_last_cv)
        records.append(make_record(case, d))

    if not records:
        print("No cases processed.")
        return records
    displacement_tables.print_summary(records)
    displacement_tables.write_csv(records)
    plot_all(records)
    return records


def replot():
    """Figures again from displacement_height_summary.csv of an earlier run (the .nc files are not read)."""
    path = os.path.join(cfg.DISPLACEMENT_DIR, displacement_tables.SUMMARY_NAME)
    records = data_io.read_csv(path)
    print(f"Read {len(records)} cases from {path}")
    plot_all(records)
    return records


def plot_all(records):
    displacement_plots.plot_d_combined(records)
    displacement_plots.plot_d_minus_le_over_h(records)
