"""csv file and printed tables of the displacement-height analysis."""
import os

import numpy as np

import config as cfg
from core import data_io

SUMMARY_NAME = "displacement_height_summary.csv"
COLUMNS = ("case", "label", "Sx", "le", "h", "lambda_p", "d", "d_over_h", "d_minus_le_over_h", "d_rel")


def write_csv(records):
    """displacement_height_summary.csv: one row per case."""
    lines = []
    for r in records:
        line = []
        for key in COLUMNS:
            if key == "case":
                value = r["name"]
            else:
                value = r[key]
            if isinstance(value, (float, np.floating)):
                value = f"{value:.6g}"
            line.append(value)
        lines.append(line)
    path = os.path.join(cfg.DISPLACEMENT_DIR, SUMMARY_NAME)
    data_io.write_csv(path, COLUMNS, lines)
    print("Saved:", path)


def print_summary(records):
    print()
    print(f"{'case':<16}{'lambda_p':>10}{'d [m]':>10}{'d/h':>9}{'(d-le)/h':>10}{'d_rel':>9}")
    for r in records:
        print(f"{r['label']:<16}{r['lambda_p']:>10.4f}{r['d']:>10.4f}{r['d_over_h']:>9.4f}"
              f"{r['d_minus_le_over_h']:>10.4f}{r['d_rel']:>9.4f}")


def print_cv_check(case, geometry):
    """Force, moment and d_i of every CV of one case."""
    print(f"\n{case['label']} CV check: {len(geometry['cvs'])} CVs used, {len(geometry['excluded_cvs'])} excluded")
    for i in range(len(geometry["cvs"])):
        force = geometry["forces"][i]
        moment = geometry["moments"][i]
        info = geometry["face_info"][i]
        d_i = np.nan
        if np.isfinite(force) and not np.isclose(force, 0.0):
            d_i = moment / force
        f0, f1 = info["fraction_interval"]
        print(f"  CV {i + 1:02d}: fraction = [{f0:.4f}, {f1:.4f}], L_lower = L_upper = {info['matched_length']:.4f} m, "
              f"D = {force:.6e}, M = {moment:.6e}, d_i = {d_i:.4f} m")
