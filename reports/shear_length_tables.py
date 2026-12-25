"""csv file and printed table of the shear-length (L_s) analysis."""
import os

import numpy as np

import config as cfg
from core import data_io

SUMMARY_NAME = "shear_length_summary.csv"
COLUMNS = ("case", "label", "Sx", "le", "h", "l_p", "lambda_p", "y_inf", "y_inf_over_h", "U_inf", "dudy_inf", "L_s",
           "Ls_over_h", "Ls_over_lp")


def write_csv(records):
    """shear_length_summary.csv: one row per case."""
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
    path = os.path.join(cfg.SHEAR_LENGTH_DIR, SUMMARY_NAME)
    data_io.write_csv(path, COLUMNS, lines)
    print("Saved:", path)


def print_summary(records):
    print()
    print(f"{'case':<16}{'lambda_p':>9}{'y_inf/h':>9}{'U(y_inf)':>10}{'dU/dy':>9}{'L_s [m]':>9}{'L_s/h':>8}{'L_s/l_p':>9}")
    for r in records:
        print(f"{r['label']:<16}{r['lambda_p']:>9.4f}{r['y_inf_over_h']:>9.3f}{r['U_inf']:>10.3f}{r['dudy_inf']:>9.3f}"
              f"{r['L_s']:>9.4f}{r['Ls_over_h']:>8.4f}{r['Ls_over_lp']:>9.4f}")
