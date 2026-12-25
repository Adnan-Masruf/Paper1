"""csv files and printed table of d_p for different H."""
import os

import numpy as np

import config as cfg
from core import data_io


def write_profile_csv(r):
    """h_sensitivity_profiles_<case>.csv: y, y/h, then V_r and V_r/V_r,tip for every sector in SECTORS and H in H_SWEEP."""
    header = ["y", "y_over_h"]
    for s in cfg.SECTORS:
        for H in cfg.H_SWEEP:
            header.append(f"Vr_{s}_H{H:g}")
            header.append(f"Vr_over_Vr_tip_{s}_H{H:g}")
    lines = []
    for i in range(len(r["y"])):
        line = [f"{r['y'][i]:.5g}", f"{r['y'][i] / r['h']:.5g}"]
        for s in cfg.SECTORS:
            for H in cfg.H_SWEEP:
                line.append(f"{r['vr'][(H, s)][i]:.5g}")
                line.append(f"{r['ratio'][(H, s)][i]:.5g}")
        lines.append(line)
    path = os.path.join(cfg.H_SENSITIVITY_DIR, f"h_sensitivity_profiles_{r['case']['name']}.csv")
    data_io.write_csv(path, header, lines)
    print("Saved:", path)


def dp_rows(results):
    """One row per case, sector and H: d_p, d_p/h and whether the eddies reach the floor."""
    rows = []
    for r in results:
        c = r["case"]
        for s in cfg.SECTORS:
            for H in cfg.H_SWEEP:
                dp = r["dp"][(H, s)]
                rows.append({"case": c["label"], "Sx": c["Sx"], "le": c["le"], "h": r["h"], "sector": s, "H": H,
                             "dp": dp, "dp_over_h": dp / r["h"], "reaches_floor": int(r["floor"][(H, s)])})
    return rows


def write_dp_csv(rows):
    path = os.path.join(cfg.H_SENSITIVITY_DIR, "h_sensitivity_dp.csv")
    header = list(rows[0].keys())
    lines = []
    for row in rows:
        lines.append([data_io.fmt(v) for v in row.values()])
    data_io.write_csv(path, header, lines)
    print("Saved:", path)


def print_dp(rows):
    print(f"\nd_p / h for H = " + ", ".join(f"{H:g}" for H in cfg.H_SWEEP) + "  (last column: largest - smallest)")
    for s in cfg.SECTORS:
        cases_done = []
        for row in rows:
            if row["sector"] != s or row["case"] in cases_done:
                continue
            cases_done.append(row["case"])
            values = []
            for other in rows:
                if other["sector"] == s and other["case"] == row["case"]:
                    values.append(other["dp_over_h"])
            line = f"{row['case']:<14}{s:>10}"
            for v in values:
                line += f"{v:>8.2f}"
            line += f"{np.nanmax(values) - np.nanmin(values):>10.2f}"
            print(line)
