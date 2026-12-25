"""csv files and printed tables of the d_p / l_p and rho_v part."""
import os

import numpy as np

import config as cfg
from core.data_io import write_csv



def columns_sectors():
    """footprint / between, if they are in SECTORS."""
    out = []
    for s in ("footprint", "between"):
        if s in cfg.SECTORS:
            out.append(s)
    return out


def rho_key():
    return "rho_v" if cfg.RHO_KIND == "best" else "rho_v0"


def write_dp_csv(table):
    """dp_over_lp_summary.csv"""
    header = ["case", "Sx", "le", "lambda_p", "l_p"]
    for s in cfg.SECTORS:
        header += [f"dp_{s}", f"dp_over_lp_{s}"]
    lines = []
    for t in table:
        vals = [t["case"], t["Sx"], t["le"], f"{t['lambda_p']:.5g}", cfg.LP]
        for s in cfg.SECTORS:
            dp = t[s][0]
            vals += [f"{dp:.5g}", f"{dp / cfg.LP:.5g}"]
        lines.append(vals)
    path = os.path.join(cfg.DP_RHO_DIR, "dp_over_lp_summary.csv")
    write_csv(path, header, lines)
    print("Saved:", path)


def write_rho_csv(results):
    """rho_v_profiles.csv: y, y/h, rho_v and rho_v0 of the footprint and between columns (those in SECTORS), every case."""
    chosen = columns_sectors()
    if not chosen:
        return
    header = ["case", "Sx", "le", "y", "y_over_h"]
    for key in ("rho_v", "rho_v0"):
        for s in chosen:
            header.append(f"{key}_{s}")
    lines = []
    for r in results:
        c = r["case"]
        for i in range(len(r["y"])):
            vals = []
            for key in ("rho_v", "rho_v0"):
                for s in chosen:
                    prof = r["profs"].get(s)
                    vals.append(prof[key][i] if prof else np.nan)
            line = [c["label"], c["Sx"], c["le"], f"{r['y'][i]:.5g}", f"{r['y'][i] / c['h']:.5g}"]
            for v in vals:
                line.append(f"{v:.5g}")
            lines.append(line)
    path = os.path.join(cfg.DP_RHO_DIR, "rho_v_profiles.csv")
    write_csv(path, header, lines)
    print("Saved:", path)


def write_rho_all_columns_csv(results):
    """rho_v_profiles_all_columns.csv: rho_v over every column."""
    if "all" not in cfg.SECTORS:
        return
    lines = []
    for r in results:
        c = r["case"]
        prof = r["profs"].get("all")
        if prof is None:
            continue
        y_over_h = r["y"] / c["h"]
        for i in range(len(y_over_h)):
            lines.append([c["label"], c["Sx"], c["le"], f"{y_over_h[i]:.5g}", f"{prof[rho_key()][i]:.5g}"])
    write_csv(os.path.join(cfg.DP_RHO_DIR, "rho_v_profiles_all_columns.csv"), ["case", "Sx", "le", "y_over_h", "rho_v_all_columns"], lines)


def print_rho_summary(results):
    print("\nrho_v at mid-gap (0.5 le'): best lag | zero lag")
    header = f"{'case':<14}"
    for s in cfg.SECTORS:
        header += f"{s:>20}"
    print(header)
    for r in results:
        line = f"{r['case']['label']:<14}"
        for s in cfg.SECTORS:
            sc = r["scal"].get(s)
            if sc:
                cell = f"{sc['rho_v_mid_gap']:>8.2f} | {sc['rho_v0_mid_gap']:>6.2f}"
            else:
                cell = "n/a"
            line += f"{cell:>20}"
        print(line)
