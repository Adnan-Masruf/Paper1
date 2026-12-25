"""csv files and printed tables of the log-law (y0) fit."""
import csv
import os

import numpy as np

import config as cfg
from core import data_io

SUMMARY_NAME = "y0_fit_summary.csv"
PROFILES_NAME = "y0_fit_profiles.csv"
TEXT_COLUMNS = ("case", "label")


def summary_columns():
    columns = ["case", "label", "Sx", "lambda_p", "le", "h", "H", "d", "ustar", "ustar_imposed", "tau_max", "y_tau_max",
               "y_low", "y_up", "n_points", "n_windows", "y0", "y0_median", "y0_min", "y0_max",
               "d_prime", "y0_dprime", "y0_min_dprime", "y0_max_dprime", "phi_mean", "phi_min", "phi_max"]
    for name, b, a in cfg.LOG_WINDOWS:
        for key in ("y_low_", "y_up_", "n_", "y0_", "y0_min_", "y0_max_"):
            columns.append(key + name)
    columns += ["env_win_low", "env_win_high", "env_all_low", "env_all_high"]
    return columns


def as_text(value):
    if isinstance(value, (float, np.floating)):
        return f"{value:.6g}"
    return value


def write_summary_csv(records):
    """y0_fit_summary.csv: one row per case (d, u*, y0 of W1, y0 with d' = d - le, Phi, W1-W3, envelope)."""
    columns = summary_columns()
    lines = []
    for r in records:
        line = []
        for key in columns:
            if key == "case":
                line.append(r["name"])
            else:
                line.append(as_text(r[key]))
        lines.append(line)
    path = os.path.join(cfg.LOG_LAW_DIR, SUMMARY_NAME)
    data_io.write_csv(path, columns, lines)
    print("Saved:", path)


def write_profiles_csv(records):
    """y0_fit_profiles.csv: (y - d)/H, u/u*, Phi and in_W1 (1/0) of every case, y = h ... PROFILE_FRACTION * H."""
    lines = []
    for r in records:
        for k in range(len(r["xi"])):
            lines.append([r["name"], f"{r['xi'][k]:.6g}", f"{r['u_plus'][k]:.6g}", f"{r['phi'][k]:.6g}",
                          int(r["in_fit"][k])])
    path = os.path.join(cfg.LOG_LAW_DIR, PROFILES_NAME)
    data_io.write_csv(path, ["case", "y_minus_d_over_H", "u_over_ustar", "phi", "in_W1"], lines)
    print("Saved:", path)


def read_csv_files():
    """Records from the two csv files of an earlier run (for REPLOT_FROM_CSV)."""
    records = data_io.read_csv(os.path.join(cfg.LOG_LAW_DIR, SUMMARY_NAME))
    profiles = {}
    with open(os.path.join(cfg.LOG_LAW_DIR, PROFILES_NAME), newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            name = row["case"]
            if name not in profiles:
                profiles[name] = {"xi": [], "u_plus": [], "phi": [], "in_fit": []}
            profiles[name]["xi"].append(float(row["y_minus_d_over_H"]))
            profiles[name]["u_plus"].append(float(row["u_over_ustar"]))
            profiles[name]["phi"].append(data_io.to_float(row["phi"]))
            profiles[name]["in_fit"].append(row["in_W1"] == "1")
    for r in records:
        r["name"] = r["case"]
        p = profiles[r["case"]]
        r["xi"] = np.array(p["xi"])
        r["u_plus"] = np.array(p["u_plus"])
        r["phi"] = np.array(p["phi"])
        r["in_fit"] = np.array(p["in_fit"])
    return records


# =============================================================================
# PRINTED TABLES
# =============================================================================
def print_case(case, d, ustar, tau_max, y_tau_max, tau_source, phi, windows):
    w1 = windows[0]
    phi_text = "n/a"
    if w1["n"] > 0:
        phi_text = f"{np.nanmean(phi[w1['inside']]):.2f}"
    print(f"    d = {d:.3f} m, u* = {ustar:.4f} (max total stress {tau_max:.5f} at y = {y_tau_max:.2f} m, "
          f"stress: {tau_source}), mean Phi in W1 = {phi_text}")
    for win in windows:
        if np.isfinite(win["y0"]):
            y0_text = f"y0 = {win['y0']:.4f} m"
        else:
            y0_text = f"SKIP (fewer than {cfg.N_MIN} points)"
        print(f"      {win['name']}: y = {win['y_low']:.2f} - {win['y_up']:.2f} m, {win['n']} points, {y0_text}")


def print_envelope(records):
    print(f"\nError envelope around y0 (W1):  window = all sub-windows of W1,  total = window and d -+ {cfg.DY_GRID} m")
    for r in records:
        y0 = r["y0"]
        print(f"  {r['label']:<16} y0 = {y0:.4f} m;  window: -{100 * (y0 - r['env_win_low']) / y0:.1f}% "
              f"/ +{100 * (r['env_win_high'] - y0) / y0:.1f}%;  total: -{100 * (y0 - r['env_all_low']) / y0:.1f}% "
              f"/ +{100 * (r['env_all_high'] - y0) / y0:.1f}%")


def print_step_check(records):
    """Does the dense / sparse step survive?  mean y0 (Sx >= 10) / mean y0 (Sx <= 6.6), for each le and window."""
    print("\nStep check: mean y0 of Sx >= 10 divided by mean y0 of Sx <= 6.6")
    le_values = sorted(set(r["le"] for r in records))
    for le in le_values:
        text = f"  le = {le:g} :"
        for name, b, a in cfg.LOG_WINDOWS:
            dense = []
            sparse = []
            for r in records:
                value = r["y0_" + name]
                if not np.isclose(r["le"], le) or not np.isfinite(value):
                    continue
                if r["Sx"] <= 6.6:
                    dense.append(value)
                if r["Sx"] >= 10.0:
                    sparse.append(value)
            if dense and sparse:
                text += f"   {name} = {np.mean(sparse) / np.mean(dense):.2f}"
            else:
                text += f"   {name} = n/a"
        print(text)
