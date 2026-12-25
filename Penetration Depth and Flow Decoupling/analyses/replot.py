"""
Make the figures again from the csv files of an earlier run, without reading the XY_prime.nc data.

    decoupling and rho_v figures   <- DECOUPLING_DIR / sigma_v_profiles_<case>.csv
    penetration and d_p/l_p figures <- PENETRATION_DIR / penetration_depth_summary.csv and penetration_profiles_<case>.csv

The eddy snapshot / occupancy maps need the 2-D fields and cannot be redrawn from csv.
Profiles are read with whatever sectors (all, footprint, between) the csv holds; figures are made for the sectors in SECTORS.
"""
import csv
import os

import numpy as np

import config as cfg
from analyses import decoupling
from core import data_io
from plotting import decoupling_plots, delta_s0_plots, dp_rho_plots, h_sensitivity_plots, penetration_plots, percolation_plots, spectra_plots
from analyses import dp_rho
from reports import spectra_tables

ALL_SECTORS = ("all", "footprint", "between")
PROFILE_NAMES = ("sigma_v", "sigma_u", "uv", "rho_v", "rho_v0")


def read_columns(path):
    """csv -> {column name: numpy array of floats} (empty cells become NaN)."""
    columns = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for name in reader.fieldnames:
            columns[name] = []
        for record in reader:
            for name in reader.fieldnames:
                columns[name].append(data_io.to_float(record[name]))
    for name in columns:
        columns[name] = np.array(columns[name])
    return columns


# =============================================================================
# DECOUPLING PROFILES
# =============================================================================
def load_decoupling_results(case_list):
    """Per case: y, the sector profiles and their summary numbers, as decoupling.analyse_case returns them."""
    results = []
    for case in case_list:
        path = os.path.join(cfg.DECOUPLING_DIR, f"sigma_v_profiles_{case['name']}.csv")
        if not os.path.isfile(path):
            print(f"SKIP: {case['label']} -- {path} not found.")
            continue
        cols = read_columns(path)
        y = cols["y"]
        profs = {}
        scal = {}
        for s in ALL_SECTORS:
            if f"{s}_rho_v" not in cols or not np.any(np.isfinite(cols[f"{s}_rho_v"])):
                continue
            profs[s] = {}
            for name in PROFILE_NAMES:
                profs[s][name] = cols[f"{s}_{name}"]
            scal[s] = decoupling.scalars(y, profs[s], case)
        results.append({"case": case, "y": y, "profs": profs, "scal": scal})
        print(f"read: {path}  (sectors: {', '.join(profs) or 'none'})")
    return results


# =============================================================================
# PENETRATION PROFILES
# =============================================================================
def load_penetration(case_list):
    """Summary rows and per-case V_r profiles (only what the figures need)."""
    summary_path = os.path.join(cfg.PENETRATION_DIR, "penetration_depth_summary.csv")
    if not os.path.isfile(summary_path):
        print(f"SKIP penetration figures: {summary_path} not found.")
        return None, []
    all_rows = data_io.read_summary_csv(summary_path)
    H = cfg.H_THRESHOLD
    rows = []
    results = []
    for case in case_list:
        row = None
        for candidate in all_rows:
            if candidate["case"] == case["label"]:
                row = candidate
        if row is None:
            print(f"SKIP: {case['label']} -- not in {summary_path}.")
            continue
        rows.append(row)
        path = os.path.join(cfg.PENETRATION_DIR, f"penetration_profiles_{case['name']}.csv")
        if not os.path.isfile(path):
            print(f"SKIP profiles: {case['label']} -- {path} not found.")
            continue
        cols = read_columns(path)
        r = {"case": case, "y": cols["y"], "h": row["h"], "le_lo": row["le_prime"], "ratio": {}, "dp": {}, "ratio_allnorm": {}}
        for s in ALL_SECTORS:
            r["ratio"][(H, s)] = cols[f"Vr_over_Vr_tip_{s}"]
            r["dp"][(H, s)] = row[f"dp_{s}"]
        r["ratio_allnorm"]["footprint"] = cols["Vr_footprint_over_Vr_tip_all"]
        r["ratio_allnorm"]["between"] = cols["Vr_between_over_Vr_tip_all"]
        results.append(r)
        print(f"read: {path}")
    return rows, results


# =============================================================================
# RUN
# =============================================================================
def load_delta_s0_results(case_list):
    """Per case: y and the Delta S0 profiles per sector, from delta_s0_profiles_<case>.csv."""
    results = []
    for case in case_list:
        path = os.path.join(cfg.DELTA_S0_DIR, f"delta_s0_profiles_{case['name']}.csv")
        if not os.path.isfile(path):
            print(f"SKIP: {case['label']} -- {path} not found.")
            continue
        cols = read_columns(path)
        profs = {}
        for s in ALL_SECTORS:
            if f"{s}_dS0" not in cols:
                continue
            profs[s] = {}
            for name in ("dS0", "dS0_quadrant", "dS_tip", "dS_tip_quadrant"):
                if f"{s}_{name}" in cols:
                    profs[s][name] = cols[f"{s}_{name}"]
        results.append({"case": case, "y": cols["y"], "profs": profs})
        print(f"read: {path}")
    return results


def load_spectra_results(case_list):
    """Per case: the raw / filtered spectra from spectra_<case>.csv (the heights are read from the column names)."""
    results = []
    for case in case_list:
        path = os.path.join(cfg.SPECTRA_DIR, f"spectra_{case['name']}.csv")
        if not os.path.isfile(path):
            print(f"SKIP: {case['label']} -- {path} not found.")
            continue
        cols = read_columns(path)
        y_over_h = []
        for name in cols:
            if name.startswith("kxE_u_raw_at_"):
                y_over_h.append(float(name[len("kxE_u_raw_at_"):-1]))
        spec = {}
        for comp in ("u_raw", "u_flt", "v_raw", "v_flt"):
            spec[comp] = []
            for yh in y_over_h:
                spec[comp].append(cols[spectra_tables.column_name(comp, yh)])
            spec[comp] = np.array(spec[comp])
        results.append({"case": case, "h": case["h"], "y_rows": np.array(y_over_h) * case["h"], "lambda_x": cols["lambda_x"],
                        "modes": cols["mode"], "removed": cols["removed"] > 0.5, "spec": spec})
        print(f"read: {path}")
    return results


def load_percolation_results(case_list):
    """Per case: H, N/N_max and A_largest/A_total from percolation_<case>.csv."""
    results = []
    for case in case_list:
        path = os.path.join(cfg.PERCOLATION_DIR, f"percolation_{case['name']}.csv")
        if not os.path.isfile(path):
            print(f"SKIP: {case['label']} -- {path} not found.")
            continue
        cols = read_columns(path)
        results.append({"case": case, "H": cols["H"], "n_mean": cols["N_mean"], "n_over_max": cols["N_over_N_max"],
                        "largest_over_total": cols["A_largest_over_A_total"]})
        print(f"read: {path}")
    return results


def load_h_sensitivity(case_list):
    """Profiles per case and the d_p rows, from h_sensitivity_profiles_<case>.csv and h_sensitivity_dp.csv."""
    path = os.path.join(cfg.H_SENSITIVITY_DIR, "h_sensitivity_dp.csv")
    if not os.path.isfile(path):
        print(f"SKIP: {path} not found.")
        return [], []
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for record in csv.DictReader(f):
            row = {}
            for key, value in record.items():
                if key in ("case", "sector"):
                    row[key] = value
                else:
                    row[key] = data_io.to_float(value)
            rows.append(row)
    results = []
    for case in case_list:
        path = os.path.join(cfg.H_SENSITIVITY_DIR, f"h_sensitivity_profiles_{case['name']}.csv")
        if not os.path.isfile(path):
            print(f"SKIP: {case['label']} -- {path} not found.")
            continue
        cols = read_columns(path)
        r = {"case": case, "y": cols["y"], "h": case["h"], "ratio": {}, "dp": {}}
        for s in cfg.SECTORS:
            for H in cfg.H_SWEEP:
                r["ratio"][(H, s)] = cols[f"Vr_over_Vr_tip_{s}_H{H:g}"]
                r["dp"][(H, s)] = np.nan
                for row in rows:
                    if row["case"] == case["label"] and row["sector"] == s and np.isclose(row["H"], H):
                        r["dp"][(H, s)] = row["dp"]
        results.append(r)
        print(f"read: {path}")
    return results, rows


def run(case_list, run_decoupling=True, run_penetration=True, run_dp=True, run_rho=True, run_delta_s0=False, run_spectra=False,
        run_percolation=False, run_h_sensitivity=False,
        run_eddy_panels=False):
    decoupling_results = None
    if run_decoupling or run_rho:
        decoupling_results = load_decoupling_results(case_list)
    if run_decoupling and decoupling_results:
        os.makedirs(cfg.DECOUPLING_DIR, exist_ok=True)
        for s in cfg.SECTORS:
            decoupling_plots.plot_sector(decoupling_results, s)

    rows = None
    if run_penetration or run_dp:
        rows, pen_results = load_penetration(case_list)
        if run_penetration and rows:
            if pen_results:
                penetration_plots.plot_profiles(pen_results, "all", "penetration_Vr_profiles.png")
                penetration_plots.plot_sectors(pen_results, norm="own")
                penetration_plots.plot_sectors(pen_results, norm="all")
            penetration_plots.plot_summary(rows)
            penetration_plots.plot_sector_depths(rows)

    if run_dp and rows:
        os.makedirs(cfg.DP_RHO_DIR, exist_ok=True)
        dp_rho_plots.plot_dp_over_lp(dp_rho.dp_table(rows))
    if run_rho and decoupling_results:
        os.makedirs(cfg.DP_RHO_DIR, exist_ok=True)
        dp_rho_plots.plot_rho(decoupling_results)
        dp_rho_plots.plot_rho_all_columns(decoupling_results)
    if run_delta_s0:
        ds0_results = load_delta_s0_results(case_list)
        if ds0_results:
            for s in cfg.SECTORS:
                for kind in cfg.DELTA_S0_PLOTS:
                    delta_s0_plots.plot_profiles(ds0_results, s, kind)
    if run_spectra:
        for r in load_spectra_results(case_list):
            spectra_plots.plot_case(r)
    if run_percolation:
        perc_results = load_percolation_results(case_list)
        if perc_results:
            percolation_plots.plot_diagram(perc_results)

    if run_h_sensitivity:
        hs_results, hs_rows = load_h_sensitivity(case_list)
        for s in cfg.SECTORS:
            if hs_results:
                h_sensitivity_plots.plot_profiles(hs_results, s)
            if hs_rows:
                h_sensitivity_plots.plot_dp(hs_rows, s)
    if run_eddy_panels:
        from analyses import eddy_panels
        from plotting import eddy_panel_plots
        panels = eddy_panels.load(case_list)
        if panels:
            eddy_panel_plots.plot_snapshot(panels)
            eddy_panel_plots.plot_average(panels)
