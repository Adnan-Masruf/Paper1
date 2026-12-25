#!/usr/bin/env python3
"""
Penetration Depth and Flow Decoupling: one entry point for every analysis.

    python main.py

1. DATA SOURCE   where the data are and where the results go      (edit below)
2. CASES         which (Sx, le) cases to process                    (edit below)
3. WHAT TO RUN   one switch per analysis                            (edit below)
Method settings (window length, thresholds, plot style, ...) are in config.py.

Every run also writes run_info.txt (date, git commit, data source, cases and a copy of config.py) into each output folder,
so every figure and csv can be traced back to the code and settings that made it.
"""
import os
import shutil
import subprocess
import sys
import warnings
from datetime import datetime

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from core import cases

# =============================================================================
# 1. DATA SOURCE  (your folders are in paths_local.py, which is not pushed to GitHub; the sub-folders are set here)
# =============================================================================
try:
    import paths_local
except ImportError:
    sys.exit("paths_local.py not found.  Copy paths_example.py to paths_local.py and write your data and output "
             "folders in it:\n    cp paths_example.py paths_local.py")

cfg.CASE_DIR = paths_local.CASE_DIR
cfg.FILE_NAME = "XY_prime.nc"
cfg.AVG_DIR = paths_local.AVG_DIR
cfg.D_CSV = paths_local.D_CSV

OUTPUT_ROOT = paths_local.OUTPUT_ROOT
cfg.DECOUPLING_DIR = os.path.join(OUTPUT_ROOT, "Sigma_v_decoupling")
cfg.PENETRATION_DIR = os.path.join(OUTPUT_ROOT, "Penetration_depth")
cfg.DP_RHO_DIR = os.path.join(OUTPUT_ROOT, "Penetration_depth")
cfg.DELTA_S0_DIR = os.path.join(OUTPUT_ROOT, "Delta_S0")
cfg.SPECTRA_DIR = os.path.join(OUTPUT_ROOT, "Penetration_depth", "Spectra")
cfg.PERCOLATION_DIR = os.path.join(OUTPUT_ROOT, "Penetration_depth", "Percolation")
cfg.H_SENSITIVITY_DIR = os.path.join(OUTPUT_ROOT, "Penetration_depth", "H_sensitivity")
cfg.EDDY_PANELS_DIR = os.path.join(OUTPUT_ROOT, "Penetration_depth", "Eddy_panels")

# =============================================================================
# 2. CASES  (keep the commas, also for a single value)
# =============================================================================
SX_LIST = (6.6, 10.0, 20.0)          # any of 5, 6.6, 10, 13.2, 20
LE_LIST = (1.94, 2.91, 3.88)         # any of 1.94, 2.91, 3.88

# =============================================================================
# 3. WHAT TO RUN
# =============================================================================
RUN_DECOUPLING = True                # sigma_v, -u'v', rho_v profiles and decoupling summary
RUN_PENETRATION = True               # turbulence-penetration depth d_p (slow: eddy labelling)
RUN_DP_OVER_LP = True                # d_p / l_p against lambda_p
RUN_RHO_PROFILES = True              # rho_v of footprint / between columns, and of all columns
RUN_DELTA_S0 = True                  # sweep - ejection stress fraction Delta S0 from third-order moments (plot height: config.py)
RUN_SPECTRA = True                   # raw vs filtered x-spectra at a few heights (check of the penetration filter)
RUN_PERCOLATION = True               # percolation diagram: N/N_max and A_largest/A_total against H (choice of H = 1.6)
RUN_H_SENSITIVITY = True             # V_r/V_r,tip profiles and d_p for every H in H_SWEEP (1.2, 1.6, 2.0)
RUN_EDDY_PANELS = True               # six-panel eddy maps (snapshot and average), Sx 6.6/10/20 x le 1.94/3.88

REPLOT_FROM_CSV = False              # True: only redraw the figures of the switches above from the csv files of an earlier
                                     # run (fast, the .nc data are not read; eddy maps are not redrawn)


# =============================================================================
def git_commit():
    """Current git commit of this folder, or a note if it is not a git repository."""
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=here, stderr=subprocess.DEVNULL, text=True).strip()
        dirty = subprocess.check_output(["git", "status", "--porcelain"], cwd=here, stderr=subprocess.DEVNULL, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return "not a git repository"
    if dirty:
        return commit + " (with uncommitted changes)"
    return commit


def write_run_info(out_dir, case_list):
    """run_info.txt and config_used.py in out_dir."""
    os.makedirs(out_dir, exist_ok=True)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(out_dir, "run_info.txt"), "w", encoding="utf-8") as f:
        f.write(f"date        : {datetime.now().isoformat(timespec='seconds')}\n")
        f.write(f"git commit  : {git_commit()}\n")
        f.write(f"python      : {sys.version.split()[0]}\n")
        f.write(f"CASE_DIR    : {cfg.CASE_DIR}\n")
        f.write(f"FILE_NAME   : {cfg.FILE_NAME}\n")
        f.write(f"AVG_DIR     : {cfg.AVG_DIR}\n")
        f.write(f"D_CSV       : {cfg.D_CSV}\n")
        f.write(f"cases       : {', '.join(c['label'] for c in case_list)}\n")
        f.write(f"run         : decoupling={RUN_DECOUPLING}, penetration={RUN_PENETRATION}, "
                f"dp_over_lp={RUN_DP_OVER_LP}, rho_profiles={RUN_RHO_PROFILES}, delta_s0={RUN_DELTA_S0}, "
                f"spectra={RUN_SPECTRA}, percolation={RUN_PERCOLATION}, "
                f"h_sensitivity={RUN_H_SENSITIVITY}, eddy_panels={RUN_EDDY_PANELS}\n")
    shutil.copy(os.path.join(here, "config.py"), os.path.join(out_dir, "config_used.py"))


def main():
    warnings.filterwarnings("ignore", message="Mean of empty slice")
    warnings.filterwarnings("ignore", message="Degrees of freedom")
    warnings.filterwarnings("ignore", message="invalid value encountered")

    from analyses import decoupling, delta_s0, dp_rho, eddy_panels, h_sensitivity, penetration, percolation, spectra

    case_list = cases.build_cases(SX_LIST, LE_LIST)
    out_dirs = []
    if RUN_DECOUPLING:
        out_dirs.append(cfg.DECOUPLING_DIR)
    if RUN_PENETRATION:
        out_dirs.append(cfg.PENETRATION_DIR)
    if RUN_DP_OVER_LP or RUN_RHO_PROFILES:
        out_dirs.append(cfg.DP_RHO_DIR)
    if RUN_DELTA_S0:
        out_dirs.append(cfg.DELTA_S0_DIR)
    if RUN_SPECTRA:
        out_dirs.append(cfg.SPECTRA_DIR)
    if RUN_PERCOLATION:
        out_dirs.append(cfg.PERCOLATION_DIR)
    if RUN_H_SENSITIVITY:
        out_dirs.append(cfg.H_SENSITIVITY_DIR)
    if RUN_EDDY_PANELS:
        out_dirs.append(cfg.EDDY_PANELS_DIR)
    if not REPLOT_FROM_CSV:                      # a replot leaves the run_info of the run that made the csv files
        for out_dir in sorted(set(out_dirs)):
            write_run_info(out_dir, case_list)

    if REPLOT_FROM_CSV:
        from analyses import replot
        print("\n=== Figures from the csv files of an earlier run ===")
        replot.run(case_list, RUN_DECOUPLING, RUN_PENETRATION, RUN_DP_OVER_LP, RUN_RHO_PROFILES, RUN_DELTA_S0, RUN_SPECTRA,
                   RUN_PERCOLATION, RUN_H_SENSITIVITY, RUN_EDDY_PANELS)
        print("Done.")
        return

    decoupling_results = None
    penetration_rows = None
    penetration_results = None
    if RUN_DECOUPLING:
        print("\n=== Decoupling (sigma_v, -u'v', rho_v) ===")
        decoupling_results = decoupling.run(case_list)
    if RUN_PENETRATION:
        print("\n=== Turbulence-penetration depth d_p ===")
        penetration_rows, penetration_results = penetration.run(case_list)
    if RUN_DP_OVER_LP or RUN_RHO_PROFILES:
        print("\n=== d_p / l_p and rho_v plots ===")
        dp_rho.run(case_list, decoupling_results, penetration_rows, run_dp=RUN_DP_OVER_LP, run_rho=RUN_RHO_PROFILES)
    if RUN_DELTA_S0:
        print("\n=== Delta S0 (sweep - ejection) ===")
        delta_s0.run(case_list)
    if RUN_SPECTRA:
        print("\n=== Raw vs filtered x-spectra ===")
        spectra.run(case_list)
    if RUN_PERCOLATION:
        print("\n=== Percolation diagram ===")
        percolation.run(case_list)
    if RUN_H_SENSITIVITY:
        print("\n=== d_p for H = " + ", ".join(f"{H:g}" for H in cfg.H_SWEEP) + " ===")
        h_sensitivity.run(case_list, penetration_results)
    if RUN_EDDY_PANELS:
        print("\n=== Six-panel eddy maps ===")
        eddy_panels.run(case_list, penetration_results)
    print("Done.")


if __name__ == "__main__":
    main()
