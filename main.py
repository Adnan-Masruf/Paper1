#!/usr/bin/env python3
"""
Aerodynamics: one entry point for every analysis.

    python main.py

1. DATA SOURCE   where the data are and where the results go      (edit below)
2. CASES         which (Sx, le) cases to process                    (edit below)
3. WHAT TO RUN   the list of analysis modules to run                (edit below)
Method settings (thresholds, CV buffers, plot style, ...) are in config.py.

Every run also writes run_info.txt (date, git commit, data source, cases) and config_used.py into each output folder,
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
from analyses import displacement, log_law, shear_length

# =============================================================================
# 1. DATA SOURCE  (your folders are in paths_local.py, which is not pushed to GitHub; the sub-folders are set here)
# =============================================================================
try:
    import paths_local
except ImportError:
    sys.exit("paths_local.py not found.  Copy paths_example.py to paths_local.py and write your data and output "
             "folders in it:\n    cp paths_example.py paths_local.py")

cfg.CASE_DIR = paths_local.CASE_DIR
OUTPUT_ROOT = paths_local.OUTPUT_ROOT
cfg.DISPLACEMENT_DIR = os.path.join(OUTPUT_ROOT, "d-Ls")
cfg.SHEAR_LENGTH_DIR = os.path.join(OUTPUT_ROOT, "d-Ls")
cfg.LOG_LAW_DIR = os.path.join(OUTPUT_ROOT, "y0_log_law")

# =============================================================================
# 2. CASES  (Sx, le); comment a line out to skip that case
# =============================================================================
CASE_PAIRS = [
    # (5.0, 0.0),
    (5.0, 1.94), (5.0, 2.91), (5.0, 3.88),
    (6.6, 1.94), (6.6, 2.91), (6.6, 3.88),
    (10.0, 1.94), (10.0, 2.91), (10.0, 3.88),
    (13.2, 1.94), (13.2, 2.91), (13.2, 3.88),
    (20.0, 1.94), (20.0, 2.91), (20.0, 3.88),
]

# =============================================================================
# 3. WHAT TO RUN  (run in this order; comment a line out to skip it)
# =============================================================================
ANALYSES = [
    # displacement,        # Jackson displacement height d: d/h, (d-le)/h and d_rel against lambda_p
    # shear_length,        # shear length L_s = U/(dU/dy) at the inflection point: L_s/h and L_s/l_p
    log_law,               # y0 from the log law in the ISL: Phi check, y0 against lambda_p, u/u* profiles
]

REPLOT_FROM_CSV = False    # True: only redraw the figures of the modules above from the csv files of an earlier run
                           # (fast, the .nc data are not read)


# =============================================================================
# Below: runs every module of ANALYSES.  A new analysis needs no change here: write analyses/<name>.py with
# TITLE, output_dir(), run(case_list) and replot(), import it at the top and add it to ANALYSES.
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


def module_name(module):
    """analyses.log_law -> log_law"""
    return module.__name__.split(".")[-1]


def write_run_info(out_dir, case_list):
    """run_info.txt and config_used.py in out_dir."""
    os.makedirs(out_dir, exist_ok=True)
    here = os.path.dirname(os.path.abspath(__file__))
    labels = []
    for c in case_list:
        labels.append(c["label"])
    names = []
    for module in ANALYSES:
        names.append(module_name(module))
    with open(os.path.join(out_dir, "run_info.txt"), "w", encoding="utf-8") as f:
        f.write(f"date        : {datetime.now().isoformat(timespec='seconds')}\n")
        f.write(f"git commit  : {git_commit()}\n")
        f.write(f"python      : {sys.version.split()[0]}\n")
        f.write(f"CASE_DIR    : {cfg.CASE_DIR}\n")
        f.write(f"cases       : {', '.join(labels)}\n")
        f.write(f"run         : {', '.join(names)}\n")
    shutil.copy(os.path.join(here, "config.py"), os.path.join(out_dir, "config_used.py"))


def main():
    warnings.filterwarnings("ignore", message="Mean of empty slice")
    warnings.filterwarnings("ignore", message="invalid value encountered")

    case_list = cases.build_cases(CASE_PAIRS)
    for module in ANALYSES:
        print(f"\n=== {module.TITLE} ===")
        if REPLOT_FROM_CSV:
            module.replot()
        else:
            write_run_info(module.output_dir(), case_list)
            module.run(case_list)
    print("Done.")


if __name__ == "__main__":
    main()
