"""
Where the data are and where the results go, on YOUR computer.

Copy this file to paths_local.py and fill in your own folders:

    cp paths_example.py paths_local.py

paths_local.py is in .gitignore, so your folders stay on your computer and are never pushed to GitHub.
"""

# instantaneous x-y plane data: one sub-folder per case, each holding XY_prime.nc
CASE_DIR = "/path/to/instanteneous_data/Perpendicular_Case/XY_PLANE"

# time-averaged 3-D data (panel mask and measured stress at h): one sub-folder per case
AVG_DIR = "/path/to/time_averaged_data/Perpendicular_Case/Non-Heated_Cases"

# y0 summary csv with the Jackson displacement height d (column "d"), e.g. from the Aerodynamics package; None to skip
D_CSV = None

# every figure and csv is written below this folder
OUTPUT_ROOT = "/path/to/output"
