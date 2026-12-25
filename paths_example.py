"""
Where the data are and where the results go, on YOUR computer.

Copy this file to paths_local.py and fill in your own folders:

    cp paths_example.py paths_local.py

paths_local.py is in .gitignore, so your folders stay on your computer and are never pushed to GitHub.
"""

# time-averaged data: one sub-folder per case, each holding <case name>.nc  (e.g. Sx5_le1_94_u4/Sx5_le1_94_u4.nc)
CASE_DIR = "/path/to/time_averaged_data/Perpendicular_Case/Non-Heated_Cases"

# every figure and csv is written below this folder
OUTPUT_ROOT = "/path/to/output/Aerodynamics_Comparisons"
