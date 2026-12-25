"""
The calculations.  Each module has a run(case_list) function that main.py calls.

To merge another script into the package:
  1. put its calculation in analyses/<name>.py with a run(case_list) function (reuse core/ for reading the data,
     the window statistics and the panel mask);
  2. put its csv writers / printed tables in reports/<name>_tables.py and its figures in plotting/<name>_plots.py;
  3. put its settings in config.py and its output folder in main.py;
  4. add one RUN_<NAME> switch and one call in main.py.
"""
