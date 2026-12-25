# Aerodynamics

Aerodynamic parameters of elevated, tilted PV-panel arrays from the time-averaged LES fields
(`<case>/<case>.nc`, fields ordered `(x, y, z)`; **y is vertical**): the Jackson displacement height `d` and the
shear length scale `L_s` at the inflection point. More analyses are added as new modules.

## How to run

```bash
pip install -r requirements.txt
cp paths_example.py paths_local.py     # then write your data and output folders in paths_local.py
python main.py
```

`paths_local.py` holds the folders of your own computer and is in `.gitignore`, so it is never pushed. Everyone who
clones the repository makes their own copy from `paths_example.py`.

Everything you normally change is at the top of **`main.py`**:

| Section | What |
|---|---|
| 1. DATA SOURCE | output sub-folders (the data folder and output root are in `paths_local.py`) |
| 2. CASES | `CASE_PAIRS`, a list of `(Sx, le)` |
| 3. WHAT TO RUN | `ANALYSES` (list of analysis modules to run, in order), `REPLOT_FROM_CSV` |

Method settings (rho threshold, CV buffers, F, the CV check figure, ...) are in **`config.py`**. The FONT RULE section
at the end of `config.py` sets the fonts of every figure, and the TITLES AND AXIS LABELS section switches the figure
title, the common legend and panel letters on or off (same settings as the Penetration Depth package).

Each run writes `run_info.txt` (date, git commit, data paths, cases) and `config_used.py` into every output folder.

The data are read with `core/io.py` (`load_case`) and `core/preprocessing.py` (`preprocess`), copies of your
`post_processing.core` modules, so the package needs nothing outside its own folder.

## Layout

```
main.py                     entry point: output sub-folders, cases, ANALYSES list
paths_example.py            template of paths_local.py (CASE_DIR, OUTPUT_ROOT); copy and fill in
config.py                   method settings
core/
    cases.py                case list, h, lambda_p, F scaling, CV buffers
    io.py                   load_case: reads one .nc file (copy of post_processing.core.io)
    preprocessing.py        preprocess: panel cells -> NaN (copy of post_processing.core.preprocessing)
    data_io.py              reading a case, physical x/y/z axes, csv helpers
    jackson.py              Jackson d: panel mask, fitted control volumes, pressure force and moment
analyses/
    displacement.py         d, d/h, (d-le)/h and d_rel for every case;  run(case_list), replot()
    shear_length.py         L_s = U/(dU/dy) at the inflection point y_inf; L_s/h and L_s/l_p
    log_law.py              y0 from u/u* = (1/kappa) ln((y-d)/y0) in the ISL: Phi check, windows W1-W3, envelope
reports/
    displacement_tables.py  displacement_height_summary.csv, printed tables
    shear_length_tables.py  shear_length_summary.csv, printed table
    log_law_tables.py       y0_fit_summary.csv, y0_fit_profiles.csv, envelope and step-check tables
plotting/
    style.py                font rule, titles, legend, panel letters, save
    displacement_plots.py   figures of d
    shear_length_plots.py   figure of L_s/h and L_s/l_p
    log_law_plots.py        Phi per le, y0 against lambda_p with envelope, u/u* profiles of all cases
```

## Outputs

**d** (`DISPLACEMENT_DIR`):

`displacement_height_summary.csv`, `d_over_h_and_internal_displacement.png` (a) d/h, b) d_rel with mean over le
and min-max envelope), `d_minus_le_over_h_vs_lambda_p.png`, and `<case>_Jackson_CV_check.png` for the
cases in `config.CV_CHECK_CASES`.

**L_s** (`SHEAR_LENGTH_DIR`): `shear_length_summary.csv`, `Ls_over_h_and_lp.png` (a) L_s/h, b) L_s/l_p).

**y0** (`LOG_LAW_DIR`): `y0_fit_summary.csv`, `y0_fit_profiles.csv`, `phi_log_layer_check_by_le.png`,
`y0_error_envelope.png`, `u_over_ustar_vs_y_minus_d_over_H.png`.

## Adding another analysis

1. Write `analyses/<name>.py` with `TITLE` (printed heading), `output_dir()` (its output folder), `run(case_list)` and
   `replot()`; reuse `core/` for reading the data.
2. Put its csv writers in `reports/<name>_tables.py` and its figures in `plotting/<name>_plots.py`.
3. Put its settings in `config.py` and its output folder in section 1 of `main.py`.
4. In `main.py`: `from analyses import <name>` and add `<name>` to `ANALYSES`. Nothing else in `main.py` changes.
