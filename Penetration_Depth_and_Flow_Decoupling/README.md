# Penetration Depth and Flow Decoupling

Turbulence-penetration depth and canopy (flow) decoupling under elevated, tilted PV-panel arrays, from instantaneous
x-y planes of LES (`XY_prime.nc`, dims `time, y, x`; **y is vertical**, so the vertical velocity is `v`).

## How to run

```bash
pip install -r requirements.txt
cp paths_example.py paths_local.py     # once: then write your own data and output folders in paths_local.py
python main.py
```

Your folders (`CASE_DIR`, `AVG_DIR`, `D_CSV`, `OUTPUT_ROOT`) live in **`paths_local.py`**, which is in `.gitignore`, so they
stay on your computer and are never pushed to GitHub. `paths_example.py` is the template that is pushed.

Everything you normally change is at the top of **`main.py`**:

| Section | What |
|---|---|
| 1. DATA SOURCE | output sub-folders (your own folders come from `paths_local.py`) |
| 2. CASES | `SX_LIST`, `LE_LIST` |
| 3. WHAT TO RUN | one `RUN_...` switch per analysis (table below), and `REPLOT_FROM_CSV` |

### What to run (section 3 of `main.py`)

| Switch | What it does | Output folder |
|---|---|---|
| `RUN_DECOUPLING` | sigma_v, -u'v' and rho_v profiles and the decoupling summary | `Sigma_v_decoupling/` |
| `RUN_PENETRATION` | turbulence-penetration depth d_p (slow: eddy labelling) | `Penetration_depth/` |
| `RUN_DP_OVER_LP` | d_p / l_p against lambda_p | `Penetration_depth/` |
| `RUN_RHO_PROFILES` | rho_v of footprint / between columns, and of all columns | `Penetration_depth/` |
| `RUN_DELTA_S0` | sweep - ejection stress fraction Delta S0 from third-order moments | `Delta_S0/` |
| `RUN_SPECTRA` | raw vs filtered x-spectra at a few heights (check of the penetration filter) | `Penetration_depth/Spectra/` |
| `RUN_PERCOLATION` | percolation diagram N/N_max and A_largest/A_total against H (choice of H = 1.6) | `Penetration_depth/Percolation/` |
| `RUN_H_SENSITIVITY` | V_r/V_r,tip profiles and d_p for every H in `H_SWEEP` (1.2, 1.6, 2.0) | `Penetration_depth/H_sensitivity/` |
| `RUN_EDDY_PANELS` | six-panel eddy maps (snapshot and average), Sx 6.6/10/20 x le 1.94/3.88 | `Penetration_depth/Eddy_panels/` |
| `REPLOT_FROM_CSV` | `True`: only redraw the figures of the switches that are on, from the csv files of an earlier run (fast, the .nc data are not read; the six-panel eddy maps come from their saved .npz, the per-case `eddies_<case>.png` maps are not redrawn) | same folders |

All folders are below `OUTPUT_ROOT` from `paths_local.py`.

Method settings (window length `N_STEPS`, thresholds `H_THRESHOLD`, `VR_RATIO`, filter, ...) are in **`config.py`**. The FONT RULE section at the end of `config.py` sets the font family, sizes, boldness and tick marks of every figure, and the TITLES AND AXIS LABELS section switches figure titles, subplot titles and common x / y labels on or off.

Each run writes `run_info.txt` (date, git commit, data paths, cases) and `config_used.py` (a copy of `config.py`) into
every output folder, so each figure can be traced back to the exact code and settings.

## Layout

```
main.py                    entry point: data source, cases, run switches
paths_example.py           template for paths_local.py (your folders, not in git)
config.py                  method settings
core/                      shared building blocks
    cases.py               case list, h, le', u*, number of panels, lambda_p
    data_io.py             reading XY_prime.nc (valid snapshots, window, chunks), csv helpers
    statistics.py          window mean, solid cells, variances, lagged v' correlation
    panels.py              plate mask (density or geometry) and x-sectors: all / footprint / between
analyses/                  the calculations, one module per analysis, each with run(case_list)
    decoupling.py          sigma_v/u*, -u'v'/u*^2, rho_v profiles; decoupling index D
    penetration.py         d_p after Chen & Garcia-Mayoral (2026): x filter, eddy labelling, V_r(y), d_p
    dp_rho.py              d_p / l_p vs lambda_p, and rho_v of footprint / between / all columns
    replot.py              figures again from the csv files (REPLOT_FROM_CSV)
    delta_s0.py            Delta S0 (sweep - ejection) profiles from third-order moments, Raupach 1981
    spectra.py             raw vs filtered x-spectra at a few heights (check of the penetration filter, paper App. B)
    percolation.py         percolation diagram N/N_max, A_largest/A_total vs H (choice of H, paper App. C)
    h_sensitivity.py       V_r/V_r,tip profiles and d_p for H = 1.2, 1.6, 2.0 (paper App. C, fig. 29)
    eddy_panels.py         six-panel eddy maps (one snapshot, and the average), x/Sx over 20 m, y/H_domain
reports/                   csv files and printed tables of each analysis
plotting/                  figures of each analysis
```

The order in `main.py` is decoupling -> penetration -> d_p/l_p and rho_v -> Delta S0 -> spectra -> percolation -> H sensitivity
-> eddy panels.  d_p/l_p and rho_v reuse the results of the first two when they ran in the same call (no second pass over the data); otherwise it reads `penetration_depth_summary.csv`
(`DP_SOURCE` in `config.py`) and recomputes the rho_v profiles.

## Outputs

**Decoupling** (`DECOUPLING_DIR`): `sigma_v_profiles_<footprint|between>.png` (rows set by `DECOUPLING_PLOT_ROWS`, default rho_v only: one subplot per Sx), `sigma_v_decoupling_summary.csv`,
`sigma_v_profiles_<case>.csv`.

**Penetration depth** (`PENETRATION_DIR`): `penetration_depth_summary.csv`, `penetration_profiles_<case>.csv`,
`penetration_sector_robustness.csv`, `penetration_Vr_profiles.png`, `penetration_Vr_sectors[_allnorm].png`,
`penetration_depth_summary.png`, `penetration_depth_sectors.png`, `eddies_<case>.png`, `eddies_occupancy_Sx<Sx>.png`.

**d_p / l_p and rho_v** (`DP_RHO_DIR`): `dp_over_lp_vs_lambda_p.png`, `dp_over_lp_summary.csv`,
`rho_v_profiles_footprint_between.png`, `rho_v_profiles.csv`, `rho_v_profiles_all_columns.png/.csv`.

**Delta S0** (`DELTA_S0_DIR`): `delta_s0_profiles_<sector>.png` and/or `delta_s_tip_profiles_<sector>.png`
(chosen by `DELTA_S0_PLOTS` in `config.py`), `delta_s0_profiles_<case>.csv`, `delta_s0_summary.csv`.

**Spectra** (`SPECTRA_DIR`): `spectra_<case>.png` (rows u, v; one column per height; raw = line, filtered = shaded),
`spectra_<case>.csv`.

**Percolation** (`PERCOLATION_DIR`): `percolation_diagram.png`, `percolation_<case>.csv`.

**H sensitivity** (`H_SENSITIVITY_DIR`): `h_sensitivity_profiles_<sector>.png`, `h_sensitivity_dp_<sector>.png`,
`h_sensitivity_profiles_<case>.csv`, `h_sensitivity_dp.csv`.

**Eddy panels** (`EDDY_PANELS_DIR`): `eddy_panels_snapshot.png`, `eddy_panels_average.png`, `eddy_panels_<case>.npz`
(the cropped fields, used by `REPLOT_FROM_CSV`).

## Adding another script

1. Put the calculation in `analyses/<name>.py` with a `run(case_list)` function; reuse `core/` for reading the data,
   the window statistics and the panel mask.
2. Put its csv writers / printed tables in `reports/<name>_tables.py` and its figures in `plotting/<name>_plots.py`.
3. Put its settings in `config.py` and its output folder in section 1 of `main.py`.
4. Add a `RUN_<NAME>` switch and one call in `main()`.

## Time-averaged files

`core/avg_file.py` reads the 3-D time-averaged file of each case (`AVG_DIR`) on its own (same masking as your
`post_processing` load_case + preprocess: cells with rho < RHO_THRESHOLD are panels).  It gives the panel mask
(from rho) and tau_tip (from u, v, uv at y = h).  If the file is missing, the panel geometry in `config.GEOMETRY`
and the tau_tip of the XY_prime window are used instead (the run prints which one).

## Notes on the method

* One x-y plane and 300 s (about 1.7 large-eddy turnovers) is a small sample: case-to-case differences of 10-20 % in
  sigma_v and rho_v are not significant, and d_p is good to about +-1 cell and +-0.1 h.
* The thresholds 0.25 (V_r), 0.2 / 0.7 (dense / sparse) and H = 1.6 were calibrated on floor-mounted DNS canopies;
  tau_tip is the measured total (Reynolds + dispersive) stress at y = h (`TAU_TIP_SOURCE`).
