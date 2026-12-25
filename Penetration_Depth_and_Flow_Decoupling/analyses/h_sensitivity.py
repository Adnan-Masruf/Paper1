"""
V_r / V_r,tip profiles and the penetration depth d_p for every threshold H in H_SWEEP (default 1.2, 1.6, 2.0),
as in Chen & Garcia-Mayoral 2026, Appendix C, figure 29 (e-h).

Nothing new is computed here: the penetration analysis (analyses/penetration.py) already finds, for every H in H_SWEEP,
    V_r(y)      = fraction of the x-length occupied by interfacial eddies (|u'v'| > H tau_tip, crossing y = h),
                  averaged over the snapshots, running mean over SMOOTH_ROWS rows
    V_r,tip     = mean of the two rows that bracket y = h
    d_p         = depth below h where V_r / V_r,tip first falls to VR_RATIO (0.25)
This module writes these per H and draws them side by side.  If the penetration analysis ran in the same call its results
are reused; otherwise it is run again here (without the eddy maps).

Outputs in H_SENSITIVITY_DIR:
    h_sensitivity_profiles_<case>.csv   y, y/h, V_r and V_r/V_r,tip per sector and H
    h_sensitivity_dp.csv                d_p and d_p/h per case, sector and H
    h_sensitivity_profiles_<sector>.png rows = le, columns = Sx, one line per H, dot at d_p
    h_sensitivity_dp_<sector>.png       d_p/h against H, one panel per Sx, one line per le
"""
import os

import config as cfg
from analyses import penetration
from core import cases, data_io
from plotting import h_sensitivity_plots
from reports import h_sensitivity_tables


def run(case_list, penetration_results=None):
    os.makedirs(cfg.H_SENSITIVITY_DIR, exist_ok=True)
    results = penetration_results
    if results is None:
        jackson = data_io.read_jackson_d(cfg.D_CSV)
        results = []
        for case in cases.available_cases(case_list):
            results.append(penetration.analyse_case(case, jackson, make_maps=False))
    if not results:
        return
    for r in results:
        h_sensitivity_tables.write_profile_csv(r)
    rows = h_sensitivity_tables.dp_rows(results)
    h_sensitivity_tables.write_dp_csv(rows)
    h_sensitivity_tables.print_dp(rows)
    for s in cfg.SECTORS:
        h_sensitivity_plots.plot_profiles(results, s)
        h_sensitivity_plots.plot_dp(rows, s)
