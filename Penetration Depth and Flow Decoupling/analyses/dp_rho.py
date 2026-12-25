"""
(1) d_p / l_p against lambda_p, and (2) the v' correlation rho_v of the footprint and between-panel columns
(was the d_p / l_p + rho_v plotting script).

1. d_p / l_p vs lambda_p
   d_p from the penetration analysis (all, footprint, between columns), l_p = LP, lambda_p = L cos(30 deg) / Sx.
   Bars = d_p range over the eddy thresholds H_SWEEP; black dashed = mean over le; dotted d_p / l_p = 1.
   d_p comes from the penetration analysis of the same run if it was run, otherwise from DP_SOURCE:
       "auto"      penetration_depth_summary.csv if it exists, else recompute
       "csv"       read penetration_depth_summary.csv only
       "recompute" run the penetration analysis again (slow, no eddy maps)

2. rho_v profiles (same definition as the decoupling analysis; its results are reused if it was run)
   'best' = lag with the largest |rho| within +-LAG_MAX_S, 'zero' = zero lag (RHO_KIND).
"""
import os

import numpy as np

import config as cfg
from core import cases, data_io
from analyses import decoupling, penetration
from plotting import dp_rho_plots
from reports import dp_rho_tables

SECTORS = ("all", "footprint", "between")


def get_dp_rows(case_list, penetration_rows):
    """The penetration summary rows: from this run, from the csv, or recomputed."""
    if penetration_rows is not None:
        print("d_p taken from the penetration analysis of this run.")
        return penetration_rows
    csv_path = os.path.join(cfg.PENETRATION_DIR, "penetration_depth_summary.csv")
    use_csv = cfg.DP_SOURCE == "csv" or (cfg.DP_SOURCE == "auto" and os.path.isfile(csv_path))
    if use_csv:
        print(f"d_p read from {csv_path}")
        return data_io.read_summary_csv(csv_path)
    print("d_p recomputed with the penetration analysis (this takes a while).")
    return penetration.compute_rows(case_list, make_maps=False)


def dp_table(rows):
    """Per case: Sx, le, lambda_p and (d_p, d_p at the smallest H, d_p at the largest H) for each sector."""
    table = []
    for r in rows:
        lam = data_io.to_float(r.get("lambda_p"))
        if not np.isfinite(lam):
            lam = cases.lambda_p(r["Sx"])
        rec = {"case": r["case"], "Sx": r["Sx"], "le": r["le"], "lambda_p": lam}
        for s in SECTORS:
            dp = data_io.to_float(r.get(f"dp_{s}"))
            dp_lo = data_io.to_float(r.get(f"dp_{s}_Hmin"))
            dp_hi = data_io.to_float(r.get(f"dp_{s}_Hmax"))
            rec[s] = (dp, dp_lo, dp_hi)
        table.append(rec)
    return table


def run(case_list, decoupling_results=None, penetration_rows=None, run_dp=True, run_rho=True):
    os.makedirs(cfg.DP_RHO_DIR, exist_ok=True)
    if run_dp:
        table = dp_table(get_dp_rows(case_list, penetration_rows))
        dp_rho_tables.write_dp_csv(table)
        dp_rho_plots.plot_dp_over_lp(table)
    if run_rho:
        results = decoupling_results
        if results is None:
            results = decoupling.compute(case_list)
        dp_rho_tables.print_rho_summary(results)
        dp_rho_tables.write_rho_csv(results)
        dp_rho_tables.write_rho_all_columns_csv(results)
        dp_rho_plots.plot_rho(results)
        dp_rho_plots.plot_rho_all_columns(results)
