"""csv files and printed table of the Delta S0 analysis."""
import os

import numpy as np

import config as cfg
from core import cases, statistics
from core.data_io import fmt, write_csv

NAMES = ("M11", "M30", "M03", "M21", "M12", "dS0", "dS0_quadrant", "dS_tip", "dS_tip_quadrant")


def write_profile_csv(r):
    """delta_s0_profiles_<case>.csv: y, y/h and, per sector, the x-averaged M_ij, Delta S0 and the quadrant Delta S0."""
    case, y = r["case"], r["y"]
    sectors = []
    for s in cfg.SECTORS:
        if r["profs"].get(s) is not None:
            sectors.append(s)
    header = ["y", "y_over_h"]
    for s in sectors:
        for name in NAMES:
            header.append(f"{s}_{name}")
    lines = []
    for i in range(len(y)):
        line = [f"{y[i]:.5g}", f"{y[i] / case['h']:.5g}"]
        for s in sectors:
            for name in NAMES:
                line.append(f"{r['profs'][s][name][i]:.5g}")
        lines.append(line)
    write_csv(os.path.join(cfg.DELTA_S0_DIR, f"delta_s0_profiles_{case['name']}.csv"), header, lines)


def summary_rows(results):
    """Per case and sector: Delta S0 above the array (Y_REF_OVER_H h), at h, at le' and at mid-gap."""
    rows = []
    for r in results:
        c, y = r["case"], r["y"]
        le_lo = cases.lower_panel_edge(c)
        heights = (("above", cfg.Y_REF_OVER_H * c["h"]), ("at_h", c["h"]), ("at_le_prime", le_lo),
                   ("mid_gap", cfg.MID_GAP_FRACTION * le_lo))
        for s in cfg.SECTORS:
            prof = r["profs"].get(s)
            if prof is None:
                continue
            row = {"case": c["label"], "sector": s, "Sx": c["Sx"], "le": c["le"]}
            for name, yy in heights:
                row[f"dS0_{name}"] = statistics.value_at(y, prof["dS0"], yy)
                row[f"dS0_quadrant_{name}"] = statistics.value_at(y, prof["dS0_quadrant"], yy)
                row[f"dS_tip_{name}"] = statistics.value_at(y, prof["dS_tip"], yy)
                row[f"dS_tip_quadrant_{name}"] = statistics.value_at(y, prof["dS_tip_quadrant"], yy)
            rows.append(row)
    return rows


def write_summary(rows):
    path = os.path.join(cfg.DELTA_S0_DIR, "delta_s0_summary.csv")
    header = list(rows[0].keys())
    lines = []
    for row in rows:
        lines.append([fmt(v) for v in row.values()])
    write_csv(path, header, lines)
    print("Saved:", path)


def print_summary(rows):
    for key, title in (("dS0", "Delta S0 (local stress)"), ("dS_tip", "Delta S_tip (tip stress)")):
        print(f"\n{title}, cumulant expansion | quadrant: above ({cfg.Y_REF_OVER_H:g} h), at h, at le', mid-gap")
        print(f"{'case':<14}{'sector':>10}{'above':>16}{'at h':>16}{'at le':>16}{'mid-gap':>16}")
        for r in rows:
            line = f"{r['case']:<14}{r['sector']:>10}"
            for name in ("above", "at_h", "at_le_prime", "mid_gap"):
                cell = f"{r[f'{key}_{name}']:.2f} | {r[f'{key}_quadrant_{name}']:.2f}"
                line += f"{cell:>16}"
            print(line)
