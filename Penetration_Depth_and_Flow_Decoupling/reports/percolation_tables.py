"""csv file of the percolation analysis."""
import os

import config as cfg
from core import data_io


def write_csv(r):
    """percolation_<case>.csv: H, mean number of structures N, N / N_max, A_largest / A_total."""
    header = ["H", "N_mean", "N_over_N_max", "A_largest_over_A_total"]
    lines = []
    for k in range(len(r["H"])):
        lines.append([f"{r['H'][k]:.5g}", f"{r['n_mean'][k]:.5g}", f"{r['n_over_max'][k]:.5g}", f"{r['largest_over_total'][k]:.5g}"])
    path = os.path.join(cfg.PERCOLATION_DIR, f"percolation_{r['case']['name']}.csv")
    data_io.write_csv(path, header, lines)
    print("Saved:", path)
