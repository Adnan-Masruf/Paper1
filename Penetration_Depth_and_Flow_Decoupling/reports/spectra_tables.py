"""csv file of the raw / filtered x-spectra."""
import os

import config as cfg
from core import data_io

NAMES = ("u_raw", "u_flt", "v_raw", "v_flt")


def column_name(name, y_over_h):
    """e.g. kxE_u_raw_at_1.5h"""
    return f"kxE_{name}_at_{y_over_h:.3g}h"


def write_csv(r):
    """spectra_<case>.csv: lambda_x [m], mode, removed (1/0), then kx E / u*^2 raw and filtered for u and v at each height."""
    header = ["lambda_x", "mode", "removed"]
    for k in range(len(r["y_rows"])):
        for name in NAMES:
            header.append(column_name(name, r["y_rows"][k] / r["h"]))
    lines = []
    for i in range(len(r["modes"])):
        line = [f"{r['lambda_x'][i]:.5g}", int(r["modes"][i]), int(r["removed"][i])]
        for k in range(len(r["y_rows"])):
            for name in NAMES:
                line.append(f"{r['spec'][name][k, i]:.5g}")
        lines.append(line)
    path = os.path.join(cfg.SPECTRA_DIR, f"spectra_{r['case']['name']}.csv")
    data_io.write_csv(path, header, lines)
    print("Saved:", path)
