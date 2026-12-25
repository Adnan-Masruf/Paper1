"""
Six-panel eddy maps: one instantaneous snapshot and the time-averaged occupancy, for Sx = EDDY_PANEL_SX and le = EDDY_PANEL_LE
(default 3 Sx x 2 le).  The same fields as the per-case eddy maps of the penetration analysis (eddies_<case>.png):
    snapshot : -u'v' / tau_tip, grey outline = |u'v'| > H tau_tip, black outline = interfacial eddies (crossing y = h)
    average  : occupancy = fraction of the snapshots in which a cell is part of an interfacial eddy

Every panel shows the same physical window:
    x : from the front (upstream edge, x_min, taken from the plate mask) of the first panel over EDDY_PANEL_X_LENGTH metres (default 20 m = one Sx20 pitch),
        plotted as (x - x_front) / Sx, so 0..1 for Sx = 20, 0..2 for Sx = 10, 0..3 for Sx = 6.6.
        The domain is periodic in x, so the window wraps around the end of the domain when needed.
    y : 0 .. EDDY_PANEL_YMAX_OVER_HDOMAIN * H_domain, plotted as y / H_domain
        (H_domain = top of the grid, as in tau_tip; or EDDY_PANEL_H_DOMAIN if set).

The fields are taken from the penetration analysis when it ran in the same call with EDDY_PLOTS = True;
otherwise the penetration analysis is run again for these cases (with the eddy maps).
The cropped fields are saved as eddy_panels_<case>.npz, so REPLOT_FROM_CSV can redraw the figures without the .nc data.

Outputs in EDDY_PANELS_DIR:  eddy_panels_snapshot.png, eddy_panels_average.png, eddy_panels_<case>.npz
"""
import os

import numpy as np

import config as cfg
from analyses import penetration
from core import cases, data_io
from plotting import eddy_panel_plots


def h_domain(y):
    if cfg.EDDY_PANEL_H_DOMAIN is not None:
        return cfg.EDDY_PANEL_H_DOMAIN
    dy = float(np.median(np.diff(y)))
    return y[-1] + 0.5 * dy


def panel_front(r):
    """x of the front (upstream edge) of the first panel, from the plate mask itself:
    the first plate column (in the panel zone) whose left neighbour has no plate cells.  Geometry table if there is none."""
    c, x, y = r["case"], r["x"], r["y"]
    zone = (y >= c["le"] - 0.5) & (y <= c["h"] + 0.5)
    cols = np.any(r["plate"][zone, :], axis=0)
    for i in range(len(x)):
        if cols[i] and not cols[i - 1]:                        # i - 1 = -1 wraps around (periodic)
            return float(x[i])
    return cfg.GEOMETRY[c["Sx"]][0]


def crop(r):
    """The window of the figure: columns from the front of the first panel over EDDY_PANEL_X_LENGTH (periodic),
    rows up to EDDY_PANEL_YMAX_OVER_HDOMAIN * H_domain.  Returns a dict of plain arrays (saved as .npz)."""
    c, x, y = r["case"], r["x"], r["y"]
    dx = float(np.median(np.diff(x)))
    length = len(x) * dx                                   # periodic length of the domain
    x_front = panel_front(r)                               # upstream edge of the first panel (from the plate mask)
    i0 = int(np.argmin(np.abs(x - x_front)))
    n_cols = int(round(cfg.EDDY_PANEL_X_LENGTH / dx)) + 1
    if n_cols > len(x):
        n_cols = len(x)
        print(f"    NOTE: {c['label']}: the domain ({length:.1f} m) is shorter than EDDY_PANEL_X_LENGTH; showing the whole domain.")
    cols = []
    for k in range(n_cols):
        cols.append((i0 + k) % len(x))                     # wrap around the periodic domain
    cols = np.array(cols)
    x_rel = np.arange(n_cols) * dx + (x[i0] - x_front)

    H_dom = h_domain(y)
    rows = y <= cfg.EDDY_PANEL_YMAX_OVER_HDOMAIN * H_dom + float(np.median(np.diff(y)))

    snap = r["snaps"][min(cfg.EDDY_PANEL_SNAPSHOT, len(r["snaps"]) - 1)]
    out = {}
    out["x_over_sx"] = x_rel / c["Sx"]
    out["y_over_H"] = y[rows] / H_dom
    out["stress"] = snap["stress"][rows][:, cols]
    out["strong"] = snap["strong"][rows][:, cols]
    out["inter"] = snap["inter"][rows][:, cols]
    out["occ"] = r["occ2d"][rows][:, cols]
    out["plate"] = r["plate"][rows][:, cols]
    out["h_over_H"] = np.array(r["h"] / H_dom)
    out["le_lo_over_H"] = np.array(cases.lower_panel_edge(c) / H_dom)
    out["H_domain"] = np.array(H_dom)
    out["snapshot_index"] = np.array(snap["idx"])
    return out


def selected(case_list):
    """The cases of case_list with Sx in EDDY_PANEL_SX and le in EDDY_PANEL_LE."""
    chosen = []
    for case in case_list:
        if np.any(np.isclose(case["Sx"], cfg.EDDY_PANEL_SX)) and np.any(np.isclose(case["le"], cfg.EDDY_PANEL_LE)):
            chosen.append(case)
    return chosen


def run(case_list, penetration_results=None):
    os.makedirs(cfg.EDDY_PANELS_DIR, exist_ok=True)
    jackson = None
    panels = []
    for case in cases.available_cases(selected(case_list)):
        r = None
        if penetration_results is not None:
            for candidate in penetration_results:
                if candidate["case"]["label"] == case["label"] and len(candidate["snaps"]) > 0:
                    r = candidate
        if r is None:
            if jackson is None:
                jackson = data_io.read_jackson_d(cfg.D_CSV)
            r = penetration.analyse_case(case, jackson, make_maps=True)
        p = crop(r)
        path = os.path.join(cfg.EDDY_PANELS_DIR, f"eddy_panels_{case['name']}.npz")
        np.savez_compressed(path, **p)
        print("Saved:", path)
        p["case"] = case
        panels.append(p)
    if panels:
        eddy_panel_plots.plot_snapshot(panels)
        eddy_panel_plots.plot_average(panels)


def load(case_list):
    """The saved .npz windows (for REPLOT_FROM_CSV)."""
    panels = []
    for case in selected(case_list):
        path = os.path.join(cfg.EDDY_PANELS_DIR, f"eddy_panels_{case['name']}.npz")
        if not os.path.isfile(path):
            print(f"SKIP: {case['label']} -- {path} not found.")
            continue
        p = {}
        with np.load(path) as data:
            for key in data.files:
                p[key] = data[key]
        p["case"] = case
        panels.append(p)
        print(f"read: {path}")
    return panels
