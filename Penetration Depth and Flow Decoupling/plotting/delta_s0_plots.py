"""Figures of the Delta S0 analysis."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import config as cfg
from core import cases
from plotting import style

style.apply_style()                    # the font rule of config.py

SECTOR_TITLE = {"all": "all columns", "footprint": "footprint columns", "between": "between-panel columns"}


KINDS = {   # kind: (profile key, file name start, x label, title start)
    "local": ("dS0", "delta_s0_profiles", r"$\Delta S_0$", "Sweep - ejection stress fraction"),
    "tip": ("dS_tip", "delta_s_tip_profiles", r"$\Delta S_{tip}$", "Sweep - ejection stress over the tip stress"),
}


def plot_profiles(results, sector, kind="local"):
    """delta_s0_profiles_<sector>.png ("local") or delta_s_tip_profiles_<sector>.png ("tip"): profile against y/h
    (0 .. DELTA_S0_YMAX_OVER_H), one panel per Sx, one line per le."""
    key, file_start, xlabel, title_start = KINDS[kind]
    sx_list = []
    for sx in style.sx_values(results):
        for r in style.cases_with_sx(results, sx):
            prof = r["profs"].get(sector)
            if prof is not None and key in prof and sx not in sx_list:
                sx_list.append(sx)
    if not sx_list:
        return
    fig, axes = plt.subplots(1, len(sx_list), figsize=(5.0 * len(sx_list), 5.7), sharex=True, sharey=True, constrained_layout=True, squeeze=False)
    for j, sx in enumerate(sx_list):
        ax = axes[0, j]
        gaps = []
        for r in style.cases_with_sx(results, sx):
            prof = r["profs"].get(sector)
            if prof is None or key not in prof:
                continue
            c = r["case"]
            color, line = style.le_color(c["le"]), style.le_line(c["le"])
            y_over_h = r["y"] / c["h"]
            ax.plot(prof[key], y_over_h, color=color, linestyle=line, linewidth=cfg.LINE_WIDTH, label=rf"$l_e$ = {c['le']:g} m")
            if cfg.DELTA_S0_SHOW_QUADRANT:
                ax.plot(prof[key + "_quadrant"], y_over_h, color=color, linestyle=line, linewidth=0.9, alpha=0.45)
            gaps.append((cases.lower_panel_edge(c) / c["h"], color))
        style.shade_gaps(ax, gaps)
        ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
        ax.axvline(0.0, color="0.6", linewidth=0.8)
        xlim = cfg.DELTA_S0_XLIM if kind == "local" else cfg.DELTA_S_TIP_XLIM
        if xlim is not None:
            ax.set_xlim(*xlim)
        style.panel_title(ax, f"Sx = {sx:g} m")
        ax.grid(alpha=0.3)
    axes[0, 0].set_ylim(0, cfg.DELTA_S0_YMAX_OVER_H)
    style.legend(fig, axes, panel_axes=[axes[0, -1]], loc="upper right")
    style.panel_letters(axes)
    style.x_label(fig, axes, xlabel)
    style.y_label(fig, axes, r"$y/h$")
    title = f"{title_start}, {SECTOR_TITLE[sector]}"
    style.figure_title(fig, title)
    path = os.path.join(cfg.DELTA_S0_DIR, f"{file_start}_{sector}.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("Saved:", path)
