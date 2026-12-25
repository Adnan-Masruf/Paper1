"""Figures of d_p for different H."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import config as cfg
from core import cases
from plotting import style

style.apply_style()                    # the font rule of config.py

SECTOR_TITLE = {"all": "all columns", "footprint": "footprint columns", "between": "between-panel columns"}


def h_color(H):
    for key in cfg.H_COLORS:
        if np.isclose(key, H):
            return cfg.H_COLORS[key]
    return "0.5"


def save(fig, name):
    path = os.path.join(cfg.H_SENSITIVITY_DIR, name)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("Saved:", path)


def plot_profiles(results, sector):
    """h_sensitivity_profiles_<sector>.png: V_r/V_r,tip against y/h; rows = le, columns = Sx; one line per H, dot at d_p."""
    sx_list = style.sx_values(results)
    le_list = sorted(set(r["case"]["le"] for r in results))
    fig, axes = plt.subplots(len(le_list), len(sx_list), figsize=(4.2 * len(sx_list), 0.6 + 3.8 * len(le_list)),
                             sharex=True, sharey=True, constrained_layout=True, squeeze=False)
    for i in range(len(le_list)):
        for j in range(len(sx_list)):
            ax = axes[i, j]
            style.panel_title(ax, f"Sx = {sx_list[j]:g} m, le = {le_list[i]:g} m")
            r = None
            for candidate in results:
                if np.isclose(candidate["case"]["Sx"], sx_list[j]) and np.isclose(candidate["case"]["le"], le_list[i]):
                    r = candidate
            if r is None:
                ax.set_axis_off()
                continue
            y_over_h = r["y"] / r["h"]
            for H in cfg.H_SWEEP:
                ax.plot(r["ratio"][(H, sector)], y_over_h, color=h_color(H), linewidth=cfg.LINE_WIDTH, label=f"H = {H:g}")
                dp = r["dp"][(H, sector)]
                if np.isfinite(dp):
                    ax.plot(cfg.VR_RATIO, (r["h"] - dp) / r["h"], "o", color=h_color(H), markersize=7)
            ax.axhline(cases.lower_panel_edge(r["case"]) / r["h"], color=style.le_color(le_list[i]), linestyle=(0, (1, 3)), linewidth=1.2)
            ax.axvline(cfg.VR_RATIO, color="0.5", linestyle=":", linewidth=0.8)
            ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
            ax.grid(alpha=0.3)
    axes[0, 0].set_xlim(0, 1.3)
    axes[0, 0].set_ylim(0, 1.3)
    style.legend(fig, axes, panel_axes=[axes[0, -1]], loc="lower right")
    style.panel_letters(axes)
    style.x_label(fig, axes, r"$A_r / A_{r,tip}$")
    style.y_label(fig, axes, r"$y/h$")
    style.figure_title(fig, f"Interfacial-eddy volume for different H, {SECTOR_TITLE[sector]}")
    save(fig, f"h_sensitivity_profiles_{sector}.png")


def plot_dp(rows, sector):
    """h_sensitivity_dp_<sector>.png: d_p/h against H, one panel per Sx, one line per le."""
    sub = []
    for row in rows:
        if row["sector"] == sector:
            sub.append(row)
    if not sub:
        return
    sx_list = sorted(set(row["Sx"] for row in sub))
    le_list = sorted(set(row["le"] for row in sub))
    fig, axes = plt.subplots(1, len(sx_list), figsize=(4.5 * len(sx_list), 4.5), sharex=True, sharey=True,
                             constrained_layout=True, squeeze=False)
    for j in range(len(sx_list)):
        ax = axes[0, j]
        for le in le_list:
            H_values = []
            dp_values = []
            for row in sub:
                if np.isclose(row["Sx"], sx_list[j]) and np.isclose(row["le"], le):
                    H_values.append(row["H"])
                    dp_values.append(row["dp_over_h"])
            if H_values:
                ax.plot(H_values, dp_values, marker="o", color=style.le_color(le), linestyle=style.le_line(le),
                        linewidth=cfg.LINE_WIDTH, label=rf"$l_e$ = {le:g} m")
        ax.axvline(cfg.H_THRESHOLD, color="0.5", linestyle="--", linewidth=0.8)
        ax.grid(alpha=0.3)
        style.panel_title(ax, f"Sx = {sx_list[j]:g} m")
    axes[0, 0].set_ylim(bottom=0)
    style.legend(fig, axes, panel_axes=[axes[0, -1]], loc="best")
    style.panel_letters(axes)
    style.x_label(fig, axes, r"$H$")
    style.y_label(fig, axes, r"$d_p / h$")
    style.figure_title(fig, f"Penetration depth against H, {SECTOR_TITLE[sector]}")
    save(fig, f"h_sensitivity_dp_{sector}.png")
