"""Percolation diagram (one panel per Sx, one colour per le)."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import config as cfg
from plotting import style

style.apply_style()                    # the font rule of config.py


def plot_diagram(results):
    """percolation_diagram.png: solid = A_largest / A_total, dashed = N / N_max, against H (log axis);
    vertical dashed line at H_THRESHOLD, grey band over the H_SWEEP range."""
    sx_list = style.sx_values(results)
    fig, axes = plt.subplots(1, len(sx_list), figsize=(5.0 * len(sx_list), 4.8), sharex=True, sharey=True,
                             constrained_layout=True, squeeze=False)
    for j in range(len(sx_list)):
        ax = axes[0, j]
        for r in style.cases_with_sx(results, sx_list[j]):
            color = style.le_color(r["case"]["le"])
            ax.plot(r["H"], r["largest_over_total"], color=color, linestyle="-", linewidth=cfg.LINE_WIDTH)
            ax.plot(r["H"], r["n_over_max"], color=color, linestyle="--", linewidth=cfg.LINE_WIDTH)
        ax.axvspan(min(cfg.H_SWEEP), max(cfg.H_SWEEP), color="0.85", zorder=0)
        ax.axvline(cfg.H_THRESHOLD, color="k", linestyle="--", linewidth=1.0)
        ax.set_xscale("log")
        if cfg.PERCOLATION_LOG_Y:
            ax.set_yscale("log")
            ax.set_ylim(cfg.PERCOLATION_Y_MIN, 1.1)
        else:
            ax.set_ylim(0.0, 1.05)
        ax.grid(alpha=0.3, which="both")
        style.panel_title(ax, f"Sx = {sx_list[j]:g} m")

    # legend: one entry per le colour, then the two line styles
    handles = []
    le_done = []
    for r in results:
        le = r["case"]["le"]
        if le not in le_done:
            le_done.append(le)
    le_done.sort()
    for le in le_done:
        handles.append(Line2D([], [], color=style.le_color(le), linestyle="-", linewidth=cfg.LINE_WIDTH, label=rf"$l_e$ = {le:g} m"))
    handles.append(Line2D([], [], color="k", linestyle="-", label=r"$A_{largest}/A_{total}$"))
    handles.append(Line2D([], [], color="k", linestyle="--", label=r"$N/N_{max}$"))
    style.legend(fig, axes, handles=handles, panel_axes=[axes[0, -1]], loc="lower left")
    style.panel_letters(axes)
    style.x_label(fig, axes, r"$H$")
    style.y_label(fig, axes, r"$A_{largest}/A_{total}$,  $N/N_{max}$")
    style.figure_title(fig, "Percolation diagram")
    path = os.path.join(cfg.PERCOLATION_DIR, "percolation_diagram.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("Saved:", path)
