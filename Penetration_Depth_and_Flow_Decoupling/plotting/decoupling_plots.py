"""Figures of the decoupling analysis."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as cfg
from core import cases
from plotting import style

style.apply_style()                    # the font rule of config.py


ROW_LABELS = {"sigma_v": r"$\sigma_v/u_*$", "uv": r"$-\langle u'v'\rangle/u_*^2$", "rho_v": r"$\rho_v$ with $v'(y_{ref})$"}


def plot_sector(results, sector):
    """sigma_v_profiles_<sector>.png: one row per quantity in DECOUPLING_PLOT_ROWS (default rho_v only),
    one column per Sx, lines coloured by le."""
    sx_list = style.sx_values(results)
    rows = cfg.DECOUPLING_PLOT_ROWS
    n_rows = len(rows)
    fig, axes = plt.subplots(n_rows, len(sx_list), figsize=(5.0 * len(sx_list), 1.2 + 4.5 * n_rows), sharey=True,
                             constrained_layout=True, squeeze=False)
    for j, sx in enumerate(sx_list):
        gaps = []
        for r in style.cases_with_sx(results, sx):
            prof = r["profs"].get(sector)
            if prof is None:
                continue
            c = r["case"]
            color, line = style.le_color(c["le"]), style.le_line(c["le"])
            y_over_h = r["y"] / c["h"]
            gaps.append((cases.lower_panel_edge(c) / c["h"], color))
            for i in range(n_rows):
                axes[i, j].plot(prof[rows[i]], y_over_h, color=color, linestyle=line, linewidth=cfg.LINE_WIDTH, label=rf"$l_e$ = {c['le']:g} m")
        for i in range(n_rows):
            ax = axes[i, j]
            style.shade_gaps(ax, gaps)
            ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
            ax.grid(alpha=0.3)
            if n_rows > 1:                                  # different quantity in each row: label every panel
                ax.set_xlabel(ROW_LABELS[rows[i]])
            if rows[i] == "sigma_v":
                ax.axvline(1.25, color="0.5", linestyle=":", linewidth=0.8)
                ax.axvline(0.2, color="0.5", linestyle=":", linewidth=0.8)
            if rows[i] == "rho_v":
                ax.axvline(0.0, color="0.6", linewidth=0.6)
                ax.set_xlim(-0.3, 1.0)
        style.panel_title(axes[0, j], f"Sx = {sx:g} m")
    axes[0, 0].set_ylim(0, cfg.Y_PLOT_MAX_OVER_H)
    style.legend(fig, axes, panel_axes=list(axes[0, :]))
    style.panel_letters(axes)
    if n_rows == 1:
        style.x_label(fig, axes, ROW_LABELS[rows[0]])
    style.y_label(fig, axes, r"$y/h$")
    style.figure_title(fig, "Canopy Instantaneous Statistics")
    path = os.path.join(cfg.DECOUPLING_DIR, f"sigma_v_profiles_{sector}.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("Saved:", path)
