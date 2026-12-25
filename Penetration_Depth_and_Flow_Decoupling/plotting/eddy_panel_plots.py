"""Six-panel eddy maps: rows = Sx, columns = le; one common colour bar, common axis labels."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

import config as cfg
from plotting import style

style.apply_style()                    # the font rule of config.py


def grid(panels):
    """Figure with one row per Sx and one column per le; returns fig, axes, sx list, le list."""
    sx_list = sorted(set(p["case"]["Sx"] for p in panels))
    le_list = sorted(set(p["case"]["le"] for p in panels))
    width, height = cfg.EDDY_PANEL_FIGSIZE
    fig, axes = plt.subplots(len(sx_list), len(le_list), figsize=(width, height), sharey=True, constrained_layout=True,
                             squeeze=False)
    return fig, axes, sx_list, le_list


def find(panels, sx, le):
    for p in panels:
        if np.isclose(p["case"]["Sx"], sx) and np.isclose(p["case"]["le"], le):
            return p
    return None


def decorate(ax, p):
    """Panels in black, tip plane (dashed), lower panel edge (dotted), limits and ticks."""
    x, y = p["x_over_sx"], p["y_over_H"]
    if p["plate"].any():
        ax.contourf(x, y, p["plate"].astype(float), levels=[0.5, 1.5], colors="k")
    ax.axhline(float(p["h_over_H"]), color="0.3", linestyle="--", linewidth=1.2)
    ax.axhline(float(p["le_lo_over_H"]), color="0.3", linestyle=":", linewidth=1.4)
    ax.set_xlim(0.0, cfg.EDDY_PANEL_X_LENGTH / p["case"]["Sx"])
    ax.set_ylim(0.0, cfg.EDDY_PANEL_YMAX_OVER_HDOMAIN)
    ax.set_xticks(np.arange(0.0, cfg.EDDY_PANEL_X_LENGTH / p["case"]["Sx"] + 0.01, cfg.EDDY_PANEL_XTICK_STEP))


def finish(fig, axes, sx_list, le_list):
    for i in range(len(sx_list)):
        for j in range(len(le_list)):
            style.panel_title(axes[i, j], rf"$S_x$ = {sx_list[i]:g} m, $l_e$ = {le_list[j]:g} m")
    style.panel_letters(axes)
    fig.supxlabel(r"$x / S_x$", fontsize=cfg.LABEL_SIZE, fontweight=cfg.LABEL_WEIGHT)
    fig.supylabel(r"$y / H_{domain}$", fontsize=cfg.LABEL_SIZE, fontweight=cfg.LABEL_WEIGHT)


def save(fig, name):
    path = os.path.join(cfg.EDDY_PANELS_DIR, name)
    fig.savefig(path, dpi=cfg.EDDY_PANEL_DPI)
    plt.close(fig)
    print("Saved:", path)


def plot_snapshot(panels):
    """eddy_panels_snapshot.png: -u'v'/tau_tip of one snapshot per case; grey outline = |u'v'| > H tau_tip,
    black outline = interfacial eddies."""
    cmap = plt.get_cmap("RdBu_r")
    fig, axes, sx_list, le_list = grid(panels)
    mesh = None
    for i in range(len(sx_list)):
        for j in range(len(le_list)):
            ax = axes[i, j]
            p = find(panels, sx_list[i], le_list[j])
            if p is None:
                ax.set_axis_off()
                continue
            x, y = p["x_over_sx"], p["y_over_H"]
            stress = np.where(p["plate"], np.nan, p["stress"])
            mesh = ax.pcolormesh(x, y, stress, cmap=cmap, vmin=-cfg.EDDY_STRESS_LIM, vmax=cfg.EDDY_STRESS_LIM, shading="auto")
            other = (p["strong"] & ~p["inter"]).astype(float)
            inter = p["inter"].astype(float)
            if other.max() > 0:
                ax.contour(x, y, other, levels=[0.5], colors="0.35", linewidths=0.8)
            if inter.max() > 0:
                ax.contour(x, y, inter, levels=[0.5], colors="k", linewidths=1.6)
            decorate(ax, p)
    handles = [Patch(facecolor=cmap(0.92), edgecolor="k", label=rf"$-u'v' > {cfg.H_THRESHOLD:g}\,\tau_{{tip}}$"),
               Patch(facecolor=cmap(0.08), edgecolor="k", label=rf"$-u'v' < -{cfg.H_THRESHOLD:g}\,\tau_{{tip}}$")]
    fig.legend(handles=handles, loc="outside upper center", ncol=2, frameon=False, fontsize=cfg.EDDY_PANEL_LEGEND_SIZE,
               handlelength=2.2, handleheight=1.4, columnspacing=2.0)
    if mesh is not None:
        cb = fig.colorbar(mesh, ax=axes, shrink=cfg.EDDY_PANEL_COLORBAR_SHRINK, aspect=30)
        cb.set_label(r"$-u'v'/\tau_{tip}$", fontsize=cfg.EDDY_PANEL_COLORBAR_LABEL_SIZE)
    finish(fig, axes, sx_list, le_list)
    save(fig, "eddy_panels_snapshot.png")


def plot_average(panels):
    """eddy_panels_average.png: occupancy of the interfacial eddies, one colour scale for all panels."""
    fig, axes, sx_list, le_list = grid(panels)
    vmax = 0.05
    for p in panels:
        occ = np.where(p["plate"], np.nan, p["occ"])
        vmax = max(vmax, float(np.nanpercentile(occ, 99.5)))
    mesh = None
    for i in range(len(sx_list)):
        for j in range(len(le_list)):
            ax = axes[i, j]
            p = find(panels, sx_list[i], le_list[j])
            if p is None:
                ax.set_axis_off()
                continue
            occ = np.where(p["plate"], np.nan, p["occ"])
            mesh = ax.pcolormesh(p["x_over_sx"], p["y_over_H"], occ, cmap="viridis", vmin=0, vmax=vmax, shading="auto")
            decorate(ax, p)
    if mesh is not None:
        cb = fig.colorbar(mesh, ax=axes, shrink=cfg.EDDY_PANEL_COLORBAR_SHRINK, aspect=30)
        cb.set_label("occupancy", fontsize=cfg.EDDY_PANEL_COLORBAR_LABEL_SIZE)
    finish(fig, axes, sx_list, le_list)
    save(fig, "eddy_panels_average.png")
