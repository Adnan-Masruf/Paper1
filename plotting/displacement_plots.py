"""Figures of the displacement-height analysis."""
import matplotlib.pyplot as plt
import numpy as np

import config as cfg
from core import data_io
from plotting import style

style.apply_style()                    # the font rule of config.py


def plot_d_combined(records):
    """d_over_h_and_internal_displacement.png:
    a) d/h per le (lines)
    b) d_rel = (d - le - 0.21)/(h - le - 0.21) per le (markers), mean over le (dashed) and min-max envelope (grey)."""
    fig, axes = plt.subplots(1, 2, figsize=(15.0, 6.5), constrained_layout=True)

    # a) d/h
    ax = axes[0]
    style.plot_by_le(ax, records, "d_over_h", cfg.LINE_WIDTH)
    ax.set_ylabel(r"$d/h$")
    style.panel_title(ax, "Displacement height")
    ax.grid(True, linestyle="--", alpha=0.4)

    # b) d_rel with mean and envelope
    ax = axes[1]
    style.plot_by_le(ax, records, "d_rel", 0)
    delta_h = []                                   # sub-grid limit 0.5 dy / mean(h - le)
    for r in records:
        delta_h.append(r["h"] - r["le"])
    subgrid = 0.5 * cfg.DY_GRID / np.mean(delta_h)
    style.mean_envelope_legend(ax, records, "d_rel", subgrid)
    ax.set_ylabel(r"$d'/l_p$")              # d' = d - le - LE_OFFSET,  l_p = h - le - LE_OFFSET
    style.panel_title(ax, "Internal relative displacement")
    ax.grid(True, linestyle="--", alpha=0.4)

    for ax in axes:
        style.headroom(ax)
    style.x_label(fig, axes, style.LAMBDA_LABEL)
    style.legend(fig, axes, handles=style.le_handles(axes[0]), panel_axes=[axes[0]], loc="best")   # le only; trend legend in b)
    style.panel_letters(axes)
    style.figure_title(fig, "Displacement height across clearance heights")
    style.save(fig, cfg.DISPLACEMENT_DIR, "d_over_h_and_internal_displacement.png")


def plot_d_minus_le_over_h(records):
    """d_minus_le_over_h_vs_lambda_p.png"""
    fig, ax = plt.subplots(figsize=(8.5, 6.5), constrained_layout=True)
    style.plot_by_le(ax, records, "d_minus_le_over_h", cfg.LINE_WIDTH)
    ax.axhline(0.0, color="black", linewidth=1.0, alpha=0.7)
    ax.set_xlabel(style.LAMBDA_LABEL)
    ax.set_ylabel(r"$(d - l_e)/h$")
    ax.grid(True, linestyle="--", alpha=0.4)
    style.legend(fig, ax, loc="best")
    style.figure_title(fig, r"Displacement above the lower panel edge, $(d - l_e)/h$")
    style.save(fig, cfg.DISPLACEMENT_DIR, "d_minus_le_over_h_vs_lambda_p.png")


def plot_cv_check(u, v, x, y, case, geometry, d):
    """<case>_Jackson_CV_check.png: U/U_h with streamlines over one pitch, panels in grey, the fitted CVs (cyan),
    the lower (gold) and upper (magenta) faces used, and d_i/h of each CV."""
    u_xy = u
    v_xy = v
    if u.ndim == 3:
        u_xy = data_io.mean_over_z(u)
        v_xy = data_io.mean_over_z(v)

    h = case["h"]
    x_min = max(float(x[0]), float(cfg.CV_CHECK_XMIN))
    x_max = x_min + case["Sx"]
    if cfg.CV_CHECK_XMAX is not None:
        x_max = cfg.CV_CHECK_XMAX
    x_max = min(float(x[-1]), float(x_max))
    y_max = min(float(y[-1]), cfg.CV_CHECK_YMAX_OVER_H * h)
    ix = np.flatnonzero((x >= x_min) & (x <= x_max))
    iy = np.flatnonzero((y >= 0.0) & (y <= y_max))

    # U_h = mean U at panel-top height over the window
    ih = int(np.argmin(np.abs(y - h)))
    u_h = float(np.nanmean(u_xy[ix, ih]))

    solid = geometry["panel_mask"][np.ix_(ix, iy)]
    u_norm = u_xy[np.ix_(ix, iy)] / u_h
    v_norm = v_xy[np.ix_(ix, iy)] / u_h
    u_norm = np.ma.masked_where(solid | ~np.isfinite(u_norm), u_norm)
    v_norm = np.ma.masked_where(solid | ~np.isfinite(v_norm), v_norm)

    vmin, vmax = np.nanpercentile(u_norm.compressed(), [2.0, 98.0])
    vmin = min(vmin, 0.0)
    vmax = max(vmax, 0.0)
    levels = np.linspace(vmin, vmax, cfg.CV_CHECK_LEVELS)
    x_plot = x[ix] / h
    y_plot = y[iy] / h

    fig, ax = plt.subplots(figsize=(15.0, 7.0), constrained_layout=True)
    contour = ax.contourf(x_plot, y_plot, u_norm.T, levels=levels, cmap="seismic", extend="both")
    cbar = fig.colorbar(contour, ax=ax, pad=0.018)
    cbar.set_label(r"$\langle U\rangle_z/U_h$")
    ax.streamplot(x_plot, y_plot, u_norm.T, v_norm.T, color="black", density=2.0, linewidth=0.65, arrowsize=0.75,
                  minlength=0.08, zorder=4)
    ax.contourf(x_plot, y_plot, solid.T.astype(float), levels=[0.5, 1.5], colors=["0.5"], zorder=5)

    first = True
    for i in range(len(geometry["cvs"])):
        corners = geometry["cvs"][i]
        if np.max(corners[:, 0]) < x_min or np.min(corners[:, 0]) > x_max:
            continue
        info = geometry["face_info"][i]
        outline = np.vstack([corners, corners[0]]) / h
        lower = info["lower_used"] / h
        upper = info["upper_used"] / h
        label_cv = None
        label_low = None
        label_up = None
        label_normal = None
        if first:
            label_cv = "Fitted CV"
            label_low = "Lower face used"
            label_up = "Upper face used"
            label_normal = "Face end points"
        ax.plot(outline[:, 0], outline[:, 1], color="cyan", linewidth=2.2, linestyle="--", zorder=7, label=label_cv)
        if len(lower) == 0:
            continue
        ax.plot(lower[:, 0], lower[:, 1], color="gold", linewidth=5.0, zorder=8, label=label_low)
        ax.plot(upper[:, 0], upper[:, 1], color="magenta", linewidth=5.0, zorder=8, label=label_up)
        for end in (0, 1):
            ax.plot([lower[end, 0], upper[end, 0]], [lower[end, 1], upper[end, 1]], color="white", linewidth=1.8,
                    linestyle=":", zorder=8, label=label_normal)
            label_normal = None

        force = geometry["forces"][i]
        d_i = np.nan
        if np.isfinite(force) and not np.isclose(force, 0.0):
            d_i = geometry["moments"][i] / force
        center = np.mean(np.vstack([lower, upper]), axis=0)
        ax.text(center[0], center[1] + 0.10, rf"$d_i/h = {d_i / h:.3f}$", ha="center", va="bottom", zorder=9,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75})
        first = False

    ax.axhline(1.0, color="black", linewidth=1.4, linestyle="-.", label=r"Panel top, $y/h = 1$")
    ax.set_xlim(x_min / h, x_max / h)
    ax.set_ylim(0.0, y_max / h)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$x/h$")
    ax.set_ylabel(r"$y/h$")
    style.legend(fig, ax, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=5)
    style.figure_title(fig, rf"Jackson CVs, {case['label']}: $d/h = {d / h:.3f}$")
    style.save(fig, cfg.DISPLACEMENT_DIR, f"{case['name']}_Jackson_CV_check.png")
