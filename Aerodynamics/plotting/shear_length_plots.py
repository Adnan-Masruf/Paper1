"""Figure of the shear-length (L_s) analysis."""
import matplotlib.pyplot as plt
import numpy as np

import config as cfg
from plotting import style

style.apply_style()                    # the font rule of config.py


def plot_shear_length(records):
    """Ls_over_h_and_lp.png:  a) L_s/h,  b) L_s/l_p  against lambda_p, one line per le;
    b) also has the mean over le, the min-max envelope and the sub-grid limit 0.5 dy / mean(l_p)."""
    fig, axes = plt.subplots(1, 2, figsize=(15.0, 6.5), constrained_layout=True)

    ax = axes[0]
    style.plot_by_le(ax, records, "Ls_over_h", cfg.LINE_WIDTH)
    ax.set_ylabel(r"$L_s/h$")
    style.panel_title(ax, "Shear length over panel top")
    ax.grid(True, linestyle="--", alpha=0.4)

    ax = axes[1]
    style.plot_by_le(ax, records, "Ls_over_lp", cfg.LINE_WIDTH)
    lp = []                                        # sub-grid limit 0.5 dy / mean(l_p)
    for r in records:
        lp.append(r["l_p"])
    subgrid = 0.5 * cfg.DY_GRID / np.mean(lp)
    style.mean_envelope_legend(ax, records, "Ls_over_lp", subgrid)
    ax.set_ylabel(r"$L_s/l_p$")             # l_p = h - le - LE_OFFSET, as in d'/l_p
    style.panel_title(ax, "Shear length over panel extent")
    ax.grid(True, linestyle="--", alpha=0.4)

    for ax in axes:
        style.headroom(ax)
    style.x_label(fig, axes, style.LAMBDA_LABEL)
    style.legend(fig, axes, handles=style.le_handles(axes[0]), panel_axes=[axes[0]], loc="best")   # le only; trend legend in b)
    style.panel_letters(axes)
    style.figure_title(fig, r"Shear length scale $L_s = U/(\partial U/\partial y)$")
    style.save(fig, cfg.SHEAR_LENGTH_DIR, "Ls_over_h_and_lp.png")
