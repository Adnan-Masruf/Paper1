"""Figure of the raw against filtered x-spectra (one figure per case)."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import config as cfg
from plotting import style

style.apply_style()                    # the font rule of config.py

ROWS = (("u", r"$k_x E_{uu} / u_*^2$"), ("v", r"$k_x E_{vv} / u_*^2$"))


def plot_case(r):
    """spectra_<case>.png: rows u and v, one column per height; raw = black line, filtered = shaded,
    red dotted lines = wavelengths removed by the filter, grey dashed line = pitch Sx."""
    c = r["case"]
    lam = r["lambda_x"]
    n_h = len(r["y_rows"])
    fig, axes = plt.subplots(2, n_h, figsize=(3.6 * n_h, 6.4), sharex=True, sharey="row", constrained_layout=True, squeeze=False)
    for i in range(2):
        comp, ylabel = ROWS[i]
        for k in range(n_h):
            ax = axes[i, k]
            raw = r["spec"][comp + "_raw"][k]
            flt = r["spec"][comp + "_flt"][k]
            ax.fill_between(lam, 0.0, flt, step="mid", color=cfg.SPECTRA_FILTERED_COLOR, alpha=0.5, linewidth=0, label="filtered")
            ax.plot(lam, raw, drawstyle="steps-mid", color="k", linewidth=1.0, label="raw")
            for n in range(len(lam)):
                if r["removed"][n]:
                    ax.axvline(lam[n], color="r", linestyle=":", linewidth=1.0)
            ax.axvline(c["Sx"], color="0.5", linestyle="--", linewidth=0.8)
            ax.set_xscale("log")
            ax.grid(alpha=0.3)
            if i == 0:
                style.panel_title(ax, f"y = {r['y_rows'][k] / r['h']:.2f} h")
            if not cfg.COMMON_AXIS_LABELS and k == 0:
                ax.set_ylabel(ylabel)
        if cfg.COMMON_AXIS_LABELS:
            axes[i, 0].set_ylabel(ylabel)
    # legend entries for the marker lines
    axes[0, 0].plot([], [], color="r", linestyle=":", linewidth=1.0, label="removed by filter")
    axes[0, 0].plot([], [], color="0.5", linestyle="--", linewidth=0.8, label=r"pitch $S_x$")
    style.legend(fig, axes, panel_axes=[axes[0, -1]], loc="upper left")
    style.panel_letters(axes)
    style.x_label(fig, axes, r"$\lambda_x$ [m]")
    style.figure_title(fig, f"Raw and filtered spectra, {c['label']}")
    path = os.path.join(cfg.SPECTRA_DIR, f"spectra_{c['name']}.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("Saved:", path)
