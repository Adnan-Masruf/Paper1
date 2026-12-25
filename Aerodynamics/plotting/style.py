"""Small helpers shared by the plotting modules."""
import os

import matplotlib.pyplot as plt
import numpy as np

import config as cfg

LAMBDA_LABEL = r"Plan-area density, $\lambda_p = (l_p \cos\alpha)/S_x$"


def apply_style():
    """The font rule of config.py, set once for every figure."""
    plt.rcParams.update({
        "font.family": cfg.FONT_FAMILY,
        "mathtext.fontset": cfg.MATH_FONT,
        "font.size": cfg.TEXT_SIZE,
        "figure.titlesize": cfg.SUPTITLE_SIZE,
        "figure.titleweight": cfg.SUPTITLE_WEIGHT,
        "axes.titlesize": cfg.TITLE_SIZE,
        "axes.titleweight": cfg.TITLE_WEIGHT,
        "axes.labelsize": cfg.LABEL_SIZE,
        "axes.labelweight": cfg.LABEL_WEIGHT,
        "axes.linewidth": cfg.AXES_LINE_WIDTH,
        "xtick.labelsize": cfg.TICK_SIZE,
        "ytick.labelsize": cfg.TICK_SIZE,
        "xtick.major.width": cfg.TICK_WIDTH,
        "ytick.major.width": cfg.TICK_WIDTH,
        "xtick.major.size": cfg.TICK_LENGTH,
        "ytick.major.size": cfg.TICK_LENGTH,
        "xtick.direction": cfg.TICK_DIRECTION,
        "ytick.direction": cfg.TICK_DIRECTION,
        "legend.fontsize": cfg.LEGEND_SIZE,
        "lines.linewidth": cfg.LINE_WIDTH,
    })


def figure_title(fig, text, **kwargs):
    """Title of the whole figure, if SHOW_FIGURE_TITLE.
    If the figure already has the common legend on top, the title is written as the legend's heading
    (a separate suptitle would overlap it).  So call style.legend BEFORE style.figure_title."""
    if not cfg.SHOW_FIGURE_TITLE:
        return
    if cfg.COMMON_LEGEND and fig.legends:
        size = kwargs.get("fontsize", cfg.SUPTITLE_SIZE)
        fig.legends[0].set_title(text, prop={"size": size, "weight": cfg.SUPTITLE_WEIGHT, "family": cfg.FONT_FAMILY})
        return
    fig.suptitle(text, **kwargs)


def panel_title(ax, text, **kwargs):
    """Title of one subplot, if SHOW_PANEL_TITLES."""
    if cfg.SHOW_PANEL_TITLES:
        ax.set_title(text, **kwargs)


def x_label(fig, axes, label):
    """One common x label under the figure (COMMON_AXIS_LABELS) or a label under every panel of the bottom row."""
    axes = np.atleast_2d(axes)
    if cfg.COMMON_AXIS_LABELS:
        fig.supxlabel(label, fontsize=cfg.LABEL_SIZE, fontweight=cfg.LABEL_WEIGHT)
    else:
        for ax in axes[-1, :]:
            ax.set_xlabel(label)


def y_label(fig, axes, label):
    """One common y label left of the figure (COMMON_AXIS_LABELS) or a label beside every panel of the left column."""
    axes = np.atleast_2d(axes)
    if cfg.COMMON_AXIS_LABELS:
        fig.supylabel(label, fontsize=cfg.LABEL_SIZE, fontweight=cfg.LABEL_WEIGHT)
    else:
        for ax in axes[:, 0]:
            ax.set_ylabel(label)


def legend(fig, axes, handles=None, panel_axes=None, **panel_kwargs):
    """COMMON_LEGEND: one horizontal legend above all panels (each label once).
    Otherwise a legend inside each axis of panel_axes (default: every panel), as before."""
    all_axes = list(np.ravel(axes))
    if cfg.COMMON_LEGEND:
        labels = []
        if handles is None:
            handles = []
            for ax in all_axes:                                  # collect the entries of every panel, each label once
                h, l = ax.get_legend_handles_labels()
                for k in range(len(l)):
                    if l[k] not in labels:
                        handles.append(h[k])
                        labels.append(l[k])
        else:
            for h in handles:
                labels.append(h.get_label())
        if handles:
            fig.legend(handles, labels, loc="outside upper center", ncol=len(handles), frameon=False)
        return
    if panel_axes is None:
        panel_axes = all_axes
    for ax in panel_axes:
        if handles is None:
            ax.legend(**panel_kwargs)
        else:
            ax.legend(handles=handles, **panel_kwargs)


def panel_letters(axes):
    """a), b), c), ... in the corner of each subplot (row by row), if PANEL_LETTERS."""
    if not cfg.PANEL_LETTERS:
        return
    letters = "abcdefghijklmnopqrstuvwxyz"
    x, y = cfg.PANEL_LETTER_POSITION
    all_axes = list(np.ravel(axes))
    if len(all_axes) < 2:                                    # no letter on a single plot
        return
    for k in range(len(all_axes)):
        text = cfg.PANEL_LETTER_FORMAT.format(letters[k])
        all_axes[k].text(x, y, text, transform=all_axes[k].transAxes, ha="left", va="top", fontsize=cfg.PANEL_LETTER_SIZE,
                         fontweight=cfg.PANEL_LETTER_WEIGHT, zorder=10,
                         bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5))


def le_color(le):
    """Colour of one le from config.LE_STYLES (black if le is not listed)."""
    for key in cfg.LE_STYLES:
        if np.isclose(key, le):
            return cfg.LE_STYLES[key][0]
    return "k"


def le_marker(le):
    """Marker of one le from config.LE_STYLES (circle if le is not listed)."""
    for key in cfg.LE_STYLES:
        if np.isclose(key, le):
            return cfg.LE_STYLES[key][1]
    return "o"


def save(fig, folder, name):
    """Save the figure as folder/name, show it if SHOW_PLOTS, then close it."""
    path = os.path.join(folder, name)
    fig.savefig(path, dpi=cfg.DPI, bbox_inches="tight")
    print("Saved:", path)
    if cfg.SHOW_PLOTS:
        plt.show()
    plt.close(fig)


# =============================================================================
# RECORDS (one dict per case) AGAINST lambda_p
# =============================================================================
def le_values(records):
    """Sorted le values present in the records."""
    values = []
    for r in records:
        if r["le"] not in values:
            values.append(r["le"])
    return sorted(values)


def records_of_le(records, le):
    """Records of one le, sorted by lambda_p."""
    sub = []
    for r in records:
        if np.isclose(r["le"], le):
            sub.append(r)
    lam = np.array([r["lambda_p"] for r in sub])
    order = np.argsort(lam)
    sorted_sub = []
    for k in order:
        sorted_sub.append(sub[k])
    return sorted_sub


def plot_by_le(ax, records, key, line_width):
    """One marker set per le (line_width = 0: markers only)."""
    for le in le_values(records):
        sub = records_of_le(records, le)
        lam = [r["lambda_p"] for r in sub]
        values = [r[key] for r in sub]
        ax.plot(lam, values, marker=le_marker(le), color=le_color(le), markersize=cfg.MARKER_SIZE,
                linewidth=line_width, alpha=0.8, markeredgecolor="black", markeredgewidth=0.7,
                label=rf"$l_e$ = {le:.2f} m")


def mean_and_envelope(records, key):
    """Per lambda_p: mean, min and max of `key` over le."""
    lam_values = sorted(set(round(r["lambda_p"], 8) for r in records))
    mean = []
    low = []
    high = []
    for lam in lam_values:
        values = []
        for r in records:
            if np.isclose(r["lambda_p"], lam) and np.isfinite(r[key]):
                values.append(r[key])
        if values:
            mean.append(np.mean(values))
            low.append(np.min(values))
            high.append(np.max(values))
        else:
            mean.append(np.nan)
            low.append(np.nan)
            high.append(np.nan)
    return lam_values, mean, low, high


def headroom(ax):
    """Raise the top of the y axis by PANEL_HEADROOM of the y range (room for the panel letter)."""
    bottom, top = ax.get_ylim()
    ax.set_ylim(bottom, top + cfg.PANEL_HEADROOM * (top - bottom))


def le_handles(ax):
    """The legend entries of the le lines of one panel (for the common legend on top)."""
    handles, labels = ax.get_legend_handles_labels()
    out = []
    for k in range(len(labels)):
        if labels[k].startswith("$l_e$"):
            out.append(handles[k])
    return out


def mean_envelope_legend(ax, records, key, subgrid):
    """Mean over le (black dashed), min-max envelope over le (grey) and the sub-grid limit, with their own legend
    inside this panel."""
    lam, mean, low, high = mean_and_envelope(records, key)
    line, = ax.plot(lam, mean, color="black", linestyle="--", linewidth=2.5, label="Mean trend")
    band = ax.fill_between(lam, low, high, color="black", alpha=0.15, label=r"Envelope across $l_e$")
    note, = ax.plot([], [], " ", label=rf"Sub-grid limit ($0.5\Delta y$): $\pm {subgrid:.3f}$")
    ax.legend(handles=[line, band, note], loc=cfg.TREND_LEGEND_LOC)

