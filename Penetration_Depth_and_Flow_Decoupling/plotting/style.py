"""Small helpers shared by the plotting modules."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import config as cfg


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


def shade_gaps(ax, gaps):
    """Lower panel edge le'/h of each case as a dotted line in the le colour; with GAP_SHADING also stacked bands
    0 -> le'/h (one colour per le) and a triangle on the left axis.  gaps = list of (le'/h, colour)."""
    for ye, col in gaps:
        ax.axhline(ye, color=col, linestyle=(0, (1, 3)), linewidth=1.6, alpha=0.9)
    if not cfg.GAP_SHADING:
        return
    lower = 0.0
    for ye, col in sorted(gaps):
        ax.axhspan(lower, ye, facecolor=col, alpha=cfg.GAP_SHADE_ALPHA, linewidth=0, zorder=0)
        ax.plot([0.0], [ye], marker=">", markersize=13, color=col, markeredgecolor="k", markeredgewidth=0.8,
                transform=ax.get_yaxis_transform(), clip_on=False, zorder=6)     # x in axis fraction (left edge), y in data
        lower = ye


def le_color(le):
    if le in cfg.STYLES:
        return cfg.STYLES[le][0]
    return "k"


def le_line(le):
    if le in cfg.STYLES:
        return cfg.STYLES[le][1]
    return "-"


def sx_values(results):
    """Sorted Sx values present in a list of per-case results."""
    return sorted(set(r["case"]["Sx"] for r in results))


def cases_with_sx(results, sx):
    """Results of one Sx, sorted by le."""
    sub = [r for r in results if np.isclose(r["case"]["Sx"], sx)]
    sub.sort(key=lambda r: r["case"]["le"])
    return sub
