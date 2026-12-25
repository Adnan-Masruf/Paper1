"""Figures of the d_p / l_p and rho_v part."""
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
RHO_COLOR = {"footprint": "tab:red", "between": "tab:blue"}


def save(fig, name):
    path = os.path.join(cfg.DP_RHO_DIR, name)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("Saved:", path)


def rho_xlabel():
    label = r"$\rho_v$ with $v'(y_{ref})$"
    if cfg.RHO_KIND != "best":
        label += "  (zero lag)"
    return label


def plot_dp_over_lp(table):
    """dp_over_lp_vs_lambda_p.png: one panel per sector in DP_PLOT_SECTORS (default: all columns only), one line per le;
    black dashed mean over le if DP_SHOW_MEAN."""
    n = len(cfg.DP_PLOT_SECTORS)
    fig, axes = plt.subplots(1, n, figsize=(7.0 * n + 1.0, 6.5), sharey=True, constrained_layout=True, squeeze=False)
    axes = axes[0]
    le_values = sorted(set(t["le"] for t in table))
    lam_values = sorted(set(round(t["lambda_p"], 6) for t in table))
    for ax, s in zip(axes, cfg.DP_PLOT_SECTORS):
        for le in le_values:
            sub = [t for t in table if np.isclose(t["le"], le)]
            sub.sort(key=lambda t: t["lambda_p"])
            lam = np.array([t["lambda_p"] for t in sub])
            dp = np.array([t[s][0] for t in sub]) / cfg.LP
            lo = np.array([t[s][1] for t in sub]) / cfg.LP
            hi = np.array([t[s][2] for t in sub]) / cfg.LP
            yerr = None
            if np.all(np.isfinite(lo)) and np.all(np.isfinite(hi)):
                yerr = [np.clip(dp - lo, 0, None), np.clip(hi - dp, 0, None)]
            ax.errorbar(lam, dp, yerr=yerr, fmt="o", linestyle=style.le_line(le), color=style.le_color(le), capsize=3,
                        linewidth=cfg.LINE_WIDTH, label=rf"$l_e$ = {le:g} m")
        if cfg.DP_SHOW_MEAN:
            mean = []
            for lv in lam_values:
                mean.append(np.nanmean([t[s][0] / cfg.LP for t in table if round(t["lambda_p"], 6) == lv]))
            ax.plot(lam_values, mean, "k--", linewidth=2.0, marker="s", markersize=5, label="mean of le")
        ax.axhline(1.0, color="0.5", linestyle=":", linewidth=1)
        if n > 1:
            style.panel_title(ax, SECTOR_TITLE[s])
        ax.grid(alpha=0.3)
    style.x_label(fig, axes, r"$\lambda_p$")
    style.y_label(fig, axes, r"$d_p / l_p$")
    style.legend(fig, axes, panel_axes=[axes[0]])
    style.panel_letters(axes)
    style.figure_title(fig, "Turbulence penetration depth")    # bars: d_p range over H_SWEEP; dotted line: d_p = l_p
    save(fig, "dp_over_lp_vs_lambda_p.png")


def plot_rho(results):
    """rho_v_profiles_footprint_between.png: one panel per Sx, footprint (red) and between (blue), line style = le."""
    key = "rho_v" if cfg.RHO_KIND == "best" else "rho_v0"
    chosen = []
    for s in ("footprint", "between"):
        if s in cfg.SECTORS:
            chosen.append(s)
    if not chosen:
        return
    sx_list = style.sx_values(results)
    fig, axes = plt.subplots(1, len(sx_list), figsize=(7.2 * len(sx_list), 9.2), sharey=True, constrained_layout=True, squeeze=False)
    for j, sx in enumerate(sx_list):
        ax = axes[0, j]
        for r in style.cases_with_sx(results, sx):
            c = r["case"]
            y_over_h = r["y"] / c["h"]
            for s in chosen:
                prof = r["profs"].get(s)
                if prof is not None:
                    ax.plot(prof[key], y_over_h, color=RHO_COLOR[s], linestyle=style.le_line(c["le"]), linewidth=cfg.LINE_WIDTH)
            ax.axhline(cases.lower_panel_edge(c) / c["h"], color="0.55", linestyle=(0, (1, 3)), linewidth=0.9)
        ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
        ax.axhline(cfg.Y_REF_OVER_H, color="0.75", linestyle="-", linewidth=0.6)
        ax.axvline(0.0, color="0.6", linewidth=0.6)
        style.panel_title(ax, f"Sx = {sx:g} m")
        ax.set_xlim(*cfg.RHO_XLIM)
        ax.grid(alpha=0.3)
    axes[0, 0].set_ylim(0, cfg.Y_PLOT_MAX_OVER_H)
    style.x_label(fig, axes, rho_xlabel())
    style.y_label(fig, axes, r"$y/h$")
    names = {"footprint": "footprint (under the panels)", "between": "between the panels"}
    handles = []
    for s in chosen:
        handles.append(Line2D([], [], color=RHO_COLOR[s], linewidth=2, label=names[s]))
    for le in sorted(set(r["case"]["le"] for r in results)):
        handles.append(Line2D([], [], color="0.3", linestyle=style.le_line(le), linewidth=2, label=rf"$l_e$ = {le:g} m"))
    style.legend(fig, axes, handles=handles, panel_axes=[axes[0, -1]], loc="upper right")
    style.panel_letters(axes)
    style.figure_title(fig, rf"$\rho_v$: footprint and between-panel columns.  grey dashed = panel top h, grey dotted = le' (lower panel edge), "
                 rf"thin grey = $y_{{ref}}$ = {cfg.Y_REF_OVER_H:g} h", fontsize=cfg.TEXT_SIZE)
    save(fig, "rho_v_profiles_footprint_between.png")


def plot_rho_all_columns(results):
    """rho_v_profiles_all_columns.png: one panel per Sx in RHO_ALL_SX, one line per le, rho_v over every column."""
    if "all" not in cfg.SECTORS:
        return
    key = "rho_v" if cfg.RHO_KIND == "best" else "rho_v0"
    sx_list = []
    for sx in cfg.RHO_ALL_SX:
        if len(style.cases_with_sx(results, sx)) > 0:
            sx_list.append(sx)
    if not sx_list:
        return
    fig, axes = plt.subplots(1, len(sx_list), figsize=(7.2 * len(sx_list), 9.2), sharey=True, constrained_layout=True, squeeze=False)
    for j, sx in enumerate(sx_list):
        ax = axes[0, j]
        gaps = []
        for r in style.cases_with_sx(results, sx):
            c = r["case"]
            prof = r["profs"].get("all")
            if prof is None:
                continue
            col = style.le_color(c["le"])
            ax.plot(prof[key], r["y"] / c["h"], color=col, linestyle=style.le_line(c["le"]), linewidth=3.4, label=rf"$l_e$ = {c['le']:g} m")
            gaps.append((cases.lower_panel_edge(c) / c["h"], col))     # lower panel edge le'/h, in the le colour
        style.shade_gaps(ax, gaps)
        ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
        ax.axhline(cfg.Y_REF_OVER_H, color="0.75", linestyle="-", linewidth=0.6)
        ax.axvline(0.0, color="0.6", linewidth=0.6)
        style.panel_title(ax, f"Sx = {sx:g} m")
        ax.set_xlim(*cfg.RHO_XLIM)
        ax.grid(alpha=0.3)
    axes[0, 0].set_ylim(0, cfg.Y_PLOT_MAX_OVER_H)
    style.x_label(fig, axes, rho_xlabel())
    style.y_label(fig, axes, r"$y/h$")
    style.legend(fig, axes, panel_axes=[axes[0, -1]], loc="upper right")
    style.panel_letters(axes)
    style.figure_title(fig, "Correlation of vertical velocity fluctuation")
    save(fig, "rho_v_profiles_all_columns.png")
