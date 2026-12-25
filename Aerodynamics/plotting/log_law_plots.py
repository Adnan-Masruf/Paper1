"""Figures of the log-law (y0) fit."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

import config as cfg
from plotting import style

style.apply_style()                    # the font rule of config.py

XI_LABEL = r"$(y - d)/H$"


def sx_values(records):
    return sorted(set(r["Sx"] for r in records))


def sx_color(sx, sx_list):
    """One colour per Sx: C0, C1, ... in order of Sx."""
    for k in range(len(sx_list)):
        if np.isclose(sx_list[k], sx):
            return "C" + str(k)
    return "k"


def le_tag(ax, le):
    """l_e of the panel in its top-right corner (the panel titles can be switched off)."""
    ax.text(0.97, 0.97, rf"$l_e$ = {le:g} m", transform=ax.transAxes, ha="right", va="top", fontsize=cfg.LEGEND_SIZE,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5), zorder=10)


def sx_handles(sx_list):
    handles = []
    for sx in sx_list:
        handles.append(Line2D([], [], color=sx_color(sx, sx_list), linewidth=3, label=rf"$S_x$ = {sx:g} m"))
    return handles


def plot_phi(records):
    """phi_log_layer_check_by_le.png: ISL check Phi(y) = kappa (y - d) dU/dy / sqrt(tau), one panel per le, one line per Sx;
    thin = whole profile, thick = fitting window W1, dotted = Phi = 1 (log layer)."""
    le_list = style.le_values(records)
    sx_list = sx_values(records)
    n = len(le_list)
    fig, axes = plt.subplots(1, n, figsize=(6.5 * n, 7.5), sharex=True, sharey=True, constrained_layout=True,
                             squeeze=False)
    axes = axes[0]
    for k in range(n):
        ax = axes[k]
        le = le_list[k]
        ax.axvline(1.0, color="k", linestyle=":", linewidth=1.5)
        for r in records:
            if not np.isclose(r["le"], le):
                continue
            color = sx_color(r["Sx"], sx_list)
            fit = r["in_fit"]
            ax.plot(r["phi"], r["xi"], color=color, linewidth=1.5, alpha=0.3)
            ax.plot(r["phi"][fit], r["xi"][fit], color=color, linewidth=4)
        ax.set_yscale("log")
        ax.set_xlim(cfg.PHI_XLIM)
        style.panel_title(ax, rf"$l_e$ = {le:g} m")
        if not cfg.SHOW_PANEL_TITLES:
            le_tag(ax, le)
        ax.grid(True, which="both", alpha=0.3)
    handles = sx_handles(sx_list)
    handles.append(Line2D([], [], color="k", linestyle=":", linewidth=1.5, label=r"log layer: $\Phi = 1$"))
    style.x_label(fig, axes, r"$\Phi = \kappa (y-d)\, \partial U/\partial y\, /\, \sqrt{\tau}$")
    style.y_label(fig, axes, XI_LABEL)
    style.legend(fig, axes, handles=handles, panel_axes=[axes[0]], loc="best")
    style.panel_letters(axes)
    style.figure_title(fig, "Inertial sublayer check (thick: fitting window W1)")
    style.save(fig, cfg.LOG_LAW_DIR, "phi_log_layer_check_by_le.png")


def plot_y0_envelope(records):
    """y0_error_envelope.png: y0 (W1) against lambda_p, one line per le, shaded = all sub-windows of W1 with d and d -+ dy;
    black dashed = mean of le."""
    fig, ax = plt.subplots(figsize=(10.5, 8.0), constrained_layout=True)
    for le in style.le_values(records):
        sub = style.records_of_le(records, le)
        lam = []
        y0 = []
        low = []
        high = []
        for r in sub:
            lam.append(r["lambda_p"])
            y0.append(r["y0"])
            low.append(r["env_all_low"])
            high.append(r["env_all_high"])
        color = style.le_color(le)
        ax.fill_between(lam, low, high, color=color, alpha=0.25, linewidth=0)
        ax.plot(lam, y0, marker=style.le_marker(le), color=color, markersize=cfg.MARKER_SIZE, markeredgecolor="black",
                markeredgewidth=0.7, label=rf"$l_e$ = {le:.2f} m")
    lam, mean, low, high = style.mean_and_envelope(records, "y0")
    ax.plot(lam, mean, "k--", linewidth=2.2, marker="s", markersize=6, label=r"mean of $l_e$")
    ax.set_xlabel(style.LAMBDA_LABEL)
    ax.set_ylabel(r"$y_0$ [m]")
    ax.grid(True, alpha=0.3)
    style.headroom(ax)
    style.legend(fig, ax, loc="best")
    style.figure_title(fig, r"$y_0$ including variability in the fitting window")
    style.save(fig, cfg.LOG_LAW_DIR, "y0_error_envelope.png")


def plot_profiles(records):
    """u_over_ustar_vs_y_minus_d_over_H.png: u/u* against (y - d)/H (log axis), one panel per le with every Sx
    (colour = Sx); shaded band = W1 fitting range of each case; dotted = reference log law
    u/u* = (1/kappa) ln((y - REF_D)/REF_Y0).  Each panel starts at y = h: the lowest (h - d)/H of its cases."""
    le_list = style.le_values(records)
    sx_list = sx_values(records)
    n = len(le_list)
    fig, axes = plt.subplots(1, n, figsize=(6.5 * n, 8.0), sharex=True, constrained_layout=True, squeeze=False)
    axes = axes[0]
    for k in range(n):
        ax = axes[k]
        le = le_list[k]
        H_ref = None
        xi_bottom = np.inf                                     # lowest (h - d)/H of the cases of this le
        xi_top = 0.0
        for r in records:
            if not np.isclose(r["le"], le):
                continue
            if H_ref is None:
                H_ref = r["H"]
            xi_bottom = min(xi_bottom, (r["h"] - r["d"]) / r["H"])
            xi_top = max(xi_top, np.max(r["xi"]))
            color = sx_color(r["Sx"], sx_list)
            xi_low = (r["y_low"] - r["d"]) / r["H"]           # W1 fitting range in (y - d)/H
            xi_up = (r["y_up"] - r["d"]) / r["H"]
            ax.axhspan(xi_low, xi_up, color=color, alpha=cfg.FIT_SHADE_ALPHA, linewidth=0, zorder=0)
            ax.plot(r["u_plus"], r["xi"], color=color, linewidth=2)
        xi_ref = np.logspace(np.log10(xi_bottom), np.log10(xi_top), 200)
        u_ref = np.log((xi_ref * H_ref - cfg.REF_D) / cfg.REF_Y0) / cfg.KAPPA
        ax.plot(u_ref, xi_ref, "k:", linewidth=2)
        ax.set_yscale("log")
        ax.set_ylim(xi_bottom, xi_top * 1.05)
        style.panel_title(ax, rf"$l_e$ = {le:g} m")
        if not cfg.SHOW_PANEL_TITLES:
            le_tag(ax, le)
        ax.grid(True, which="both", alpha=0.3)
    handles = sx_handles(sx_list)
    handles.append(Line2D([], [], color="k", linestyle=":", linewidth=2,
                          label=rf"$\ln(y/y_{{0,ref}})/\kappa$, $y_{{0,ref}}$ = {cfg.REF_Y0:g} m"))
    handles.append(Patch(facecolor="0.5", alpha=0.3, label="fitting ranges"))
    axes[0].legend(handles=handles, loc=cfg.PROFILE_LEGEND_LOC)     # legend inside the first panel
    style.x_label(fig, axes, r"$u/u_*$")
    style.y_label(fig, axes, XI_LABEL)
    style.panel_letters(axes)
    style.figure_title(fig, "Mean velocity profiles above the panels")
    style.save(fig, cfg.LOG_LAW_DIR, "u_over_ustar_vs_y_minus_d_over_H.png")
