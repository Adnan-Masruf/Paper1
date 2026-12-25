"""Figures of the penetration-depth analysis."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

import config as cfg
from plotting import style

style.apply_style()                    # the font rule of config.py


def save(fig, name, dpi=150):
    path = os.path.join(cfg.PENETRATION_DIR, name)
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    print("Saved:", path)


# =============================================================================
# V_r PROFILES
# =============================================================================
def plot_profiles(results, sector, filename):
    """V_r/V_r,tip against y/h, one panel per Sx, lines coloured by le, dot at d_p."""
    sx_list = style.sx_values(results)
    fig, axes = plt.subplots(1, len(sx_list), figsize=(5.0 * len(sx_list), 6.0), sharey=True, constrained_layout=True, squeeze=False)
    for j, sx in enumerate(sx_list):
        ax = axes[0, j]
        for r in style.cases_with_sx(results, sx):
            le = r["case"]["le"]
            color, line = style.le_color(le), style.le_line(le)
            ax.plot(r["ratio"][(cfg.H_THRESHOLD, sector)], r["y"] / r["h"], color=color, linestyle=line, linewidth=cfg.LINE_WIDTH,
                    label=rf"$l_e$ = {le:g} m")
            dp = r["dp"][(cfg.H_THRESHOLD, sector)]
            if np.isfinite(dp):
                ax.plot(cfg.VR_RATIO, (r["h"] - dp) / r["h"], "o", color=color, markersize=7)
            ax.axhline(r["le_lo"] / r["h"], color=color, linestyle=(0, (1, 3)), linewidth=0.9)
        ax.axvline(cfg.VR_RATIO, color="0.5", linestyle=":", linewidth=0.8)
        ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
        style.panel_title(ax, f"Sx = {sx:g} m")
        ax.set_xlim(0, 1.3)
        ax.grid(alpha=0.3)
    axes[0, 0].set_ylim(0, 1.3)
    style.legend(fig, axes)
    style.panel_letters(axes)
    style.x_label(fig, axes, r"$A_r / A_{r,tip}$")
    style.y_label(fig, axes, r"$y/h$")
    style.figure_title(fig, f"Interfacial-eddy volume, {sector} columns (H = {cfg.H_THRESHOLD:g}).  Dots: d_p at V_r/V_r,tip = {cfg.VR_RATIO:g};\n"
                 "dotted horizontals: l_e';  dashed: tip plane", fontsize=cfg.TEXT_SIZE)
    save(fig, filename)


def plot_sectors(results, norm="own"):
    """norm = 'own': each sector over its own tip value (the paper, dots = d_p);  norm = 'all': over the all-column V_r,tip."""
    chosen = []
    for s in ("footprint", "between"):
        if s in cfg.SECTORS:
            chosen.append(s)
    if not chosen:
        return
    sx_list = style.sx_values(results)
    fig, axes = plt.subplots(len(chosen), len(sx_list), figsize=(5.0 * len(sx_list), 0.5 + 5.0 * len(chosen)), sharey=True,
                             constrained_layout=True, squeeze=False)
    for i, sector in enumerate(chosen):
        for j, sx in enumerate(sx_list):
            ax = axes[i, j]
            for r in style.cases_with_sx(results, sx):
                le = r["case"]["le"]
                color, line = style.le_color(le), style.le_line(le)
                if norm == "own":
                    prof = r["ratio"][(cfg.H_THRESHOLD, sector)]
                else:
                    prof = r["ratio_allnorm"][sector]
                ax.plot(prof, r["y"] / r["h"], color=color, linestyle=line, linewidth=cfg.LINE_WIDTH, label=rf"$l_e$ = {le:g} m")
                dp = r["dp"][(cfg.H_THRESHOLD, sector)]
                if norm == "own" and np.isfinite(dp):
                    ax.plot(cfg.VR_RATIO, (r["h"] - dp) / r["h"], "o", color=color, markersize=7)
                ax.axhline(r["le_lo"] / r["h"], color=color, linestyle=(0, (1, 3)), linewidth=0.9)
            ax.axvline(cfg.VR_RATIO, color="0.5", linestyle=":", linewidth=0.8)
            ax.axhline(1.0, color="0.4", linestyle="--", linewidth=0.8)
            style.panel_title(ax, f"{sector}, Sx = {sx:g} m")
            ax.set_xlim(0, 1.3)
            ax.grid(alpha=0.3)
            if j == 0:
                ax.set_ylim(0, 1.3)
    style.legend(fig, axes, panel_axes=list(axes[:, 0]))
    style.panel_letters(axes)
    style.x_label(fig, axes, r"$A_r / A_{r,tip}$" if norm == "own" else r"$V_{r,sector} / V_{r,tip}^{all}$")
    style.y_label(fig, axes, r"$y/h$")
    save(fig, "penetration_Vr_sectors.png" if norm == "own" else "penetration_Vr_sectors_allnorm.png")


# =============================================================================
# d_p SUMMARIES
# =============================================================================
def rows_with_le(rows, le, key):
    sub = [r for r in rows if np.isclose(r["le"], le)]
    sub.sort(key=lambda r: r[key])
    return sub


def plot_summary(rows):
    """d_p/h against lambda_p (with the dense/sparse bands and d0/h), and d_p against d0."""
    fig, ax = plt.subplots(1, 2, figsize=(14, 6), constrained_layout=True)
    for le in sorted(set(r["le"] for r in rows)):
        color = style.le_color(le)
        sub = rows_with_le(rows, le, "lambda_p")
        lam = np.array([r["lambda_p"] for r in sub])
        dph = np.array([r["dp_over_h"] for r in sub])
        lo = np.array([r["dp_over_h_Hmin"] for r in sub])
        hi = np.array([r["dp_over_h_Hmax"] for r in sub])
        ax[0].errorbar(lam, dph, yerr=[dph - lo, hi - dph], fmt="o-", color=color, capsize=3, label=rf"$d_p/h$, $l_e$ = {le:g} m")
        d0h = np.array([r["d0_over_h"] for r in sub])
        if np.any(np.isfinite(d0h)):
            ax[0].plot(lam, d0h, "s", mfc="none", color=color, label=rf"$d_0/h$ (Jackson), $l_e$ = {le:g} m")
        d0 = np.array([r["d0_jackson"] for r in sub])
        dp = np.array([r["dp_all"] for r in sub])
        ax[1].plot(d0, dp, "o", color=color, label=rf"$l_e$ = {le:g} m")
    ax[0].axhspan(0, cfg.DENSE_MAX, color="0.9")
    ax[0].axhspan(cfg.SPARSE_MIN, 1.05, color="0.9")
    ax[0].text(0.01, cfg.DENSE_MAX / 2, "dense", transform=ax[0].get_yaxis_transform(), va="center")
    ax[0].text(0.01, 0.85, "sparse", transform=ax[0].get_yaxis_transform(), va="center")
    ax[0].set_xlabel(r"$\lambda_p$")
    ax[0].set_ylabel(r"$d_p / h$")
    ax[0].set_ylim(0, 1.05)
    ax[0].grid(alpha=0.3)
    ax[0].legend(ncol=2)
    values = [r["d0_jackson"] for r in rows] + [r["dp_all"] for r in rows]
    lim = max(1e-9, np.nanmax(values) * 1.1)
    ax[1].plot([0, lim], [0, lim], "k:", linewidth=0.8)
    ax[1].set_xlabel(r"$d_0 = h - d_{Jackson}$ (m)")
    ax[1].set_ylabel(r"$d_p$ (m)")
    ax[1].grid(alpha=0.3)
    ax[1].legend()
    save(fig, "penetration_depth_summary.png")


def plot_sector_depths(rows):
    """d_p against Sx for all / footprint / between: threshold range (bars), W1 and W2 (triangles), 4-cell line."""
    n = len(cfg.SECTORS)
    fig, axes = plt.subplots(1, n, figsize=(5.3 * n, 5.8), sharey=True, constrained_layout=True, squeeze=False)
    axes = axes[0]
    for ax, s in zip(axes, cfg.SECTORS):
        for le in sorted(set(r["le"] for r in rows)):
            color = style.le_color(le)
            sub = rows_with_le(rows, le, "Sx")
            sx = np.array([r["Sx"] for r in sub])
            dp = np.array([r[f"dp_{s}"] for r in sub])
            lo = np.array([r[f"dp_{s}_thr_lo"] for r in sub])
            hi = np.array([r[f"dp_{s}_thr_hi"] for r in sub])
            ax.errorbar(sx, dp, yerr=[np.clip(dp - lo, 0, None), np.clip(hi - dp, 0, None)], fmt="o-", color=color, capsize=3,
                        label=rf"$l_e$ = {le:g} m")
            if cfg.SPLIT_WINDOW:
                ax.plot(sx * 1.02, [r[f"dp_{s}_W1"] for r in sub], "v", color=color, mfc="none", markersize=5)
                ax.plot(sx * 1.02, [r[f"dp_{s}_W2"] for r in sub], "^", color=color, mfc="none", markersize=5)
            for k in range(len(sub)):
                if sub[k][f"dp_{s}_fragile"]:
                    ax.annotate("!", (sx[k], dp[k]), textcoords="offset points", xytext=(6, 4), color="red", fontweight="bold")
        ax.axhline(4 * rows[0]["dy"], color="0.5", linestyle=":", linewidth=1)
        ax.text(0.02, 4 * rows[0]["dy"], "4 cells", transform=ax.get_yaxis_transform(), va="bottom", color="0.4")
        style.panel_title(ax, s)
        ax.grid(alpha=0.3)
    style.x_label(fig, axes, "Sx (m)")
    style.y_label(fig, axes, r"$d_p$ (m)")
    style.legend(fig, axes, panel_axes=[axes[0]])
    style.panel_letters(axes)
    style.figure_title(fig, f"bars: V_r/V_r,tip threshold {min(cfg.VR_SWEEP):g}-{max(cfg.VR_SWEEP):g};  open triangles: first (v) and "
                 f"second (^) half of the window;  red !: fragile", fontsize=cfg.TEXT_SIZE)
    save(fig, "penetration_depth_sectors.png")


# =============================================================================
# EDDY MAPS
# =============================================================================
def footprint_spans(r):
    """x-ranges of the runs of footprint columns."""
    x, cols = r["x"], r["footprint_cols"]
    edges = np.flatnonzero(np.diff(np.r_[0, cols.astype(int), 0]))
    spans = []
    for k in range(0, len(edges), 2):
        a, b = edges[k], edges[k + 1]
        spans.append((x[a], x[min(b, len(x)) - 1]))
    return spans


def decorate_map(ax, r, yv, ymax, show_x=True, ylabel=True):
    """Panels in black, tip plane (dashed), lower panel edge (dotted), footprint bands, fonts."""
    x, plate, h = r["x"], r["plate"], r["h"]
    if plate.any():
        ax.contourf(x, yv, plate[:len(yv)].astype(float), levels=[0.5, 1.5], colors="k")
    ax.axhline(h, color="0.3", linestyle="--", linewidth=1.2)
    ax.axhline(r["le_lo"], color="0.3", linestyle=":", linewidth=1.4)
    for x0, x1 in footprint_spans(r):
        ax.axvspan(x0, x1, color="0.5", alpha=0.07, linewidth=0)
    ax.set_ylim(0, ymax)
    ax.set_xlim(x[0], x[-1])
    if ylabel:
        ax.set_ylabel("y (m)")
    if not show_x:
        ax.tick_params(axis="x", labelbottom=False)


def corner_label(ax, text):
    ax.text(0.008, 0.965, text, transform=ax.transAxes, ha="left", va="top", fontweight=cfg.TEXT_WEIGHT,
            bbox=dict(facecolor="white", edgecolor="0.6", alpha=0.92, pad=3.0), zorder=10)


def plot_eddy_maps(results):
    """eddies_<case>.png: sample snapshots of -u'v'/tau_tip (black outline = interfacial eddies), then the occupancy map."""
    cmap = plt.get_cmap("RdBu_r")
    for r in results:
        c, x, y, h, plate = r["case"], r["x"], r["y"], r["h"], r["plate"]
        ymax = cfg.EDDY_YMAX_OVER_H * h
        jmax = int(np.searchsorted(y, ymax)) + 1
        yv = y[:jmax]
        n_snap = len(r["snaps"])
        fig = plt.figure(figsize=(17, 3.9 * (n_snap + 1) + 1.9))
        gs = fig.add_gridspec(n_snap + 2, 2, height_ratios=[1.0] * n_snap + [0.30, 1.0], width_ratios=[1, 0.022], hspace=0.10,
                              wspace=0.025, left=0.075, right=0.915, top=0.90, bottom=0.075)
        axes = []
        mesh = None
        for k in range(n_snap):
            ax = fig.add_subplot(gs[k, 0])
            axes.append(ax)
            sn = r["snaps"][k]
            stress = np.where(plate, np.nan, sn["stress"])[:jmax]
            mesh = ax.pcolormesh(x, yv, stress, cmap=cmap, vmin=-cfg.EDDY_STRESS_LIM, vmax=cfg.EDDY_STRESS_LIM, shading="auto")
            other = (sn["strong"] & ~sn["inter"])[:jmax].astype(float)
            inter = sn["inter"][:jmax].astype(float)
            if other.max() > 0:
                ax.contour(x, yv, other, levels=[0.5], colors="0.35", linewidths=0.8)
            if inter.max() > 0:
                ax.contour(x, yv, inter, levels=[0.5], colors="k", linewidths=2.0)
            decorate_map(ax, r, yv, ymax, show_x=False, ylabel=not cfg.COMMON_AXIS_LABELS)
            corner_label(ax, f"Snapshot {k + 1}")
        if axes:
            handles = [Patch(facecolor=cmap(0.92), edgecolor="k", label=rf"$-u'v' > {cfg.H_THRESHOLD:g}\,\tau_{{tip}}$"),
                       Patch(facecolor=cmap(0.08), edgecolor="k", label=rf"$-u'v' < -{cfg.H_THRESHOLD:g}\,\tau_{{tip}}$")]
            axes[0].legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.015), ncol=2,
                           frameon=False, handlelength=1.8, handleheight=1.2, columnspacing=1.6)
            cb = fig.colorbar(mesh, cax=fig.add_subplot(gs[0:n_snap, 1]))
            cb.set_label(r"$-u'v'/\tau_{tip}$")
        # continuation dots between the snapshots and the average
        sp = fig.add_subplot(gs[n_snap, 0])
        sp.axis("off")
        sp.plot([0.5, 0.5, 0.5], [0.80, 0.50, 0.20], "o", color="0.25", markersize=8, transform=sp.transAxes, clip_on=False)
        # occupancy map
        ax = fig.add_subplot(gs[n_snap + 1, 0])
        occ = np.where(plate, np.nan, r["occ2d"])[:jmax]
        vmax = max(0.05, float(np.nanpercentile(occ, 99.5)))
        mo = ax.pcolormesh(x, yv, occ, cmap="viridis", vmin=0, vmax=vmax, shading="auto")
        decorate_map(ax, r, yv, ymax, ylabel=not cfg.COMMON_AXIS_LABELS)
        corner_label(ax, "Average")
        if cfg.COMMON_AXIS_LABELS:
            fig.supylabel("y (m)", fontsize=cfg.LABEL_SIZE, fontweight=cfg.LABEL_WEIGHT)
        ax.set_xlabel("x (m)")
        cb = fig.colorbar(mo, cax=fig.add_subplot(gs[n_snap + 1, 1]))
        cb.set_label("occupancy")
        if cfg.SHOW_FIGURE_TITLE:
            fig.text(0.075, 0.975, c["label"], ha="left", va="top", fontsize=cfg.SUPTITLE_SIZE, fontweight=cfg.SUPTITLE_WEIGHT)
        save(fig, f"eddies_{c['name']}.png", dpi=130)


def plot_occupancy_combined(results):
    """eddies_occupancy_Sx<Sx>.png: the occupancy maps of the cases in OCCUPANCY_LE, stacked, on one colour scale."""
    for sx in style.sx_values(results):
        sel = []
        for r in style.cases_with_sx(results, sx):
            if np.any(np.isclose(r["case"]["le"], cfg.OCCUPANCY_LE)):
                sel.append(r)
        if not sel:
            continue
        ymax = cfg.EDDY_YMAX_OVER_H * max(r["h"] for r in sel)        # the same height range for every panel
        occs = []
        for r in sel:
            jmax = int(np.searchsorted(r["y"], ymax)) + 1
            occs.append(np.where(r["plate"], np.nan, r["occ2d"])[:jmax])
        vmax = 0.05
        for occ in occs:
            vmax = max(vmax, float(np.nanpercentile(occ, 99.5)))
        fig = plt.figure(figsize=(17, 4.6 * len(sel) + 1.6))
        gs = fig.add_gridspec(len(sel), 2, width_ratios=[1, 0.022], hspace=0.22, wspace=0.025, left=0.075, right=0.915, top=0.95, bottom=0.10)
        mo = None
        for k in range(len(sel)):
            r, occ = sel[k], occs[k]
            last = (k == len(sel) - 1)
            ax = fig.add_subplot(gs[k, 0])
            yv = r["y"][:occ.shape[0]]
            mo = ax.pcolormesh(r["x"], yv, occ, cmap="viridis", vmin=0, vmax=vmax, shading="auto")
            decorate_map(ax, r, yv, ymax, show_x=last, ylabel=not cfg.COMMON_AXIS_LABELS)
            style.panel_title(ax, r["case"]["label"], loc="left", pad=8)
            if last:
                ax.set_xlabel("x (m)")
        if cfg.COMMON_AXIS_LABELS:
            fig.supylabel("y (m)", fontsize=cfg.LABEL_SIZE, fontweight=cfg.LABEL_WEIGHT)
        cb = fig.colorbar(mo, cax=fig.add_subplot(gs[:, 1]))
        cb.set_label("occupancy")
        sx_tag = f"{sx:g}".replace(".", "_")
        save(fig, f"eddies_occupancy_Sx{sx_tag}.png", dpi=130)
