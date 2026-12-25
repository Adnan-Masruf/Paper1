"""
Turbulence-penetration depth d_p of the PV array, after Chen & Garcia-Mayoral (J. Fluid Mech. 2026, vol. 1033, A27)
(was turbulence_penetration_depth.py).

Procedure (paper -> here):
1. Remove the element-coherent flow: u', v' = deviations from the window mean, plate cells set to 0, FFT along x.
   A pitch harmonic k = n * (L/Sx) is removed only if it is a real spike (power >= SPIKE_RATIO times its two neighbours),
   strongest first, while at least FILTER_ENERGY_KEEP of the energy is kept.
2. Strong shear eddies: |u'v'| > H * tau_tip, tau_tip = total stress at y = h, -(<u'v'> + <u~v~>) from the time-averaged
   field of the window (TAU_TIP_SOURCE = "measured", the paper), or TAU_TIP_FACTOR * u*^2 * (1 - h/H_domain) ("imposed");
   4-neighbour connectivity per snapshot, periodic in x; plate cells are never part of an eddy.  H is swept over H_SWEEP.
3. Interfacial eddies: the connected structures that cross the tip plane y = h.
4. V_r(y): fraction of the x-length occupied by interfacial eddies at each height, averaged over the snapshots
   (all columns, footprint and between sectors); running mean over SMOOTH_ROWS rows.
5. d_p = depth below the tips where V_r / V_r,tip first falls to VR_RATIO (V_r,tip = mean of the two rows around y = h).
   If it never does, d_p = h (the eddies reach the floor).
6. Class from d_p/h: dense < DENSE_MAX, sparse > SPARSE_MIN, intermediate between.

Added for the elevated arrays: V_r/V_r,tip at le', 0.28 le', 0.5 le'; d_p against d0 = h - d_Jackson;
sigma_v(0.28 le') / sigma_v(1.24 h) after Jocher et al. 2018.
Robustness: d_p at the VR_SWEEP thresholds, peak-normalised d_p, d_p from the two halves of the window,
sector V_r over the all-column V_r,tip, and the share of the eddy volume carried by each sector.

Cautions: one x-y plane and 300 s is a small sample; read d_p to about +-1 cell and +-0.1 h at best.
"""
import os

import numpy as np
from scipy import ndimage

import config as cfg
from core import avg_file, cases, data_io, panels, statistics
from plotting import penetration_plots
from reports import penetration_tables

SECTORS = ("all", "footprint", "between")
CROSS = [[0, 1, 0], [1, 1, 1], [0, 1, 0]]          # 4-neighbour connectivity


# =============================================================================
# BUILDING BLOCKS
# =============================================================================
def design_x_filter(ds, start, y, x, case, mean_u, mean_v, plate):
    """Gain on the rfft modes along x: 0 at the element-pitch harmonics that are real spectral spikes, 1 elsewhere."""
    nx = len(x)
    dx = float(np.median(np.diff(x)))
    n_modes = nx // 2 + 1
    gain = np.ones(n_modes)
    pitches = nx * dx / case["Sx"]                   # number of pitches in the periodic length
    pitch_mode = int(round(pitches))
    if pitch_mode < 1:
        return gain
    if abs(pitches - pitch_mode) > 0.1:
        print(f"    NOTE: the periodic length holds {pitches:.2f} pitches, not a whole number; "
              f"the pitch harmonics are only approximately mode-aligned.")

    # power spectrum along x of the first chunk, in the layer le' to 1.5 h
    t1 = min(cfg.N_STEPS, cfg.TIME_CHUNK)
    u = data_io.read_block(ds, "u", start, 0, t1)
    v = data_io.read_block(ds, "v", start, 0, t1)
    fluid = statistics.fluid_mask(u, v) & ~plate[None]
    rows = (y >= cases.lower_panel_edge(case)) & (y <= 1.5 * case["h"])
    u_prime = np.where(fluid, u - mean_u, 0.0)[:, rows, :]
    v_prime = np.where(fluid, v - mean_v, 0.0)[:, rows, :]
    power = np.abs(np.fft.rfft(u_prime, axis=2)) ** 2 + np.abs(np.fft.rfft(v_prime, axis=2)) ** 2
    power = power.mean(axis=(0, 1))
    total = power[1:].sum()

    # candidate spikes at the pitch harmonics
    candidates = []
    for n in range(1, n_modes):
        k0 = n * pitch_mode
        if k0 >= n_modes - 1:
            break
        neighbours = 0.5 * (power[k0 - 1] + power[k0 + 1])
        if neighbours > 0 and power[k0] / neighbours >= cfg.SPIKE_RATIO and power[k0] / total >= cfg.MIN_SPIKE_ENERGY:
            candidates.append((power[k0] / neighbours, k0))
    candidates.sort(reverse=True)                    # strongest spike first

    removed = []
    skipped = []
    lost = 0.0
    for ratio, k0 in candidates:
        if lost + power[k0] / total <= 1.0 - cfg.FILTER_ENERGY_KEEP:
            gain[k0] = 0.0
            lost += power[k0] / total
            removed.append(k0)
        else:
            skipped.append((k0, power[k0] / total))
    spikes = sorted(k for _, k in candidates)
    print(f"    x filter: pitch = mode {pitch_mode}; spikes at modes {spikes or 'none'}; removed {sorted(removed) or 'none'} "
          f"({100 * lost:.1f} % of the energy in the layer le' to 1.5 h)")
    for k0, frac in skipped:
        print(f"    NOTE: the spike at mode {k0} holds {100 * frac:.1f} % of the energy, more than the "
              f"{100 * (1 - cfg.FILTER_ENERGY_KEEP):.0f} % budget, so it was NOT removed "
              f"(lower FILTER_ENERGY_KEEP if you are sure it is element-coherent).")
    return gain


def imposed_tip_stress(case, y):
    """tau_tip = TAU_TIP_FACTOR * u*^2 * (1 - h / H_domain), H_domain = top of the grid  (TAU_TIP_SOURCE = "imposed")."""
    dy = float(np.median(np.diff(y)))
    h_domain = y[-1] + 0.5 * dy
    return cfg.TAU_TIP_FACTOR * cases.imposed_ustar(case) ** 2 * (1.0 - case["h"] / h_domain)


def measured_tip_stress(ds, start, y, case, mean_u, mean_v, plate):
    """Total shear stress at the tip plane from the time-averaged field of the XY_prime window  (TAU_TIP_SOURCE = "window"):
        tau_tip = -( <u'v'> + <u~ v~> )  at y = h
    <u'v'>   Reynolds stress: time mean of u'v' at each cell (u' = u - time mean U), then averaged over the fluid cells in x
    <u~ v~>  dispersive stress: u~ = U - <U>_x (time mean minus its x-average over the fluid cells), same for v;
             u~ v~ averaged over the fluid cells in x
    Both are taken on the two rows around y = h and interpolated linearly to y = h.
    Returns (tau_tip, reynolds part, dispersive part), the parts already with the minus sign."""
    lower, upper, weight = statistics.interp_rows(y, case["h"])
    rows = [lower, upper]
    u = data_io.read_rows(ds, "u", start, rows)
    v = data_io.read_rows(ds, "v", start, rows)
    fluid = statistics.fluid_mask(u, v) & ~plate[rows][None]
    reynolds = []
    dispersive = []
    for k in range(2):
        j = rows[k]
        uu = np.where(fluid[:, k, :], u[:, k, :] - mean_u[j], 0.0)
        vv = np.where(fluid[:, k, :], v[:, k, :] - mean_v[j], 0.0)
        count = fluid[:, k, :].sum(axis=0)                       # snapshots per column
        ok = count > 0                                           # fluid columns of this row
        uv_cell = (uu * vv).sum(axis=0)[ok] / count[ok]          # time-mean u'v' at each fluid cell
        reynolds.append(-float(np.mean(uv_cell)))
        u_t = mean_u[j][ok] - np.mean(mean_u[j][ok])             # u~ = U - <U>_x
        v_t = mean_v[j][ok] - np.mean(mean_v[j][ok])
        dispersive.append(-float(np.mean(u_t * v_t)))
    rey = (1.0 - weight) * reynolds[0] + weight * reynolds[1]
    dis = (1.0 - weight) * dispersive[0] + weight * dispersive[1]
    return rey + dis, rey, dis


def avg_file_tip_stress(case, x_xy):
    """Total shear stress at the tip plane from the 3-D time-averaged file  (TAU_TIP_SOURCE = "avg_file"):
        tau_tip = -( <u'v'> + <u~ v~> )  at y = h,  averaged over the air cells of the x-z plane
    <u'v'>   Reynolds stress uv (minus u * v if the file holds the raw mean <uv>, see AVG_UV_KIND)
    <u~ v~>  dispersive stress: u~ = u - (x-z average of u over the air cells), same for v
    Air cells: rho >= RHO_THRESHOLD (core/avg_file.py).  Both terms on the two y rows around h, interpolated to y = h.
    Returns (tau_tip, reynolds part, dispersive part), or None if the file cannot be read."""
    if not avg_file.exists(case):
        print(f"    time-averaged file: {avg_file.path(case)} not found.")
        return None
    x_avg, y_avg = avg_file.coordinates(case, x_xy)
    lower, upper, weight = statistics.interp_rows(y_avg, case["h"])
    data = avg_file.read_rows(case, ("u", "v", "uv", "uu"), [lower, upper])

    # is uv the covariance u'v' or the raw mean <uv>?  Test on uu: the raw mean <uu> = U^2 + u'u' >= U^2
    kind = cfg.AVG_UV_KIND
    if kind == "auto":
        kind = "covariance"
        U = data["u"]
        big = np.isfinite(U) & (np.abs(U) > 1.0)                 # cells with a clear mean flow
        if np.any(big) and np.nanmedian(data["uu"][big] / U[big] ** 2) > 0.9:
            kind = "raw"
        if kind == "raw":
            print("    uv in the time-averaged file is the raw mean <uv>: U V is subtracted (AVG_UV_KIND = auto)")
        else:
            print("    uv in the time-averaged file is the covariance u'v' (AVG_UV_KIND = auto)")

    reynolds = []
    dispersive = []
    for k in range(2):
        U = data["u"][:, k, :]                                   # (x, z) at this height
        V = data["v"][:, k, :]
        UV = data["uv"][:, k, :]
        if kind == "raw":
            UV = UV - U * V
        air = np.isfinite(U) & np.isfinite(V) & np.isfinite(UV)
        reynolds.append(-float(np.mean(UV[air])))
        u_t = U[air] - np.mean(U[air])
        v_t = V[air] - np.mean(V[air])
        dispersive.append(-float(np.mean(u_t * v_t)))
    print(f"    time-averaged file rows y = {y_avg[lower]:.2f}, {y_avg[upper]:.2f} m around h = {case['h']:g} m")
    rey = (1.0 - weight) * reynolds[0] + weight * reynolds[1]
    dis = (1.0 - weight) * dispersive[0] + weight * dispersive[1]
    return rey + dis, rey, dis


def tip_stress(ds, start, y, case, mean_u, mean_v, plate):
    """tau_tip used in |u'v'| > H tau_tip, from TAU_TIP_SOURCE ("avg_file", "window" or "imposed").
    Prints the parts and the imposed value for comparison."""
    imposed = imposed_tip_stress(case, y)
    source = cfg.TAU_TIP_SOURCE
    if source == "imposed":
        print(f"    tau_tip (imposed u*^2 (1 - h/H)) = {imposed:.4f} m2/s2")
        return imposed
    result = None
    if source == "avg_file":
        x_xy = data_io.coordinates(ds)[1]
        result = avg_file_tip_stress(case, x_xy)
        if result is None:
            print("    WARNING: tau_tip could not be read from the time-averaged file; the XY_prime window is used instead.")
            source = "window"
    if source == "window":
        result = measured_tip_stress(ds, start, y, case, mean_u, mean_v, plate)
    tau, rey, dis = result
    print(f"    tau_tip ({source}, at y = h) = {tau:.4f} m2/s2  = Reynolds {rey:.4f} + dispersive {dis:.4f};  "
          f"imposed u*^2 (1 - h/H) = {imposed:.4f}  (ratio {tau / imposed:.2f})")
    if not np.isfinite(tau) or tau <= 0.0:
        print("    WARNING: the measured tau_tip is not positive; the imposed value is used instead.")
        return imposed
    return tau


def periodic_label(mask):
    """4-neighbour connected regions of a 2-D mask (rows = y, columns = x), periodic in x.
    Regions that touch across the x boundary are merged (the larger label is renamed to the smaller one)."""
    lab, n = ndimage.label(mask, structure=CROSS)
    if n == 0:
        return lab, 0
    while True:
        left = lab[:, 0]
        right = lab[:, -1]
        touching = (left > 0) & (right > 0) & (left != right)
        if not np.any(touching):
            break
        i = np.flatnonzero(touching)[0]
        a, b = left[i], right[i]
        lab[lab == max(a, b)] = min(a, b)
    return lab, n


def labels_crossing_tip(lab, i_lo, i_hi):
    """Labels present on both rows that bracket the tip plane y = h."""
    crossing = np.intersect1d(lab[i_lo], lab[i_hi])
    return crossing[crossing > 0]


def smooth(a, rows):
    """Running mean over `rows` rows (edges padded with the end values)."""
    if rows <= 1:
        return a
    pad = rows // 2
    padded = np.pad(a, pad, mode="edge")
    return np.convolve(padded, np.ones(rows) / rows, mode="valid")


def tip_value(vr_smooth, i_lo):
    """V_r,tip = mean of the two rows that bracket y = h."""
    return 0.5 * (vr_smooth[i_lo] + vr_smooth[min(i_lo + 1, len(vr_smooth) - 1)])


def penetration_depth(y, vr, h, i_lo, thr=None, ref="tip"):
    """d_p from V_r(y): first height below the tip where V_r / V_ref <= thr (default VR_RATIO).
    V_ref = V_r,tip (ref = 'tip', the paper) or the maximum of V_r at and above the tip rows (ref = 'peak').
    Returns (d_p, V_r / V_ref, reaches_floor)."""
    if thr is None:
        thr = cfg.VR_RATIO
    vr_smooth = smooth(vr, cfg.SMOOTH_ROWS)
    if ref == "peak":
        vr_ref = float(np.nanmax(vr_smooth[i_lo:]))
    else:
        vr_ref = tip_value(vr_smooth, i_lo)
    if not np.isfinite(vr_ref) or vr_ref <= 0:
        return np.nan, np.full_like(vr_smooth, np.nan), False
    ratio = vr_smooth / vr_ref
    for i in range(i_lo, -1, -1):                              # walk down from the tip
        if ratio[i] <= thr:
            if i == i_lo:
                y_cross = y[i]
            else:                                              # linear interpolation between rows i and i+1
                f = (thr - ratio[i]) / (ratio[i + 1] - ratio[i])
                y_cross = y[i] + f * (y[i + 1] - y[i])
            return float(h - y_cross), ratio, False
    return float(h - y[0]), ratio, True


# =============================================================================
# ONE CASE
# =============================================================================
def count_interfacial_eddies(ds, start, y, case, mean_u, mean_v, plate, sector_cols, gain, tau_tip, i_lo, make_maps):
    """Loop over the window: per snapshot and H, label the strong eddies and count the cells of the interfacial ones per row."""
    ny = len(y)
    nx = plate.shape[1]
    nt = cfg.N_STEPS
    i_hi = min(i_lo + 1, ny - 1)
    n_half = nt // 2                                           # W1 = snapshots < n_half, W2 = the rest
    h = case["h"]

    occ = {}                                                   # occ[H][sector][row] = interfacial-eddy cells
    for H in cfg.H_SWEEP:
        occ[H] = {}
        for s in SECTORS:
            occ[H][s] = np.zeros(ny)
    occ_half = [{}, {}]
    sum_vv = {}
    cnt_vv = {}
    for s in SECTORS:
        occ_half[0][s] = np.zeros(ny)
        occ_half[1][s] = np.zeros(ny)
        sum_vv[s] = np.zeros(ny)
        cnt_vv[s] = np.zeros(ny)
    e_raw = 0.0
    e_flt = 0.0
    n_eddy = []
    areas = []
    depths = []
    occ2d = np.zeros((ny, nx), np.float32)                     # how often each cell lies in an interfacial eddy
    yy = np.repeat(y[:, None], nx, axis=1)
    snaps = {}
    snap_idx = set()
    if make_maps:
        for value in np.linspace(0, nt - 1, cfg.N_EDDY_SNAPSHOTS + 2)[1:-1]:
            snap_idx.add(int(round(value)))

    for t0 in range(0, nt, cfg.TIME_CHUNK):
        t1 = min(nt, t0 + cfg.TIME_CHUNK)
        u = data_io.read_block(ds, "u", start, t0, t1)
        v = data_io.read_block(ds, "v", start, t0, t1)
        fluid = statistics.fluid_mask(u, v) & ~plate[None]
        u_prime = np.where(fluid, u - mean_u, 0.0).astype(np.float32)
        v_prime = np.where(fluid, v - mean_v, 0.0).astype(np.float32)

        # sigma_v (unfiltered) per sector
        for s in SECTORS:
            cols = sector_cols[s]
            sum_vv[s] += (v_prime[:, :, cols] ** 2).sum(axis=(0, 2), dtype=np.float64)
            cnt_vv[s] += fluid[:, :, cols].sum(axis=(0, 2))

        # step 1: x filter
        if gain is not None:
            u_f = np.fft.irfft(np.fft.rfft(u_prime, axis=2) * gain, n=nx, axis=2) * fluid
            v_f = np.fft.irfft(np.fft.rfft(v_prime, axis=2) * gain, n=nx, axis=2) * fluid
        else:
            u_f = u_prime
            v_f = v_prime
        e_raw += float((u_prime.astype(np.float64) ** 2 + v_prime.astype(np.float64) ** 2).sum())
        e_flt += float((u_f.astype(np.float64) ** 2 + v_f.astype(np.float64) ** 2).sum())
        abs_uv = np.abs(u_f * v_f)

        # steps 2-4
        for H in cfg.H_SWEEP:
            main_H = (H == cfg.H_THRESHOLD)
            strong = (abs_uv > H * tau_tip) & fluid
            for t in range(strong.shape[0]):
                it = t0 + t                                        # snapshot index in the window
                lab, n = periodic_label(strong[t])
                if n > 0:
                    crossing = labels_crossing_tip(lab, i_lo, i_hi)
                else:
                    crossing = np.array([], int)
                if make_maps and main_H and it in snap_idx:
                    stress = (-(u_f[t] * v_f[t]) / tau_tip).astype(np.float32)
                    snaps[it] = {"stress": stress, "strong": strong[t].copy(), "inter": np.isin(lab, crossing), "idx": it}
                if n == 0:
                    continue
                if crossing.size == 0:
                    if main_H:
                        n_eddy.append(0)
                    continue
                inter = np.isin(lab, crossing)                     # cells of the interfacial eddies
                if make_maps and main_H:
                    occ2d += inter
                for s in SECTORS:
                    cells_per_row = inter[:, sector_cols[s]].sum(axis=1)
                    occ[H][s] += cells_per_row
                    if main_H:
                        half = 0 if it < n_half else 1
                        occ_half[half][s] += cells_per_row
                if main_H:
                    n_eddy.append(int(crossing.size))
                    sizes = np.bincount(lab.ravel(), minlength=lab.max() + 1)
                    areas.extend(sizes[crossing].tolist())
                    lowest = np.asarray(ndimage.minimum(yy, lab, index=crossing))
                    depths.extend((h - lowest).tolist())

    snap_list = []
    for k in sorted(snaps):
        snap_list.append(snaps[k])
    return {"occ": occ, "occ_half": occ_half, "sum_vv": sum_vv, "cnt_vv": cnt_vv, "e_raw": e_raw, "e_flt": e_flt,
            "n_eddy": n_eddy, "areas": areas, "depths": depths, "occ2d": occ2d / nt, "snaps": snap_list, "n_half": n_half}


def analyse_case(case, jackson, make_maps=True):
    ds = data_io.open_case(case)
    y, x = data_io.coordinates(ds)
    ny, nx = len(y), len(x)
    dy = float(np.median(np.diff(y)))
    start = data_io.select_window(data_io.n_valid_snapshots(ds))
    h = case["h"]
    le_lo = cases.lower_panel_edge(case)
    ustar = cases.imposed_ustar(case)
    i_lo = int(np.searchsorted(y, h, side="right") - 1)         # last row with y <= h; the next row is the first above the tip
    print(f"  {case['label']}:  h = {h:g} m, u*^2 = {ustar ** 2:.4f}, tip rows y = {y[i_lo]:.2f}, {y[min(i_lo + 1, ny - 1)]:.2f}")

    mean_u, mean_v, solid = statistics.window_mean_and_solid(ds, start)
    sector_cols, plate = panels.sectors(y, x, solid, case)
    tau_tip = tip_stress(ds, start, y, case, mean_u, mean_v, plate)
    gain = None
    if cfg.FILTER:
        gain = design_x_filter(ds, start, y, x, case, mean_u, mean_v, plate)
    counts = count_interfacial_eddies(ds, start, y, case, mean_u, mean_v, plate, sector_cols, gain, tau_tip, i_lo, make_maps)
    ds.close()

    retained = counts["e_flt"] / counts["e_raw"] if counts["e_raw"] > 0 else np.nan
    n_eddy = counts["n_eddy"]
    print(f"    x-filter {'on' if cfg.FILTER else 'off'}: energy retained over the whole plane {retained:.3f} (paper: 0.97);  "
          f"interfacial eddies per snapshot at H = {cfg.H_THRESHOLD:g}: {np.mean(n_eddy) if n_eddy else 0:.2f}")

    res = {"case": case, "y": y, "x": x, "h": h, "le_lo": le_lo, "tau_tip": tau_tip, "retained": retained, "i_lo": i_lo, "dy": dy,
           "plate": plate, "footprint_cols": sector_cols["footprint"], "snaps": counts["snaps"], "occ2d": counts["occ2d"]}
    n_cols = {}
    for s in SECTORS:
        n_cols[s] = int(sector_cols[s].sum())
    res["n_cols"] = n_cols

    # step 5: V_r and d_p for every H and sector
    res["vr"], res["ratio"], res["dp"], res["floor"] = {}, {}, {}, {}
    for H in cfg.H_SWEEP:
        for s in SECTORS:
            vr = counts["occ"][H][s] / (cfg.N_STEPS * max(1, n_cols[s]))
            dp, ratio, floor = penetration_depth(y, vr, h, i_lo)
            res["vr"][(H, s)] = vr
            res["ratio"][(H, s)] = ratio
            res["dp"][(H, s)] = dp
            res["floor"][(H, s)] = floor

    # robustness: threshold sweep, peak normalisation, window halves, all-column normalisation, shares
    thresholds = sorted(set(cfg.VR_SWEEP) | {cfg.VR_RATIO})
    n_all = max(1, n_cols["all"])
    vr_smooth = {}
    for s in SECTORS:
        vr_smooth[s] = smooth(res["vr"][(cfg.H_THRESHOLD, s)], cfg.SMOOTH_ROWS)
    tip_all = tip_value(vr_smooth["all"], i_lo)
    res["dp_thr"], res["floor_thr"], res["dp_peak"], res["dp_half"] = {}, {}, {}, {}
    res["ratio_allnorm"], res["share"], res["col_frac"] = {}, {}, {}
    half_lengths = (counts["n_half"], cfg.N_STEPS - counts["n_half"])
    for s in SECTORS:
        vr_main = res["vr"][(cfg.H_THRESHOLD, s)]
        for thr in thresholds:
            d, _, floor = penetration_depth(y, vr_main, h, i_lo, thr=thr)
            res["dp_thr"][(s, thr)] = d
            res["floor_thr"][(s, thr)] = floor
        res["dp_peak"][s] = penetration_depth(y, vr_main, h, i_lo, ref="peak")[0]
        if cfg.SPLIT_WINDOW:
            for k in range(2):
                vr_half = counts["occ_half"][k][s] / (max(1, half_lengths[k]) * max(1, n_cols[s]))
                res["dp_half"][(k, s)] = penetration_depth(y, vr_half, h, i_lo)[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            if tip_all > 0:
                res["ratio_allnorm"][s] = vr_smooth[s] / tip_all
            else:
                res["ratio_allnorm"][s] = np.full(ny, np.nan)
            res["share"][s] = (n_cols[s] * vr_smooth[s]) / (n_all * vr_smooth["all"])
        res["col_frac"][s] = n_cols[s] / n_all

    res["sigma_v"] = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        for s in SECTORS:
            res["sigma_v"][s] = np.sqrt(counts["sum_vv"][s] / counts["cnt_vv"][s]) / ustar

    areas, depths = counts["areas"], counts["depths"]
    res["eddy_stats"] = {"n_per_snapshot": float(np.mean(n_eddy)) if n_eddy else 0.0,
                         "median_area_cells": float(np.median(areas)) if areas else np.nan,
                         "depth_p90_m": float(np.percentile(depths, 90)) if depths else np.nan}
    res["d_jackson"] = jackson.get((round(case["Sx"], 2), round(case["le"], 2)), np.nan)
    return res


# =============================================================================
# RUN
# =============================================================================
def compute_rows(case_list, make_maps=False):
    """Summary rows only (used by the d_p / l_p plot when the penetration analysis is not run in the same call)."""
    jackson = data_io.read_jackson_d(cfg.D_CSV)
    rows = []
    for case in cases.available_cases(case_list):
        rows.append(penetration_tables.summary_row(analyse_case(case, jackson, make_maps)))
    return rows


def run(case_list):
    """Full penetration-depth analysis: tables, csv files and figures in PENETRATION_DIR.
    Returns the summary rows and the per-case results (the H-sensitivity analysis reuses them)."""
    os.makedirs(cfg.PENETRATION_DIR, exist_ok=True)
    jackson = data_io.read_jackson_d(cfg.D_CSV)
    if cfg.D_CSV and not jackson:
        print(f"NOTE: no Jackson d read from {cfg.D_CSV}; d_p / d0 will be empty.")
    results = []
    for case in cases.available_cases(case_list):
        results.append(analyse_case(case, jackson, make_maps=cfg.EDDY_PLOTS))
    if not results:
        raise RuntimeError("No case was processed.")

    rows = []
    for r in results:
        rows.append(penetration_tables.summary_row(r))
    penetration_tables.print_table(rows)
    penetration_tables.print_sector_table(rows)
    penetration_tables.write_summary_csv(rows)
    penetration_tables.write_profile_csvs(results)
    penetration_tables.write_robustness_csv(rows)

    penetration_plots.plot_profiles(results, "all", "penetration_Vr_profiles.png")
    penetration_plots.plot_sectors(results, norm="own")
    penetration_plots.plot_sectors(results, norm="all")
    penetration_plots.plot_summary(rows)
    penetration_plots.plot_sector_depths(rows)
    if cfg.EDDY_PLOTS:
        penetration_plots.plot_eddy_maps(results)
        if cfg.OCCUPANCY_COMBINED:
            penetration_plots.plot_occupancy_combined(results)
    return rows, results
