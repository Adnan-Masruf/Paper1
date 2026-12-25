"""Summary rows, csv files and printed tables of the penetration-depth analysis."""
import os

import numpy as np

import config as cfg
from core import cases
from core.data_io import fmt, write_csv
from core.statistics import value_at as ratio_at

SECTORS = ("all", "footprint", "between")


def classify(dp_over_h):
    """Density class from d_p / h."""
    if not np.isfinite(dp_over_h):
        return "n/a"
    if dp_over_h < cfg.DENSE_MAX:
        return "dense"
    if dp_over_h > cfg.SPARSE_MIN:
        return "sparse"
    return "intermediate"


def summary_row(r):
    """One row per case (column order = penetration_depth_summary.csv)."""
    c, h, le_lo, y = r["case"], r["h"], r["le_lo"], r["y"]
    dp_all = r["dp"][(cfg.H_THRESHOLD, "all")]
    sweep = []
    for H in cfg.H_SWEEP:
        sweep.append(r["dp"][(H, "all")])
    ratio = r["ratio"][(cfg.H_THRESHOLD, "all")]
    d0 = h - r["d_jackson"] if np.isfinite(r["d_jackson"]) else np.nan
    sig_fp = r["sigma_v"]["footprint"]
    sig_bw = r["sigma_v"]["between"]
    y_below = cfg.SIGMA_BELOW_OVER_LE * le_lo
    y_above = cfg.SIGMA_ABOVE_OVER_H * h

    row = {}
    row["case"] = c["label"]
    row["Sx"] = c["Sx"]
    row["le"] = c["le"]
    row["lambda_p"] = cases.lambda_p(c["Sx"])
    row["h"] = h
    row["le_prime"] = le_lo
    row["tau_tip"] = r["tau_tip"]
    row["energy_retained"] = r["retained"]
    row["dp_all"] = dp_all
    row["dp_all_Hmin"] = np.nanmin(sweep)
    row["dp_all_Hmax"] = np.nanmax(sweep)
    row["dp_over_h"] = dp_all / h
    row["dp_over_h_Hmin"] = np.nanmin(sweep) / h
    row["dp_over_h_Hmax"] = np.nanmax(sweep) / h
    row["dp_over_panel_layer"] = dp_all / (h - le_lo)
    row["reaches_floor"] = int(r["floor"][(cfg.H_THRESHOLD, "all")])
    row["class"] = classify(dp_all / h)
    row["dp_footprint"] = r["dp"][(cfg.H_THRESHOLD, "footprint")]
    row["dp_between"] = r["dp"][(cfg.H_THRESHOLD, "between")]
    row["Vr_ratio_at_le_prime"] = ratio_at(y, ratio, le_lo)
    row["Vr_ratio_at_0p5_le_prime"] = ratio_at(y, ratio, 0.5 * le_lo)
    row["Vr_ratio_at_0p28_le_prime"] = ratio_at(y, ratio, 0.28 * le_lo)
    row["gap_reached_by_eddies"] = int(ratio_at(y, ratio, 0.5 * le_lo) > cfg.VR_RATIO)
    row["d_jackson"] = r["d_jackson"]
    row["d0_jackson"] = d0
    row["d0_over_h"] = d0 / h if np.isfinite(d0) else np.nan
    row["dp_over_d0"] = dp_all / d0 if np.isfinite(d0) and d0 > 0 else np.nan
    row["sigma_ratio_footprint"] = ratio_at(y, sig_fp, y_below) / ratio_at(y, sig_fp, y_above)
    row["sigma_ratio_between"] = ratio_at(y, sig_bw, y_below) / ratio_at(y, sig_bw, y_above)
    row["eddies_per_snapshot"] = r["eddy_stats"]["n_per_snapshot"]
    row["eddy_median_area_cells"] = r["eddy_stats"]["median_area_cells"]
    row["eddy_depth_p90"] = r["eddy_stats"]["depth_p90_m"]
    row.update(robustness_columns(r))
    return row


def robustness_columns(r):
    """Threshold range, peak normalisation, window halves, H range, shares and all-column ratios, per sector."""
    y, le_lo = r["y"], r["le_lo"]
    out = {"dy": r["dy"]}
    for s in SECTORS:
        dp = r["dp"][(cfg.H_THRESHOLD, s)]
        at_thr = []
        floor_hit = False
        for thr in cfg.VR_SWEEP:
            at_thr.append(r["dp_thr"][(s, thr)])
            floor_hit = floor_hit or r["floor_thr"][(s, thr)]
        out[f"dp_{s}_thr_lo"] = float(np.nanmin(at_thr))
        out[f"dp_{s}_thr_hi"] = float(np.nanmax(at_thr))
        out[f"dp_{s}_fragile"] = int(floor_hit or (np.nanmax(at_thr) - np.nanmin(at_thr)) > 0.5 * dp)
        out[f"dp_{s}_peak"] = r["dp_peak"][s]
        at_H = []
        for H in cfg.H_SWEEP:
            at_H.append(r["dp"][(H, s)])
        out[f"dp_{s}_Hmin"] = float(np.nanmin(at_H))
        out[f"dp_{s}_Hmax"] = float(np.nanmax(at_H))
        if cfg.SPLIT_WINDOW:
            w1 = r["dp_half"][(0, s)]
            w2 = r["dp_half"][(1, s)]
            out[f"dp_{s}_W1"] = w1
            out[f"dp_{s}_W2"] = w2
            out[f"dp_{s}_Whalf"] = 0.5 * abs(w1 - w2)
    for s in ("footprint", "between"):
        out[f"col_frac_{s}"] = r["col_frac"][s]
        out[f"share_{s}_tip"] = ratio_at(y, r["share"][s], r["h"])
        out[f"share_{s}_at_le_prime"] = ratio_at(y, r["share"][s], le_lo)
        out[f"share_{s}_at_0p5_le_prime"] = ratio_at(y, r["share"][s], 0.5 * le_lo)
        out[f"Vr_{s}_allnorm_at_le_prime"] = ratio_at(y, r["ratio_allnorm"][s], le_lo)
        out[f"Vr_{s}_allnorm_at_0p5_le_prime"] = ratio_at(y, r["ratio_allnorm"][s], 0.5 * le_lo)
    return out


def write_summary_csv(rows):
    path = os.path.join(cfg.PENETRATION_DIR, "penetration_depth_summary.csv")
    header = list(rows[0].keys())
    lines = []
    for row in rows:
        lines.append([fmt(v) for v in row.values()])
    write_csv(path, header, lines)
    print("Saved:", path)


def write_profile_csvs(results):
    """penetration_profiles_<case>.csv: V_r, V_r/V_r,tip per sector, sigma_v, all-column normalisation and shares."""
    header = ["y", "y_over_h"]
    for s in SECTORS:
        header += [f"Vr_{s}", f"Vr_over_Vr_tip_{s}"]
    header += ["sigma_v_over_ustar_footprint", "sigma_v_over_ustar_between", "Vr_footprint_over_Vr_tip_all",
               "Vr_between_over_Vr_tip_all", "share_footprint", "share_between"]
    for r in results:
        lines = []
        for i in range(len(r["y"])):
            vals = [r["y"][i], r["y"][i] / r["h"]]
            for s in SECTORS:
                vals.append(r["vr"][(cfg.H_THRESHOLD, s)][i])
                vals.append(r["ratio"][(cfg.H_THRESHOLD, s)][i])
            vals += [r["sigma_v"]["footprint"][i], r["sigma_v"]["between"][i],
                     r["ratio_allnorm"]["footprint"][i], r["ratio_allnorm"]["between"][i],
                     r["share"]["footprint"][i], r["share"]["between"][i]]
            lines.append([f"{v:.5g}" for v in vals])
        write_csv(os.path.join(cfg.PENETRATION_DIR, f"penetration_profiles_{r['case']['name']}.csv"), header, lines)


def write_robustness_csv(rows):
    """penetration_sector_robustness.csv: one line per case and sector."""
    names = ["", "_thr_lo", "_thr_hi", "_fragile", "_peak", "_Hmin", "_Hmax", "_W1", "_W2", "_Whalf"]
    header = ["case", "Sx", "le", "sector", "dy"]
    for n in names:
        header.append("dp" + n)
    header += ["col_frac", "share_tip", "share_at_le_prime", "share_at_0p5_le_prime"]
    lines = []
    for r in rows:
        for s in SECTORS:
            vals = [r["case"], r["Sx"], r["le"], s, r["dy"]]
            for n in names:
                vals.append(r.get(f"dp_{s}{n}", np.nan))
            vals.append(r.get(f"col_frac_{s}", 1.0))
            vals.append(r.get(f"share_{s}_tip", np.nan))
            vals.append(r.get(f"share_{s}_at_le_prime", np.nan))
            vals.append(r.get(f"share_{s}_at_0p5_le_prime", np.nan))
            lines.append([fmt(v) for v in vals])
    write_csv(os.path.join(cfg.PENETRATION_DIR, "penetration_sector_robustness.csv"), header, lines)


def print_table(rows):
    sweep = ", ".join(f"{H:g}" for H in cfg.H_SWEEP)
    print(f"\nPenetration depth (H = {cfg.H_THRESHOLD:g}; range over H = {sweep})")
    print(f"{'case':<14}{'d_p [m]':>8}{'range':>13}{'d_p/h':>7}{'class':>14}{'Vr/Vtip @0.5le':>16}{'d0 [m]':>8}{'dp/d0':>7}"
          f"{'sig fp':>8}{'sig bw':>8}")
    for r in rows:
        print(f"{r['case']:<14}{r['dp_all']:>8.2f}{r['dp_all_Hmin']:>7.2f}-{r['dp_all_Hmax']:<5.2f}{r['dp_over_h']:>7.2f}{r['class']:>14}"
              f"{r['Vr_ratio_at_0p5_le_prime']:>16.2f}{r['d0_jackson']:>8.2f}{r['dp_over_d0']:>7.2f}"
              f"{r['sigma_ratio_footprint']:>8.2f}{r['sigma_ratio_between']:>8.2f}")


def print_sector_table(rows):
    print(f"\nd_p by sector [m]: value (threshold range {min(cfg.VR_SWEEP):g}-{max(cfg.VR_SWEEP):g} | W1, W2 | peak-normalised);  "
          f"! = fragile")
    print(f"{'case':<14}{'all':>36}{'footprint':>36}{'between':>36}")
    for r in rows:
        line = f"{r['case']:<14}"
        for s in SECTORS:
            dp = r["dp_all"] if s == "all" else r[f"dp_{s}"]
            halves = f"{r[f'dp_{s}_W1']:.2f},{r[f'dp_{s}_W2']:.2f}" if cfg.SPLIT_WINDOW else "-"
            flag = "!" if r[f"dp_{s}_fragile"] else " "
            cell = f"{dp:.2f} ({r[f'dp_{s}_thr_lo']:.2f}-{r[f'dp_{s}_thr_hi']:.2f} | {halves} | {r[f'dp_{s}_peak']:.2f}){flag}"
            line += f"{cell:>36}"
        print(line)
    print(f"\nshare of the interfacial-eddy volume carried by the footprint columns (column fraction "
          f"{rows[0]['col_frac_footprint']:.2f}) at tip / le' / 0.5 le':")
    for r in rows:
        print(f"{r['case']:<14}{r['share_footprint_tip']:>8.2f}{r['share_footprint_at_le_prime']:>8.2f}"
              f"{r['share_footprint_at_0p5_le_prime']:>8.2f}")
