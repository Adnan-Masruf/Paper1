"""csv files and printed tables of the decoupling analysis."""
import csv
import os

import numpy as np

import config as cfg
from core import cases

SUMMARY_KEYS = ["case", "sector", "Sx", "le", "lambda_p", "sigma_v_above", "sigma_v_at_h", "sigma_v_mid_gap", "sigma_v_gap_min",
                "y_gap_min", "decoupling_index_sigma", "uv_above", "uv_at_h", "uv_mid_gap", "stress_ratio_mid_over_h",
                "rho_v0_mid_gap", "rho_v_mid_gap", "near_ground_bump"]
PROFILE_NAMES = ["sigma_v", "sigma_u", "uv", "rho_v", "rho_v0"]


def summary_rows(results):
    """One row per case and sector (the sectors in SECTORS)."""
    rows = []
    for r in results:
        c = r["case"]
        for s in cfg.SECTORS:
            if s not in r["scal"]:
                continue
            row = {"case": c["label"], "sector": s, "Sx": c["Sx"], "le": c["le"], "lambda_p": cases.lambda_p(c["Sx"])}
            row.update(r["scal"][s])
            rows.append(row)
    return rows


def write_profile_csv(r):
    """sigma_v_profiles_<case>.csv: the profiles of the sectors in SECTORS."""
    case, y, profs = r["case"], r["y"], r["profs"]
    path = os.path.join(cfg.DECOUPLING_DIR, f"sigma_v_profiles_{case['name']}.csv")
    header = ["y", "y_over_h"]
    for s in cfg.SECTORS:
        for name in PROFILE_NAMES:
            header.append(f"{s}_{name}")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for i in range(len(y)):
            row = [y[i], y[i] / case["h"]]
            for s in cfg.SECTORS:
                for name in PROFILE_NAMES:
                    row.append(profs[s][name][i] if profs[s] else "")
            w.writerow(row)


def write_summary(rows):
    path = os.path.join(cfg.DECOUPLING_DIR, "sigma_v_decoupling_summary.csv")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=SUMMARY_KEYS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print("Saved:", path)


def print_summary(rows):
    for sector in cfg.SECTORS:
        sub = [r for r in rows if r["sector"] == sector]
        if not sub:
            continue
        print(f"\n--- sector: {sector} ---   sigma_v/u*: above ({cfg.Y_REF_OVER_H:g} h) | at h | mid-gap | min in gap;  "
              f"D = mid/above;  stress mid/at h;  rho_v mid-gap;  bump")
        print(f"{'case':<15}{'above':>7}{'at h':>7}{'mid':>7}{'min':>7}{'D':>7}{'tau ratio':>10}{'rho_v':>8}{'bump':>6}")
        for r in sub:
            print(f"{r['case']:<15}{r['sigma_v_above']:>7.2f}{r['sigma_v_at_h']:>7.2f}{r['sigma_v_mid_gap']:>7.2f}"
                  f"{r['sigma_v_gap_min']:>7.2f}{r['decoupling_index_sigma']:>7.2f}{r['stress_ratio_mid_over_h']:>10.2f}"
                  f"{r['rho_v_mid_gap']:>8.2f}{r['near_ground_bump']:>6d}")


def print_group_means(rows):
    """Mean of rho_v (mid-gap), D and the stress ratio over similar cases: same Sx averaged over le, same le averaged over Sx."""
    for sector in cfg.SECTORS:
        sub = [r for r in rows if r["sector"] == sector]
        if not sub:
            continue
        print(f"\n--- sector: {sector}: mean over similar cases ---   rho_v(mid-gap) | rho_v0 (zero lag) | "
              f"D = sigma_v mid-gap / above | stress mid/at h")
        for title, key in (("same Sx, averaged over le", "Sx"), ("same le, averaged over Sx", "le")):
            print(f"  {title}")
            for value in sorted(set(r[key] for r in sub)):
                group = [r for r in sub if np.isclose(r[key], value)]
                rho = np.nanmean([r["rho_v_mid_gap"] for r in group])
                rho0 = np.nanmean([r["rho_v0_mid_gap"] for r in group])
                d = np.nanmean([r["decoupling_index_sigma"] for r in group])
                tau = np.nanmean([r["stress_ratio_mid_over_h"] for r in group])
                print(f"    {key} = {value:<6g} (n = {len(group)})  rho_v {rho:>6.2f}   rho_v0 {rho0:>6.2f}   D {d:>5.2f}   tau {tau:>5.2f}")
