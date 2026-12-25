"""
Canopy decoupling from the vertical profiles of sigma_v, the Reynolds stress and the vertical coherence rho_v
(was sigma_v_decoupling_profiles.py).

y is vertical, so the vertical velocity is v (the stress is -u'v'); what the decoupling criteria call sigma_w is sigma_v here.

Per case, over the N_STEPS window, with fluctuations about the window mean at each (x, y) cell:
  sigma_v(y)/u*, sigma_u(y)/u*   rms of the fluctuations, averaged (as variances) over the fluid cells of an x-sector
  -<u'v'>(y)/u*^2                Reynolds shear stress
  rho_v(y)                       correlation of v'(y, x, t) with v'(y_ref, x, t) at the same x, y_ref = Y_REF_OVER_H * h;
                                 'rho_v' = lag with the largest |rho| within +-LAG_MAX_S, 'rho_v0' = zero lag.
                                 rho_v ~ 0 in the gap: the gap turbulence is not driven from above.

Criteria (forest-canopy rules of thumb, a guide only):
  coupled     sigma_v/u* decays smoothly into the layer, rho_v clearly positive
  decoupled   sigma_v/u* drops to a plateau well below ~0.2 (above the array ~1.25), small stress, rho_v ~ 0
  jet         a near-ground sigma_v bump (> BUMP_RATIO times the gap minimum) under a quiet zone

Sampling: 300 s is about 1.7 large-eddy turnovers; case-to-case differences of 10-20 % are not significant.
"""
import os

import numpy as np

import config as cfg
from core import cases, data_io, panels, statistics
from plotting import decoupling_plots
from reports import decoupling_tables

def analyse_case(case):
    """Profiles (per sector) and summary numbers of one case."""
    ds = data_io.open_case(case)
    y, x = data_io.coordinates(ds)
    start = data_io.select_window(data_io.n_valid_snapshots(ds))
    dt = data_io.time_step(ds, start)

    mean_u, mean_v, solid = statistics.window_mean_and_solid(ds, start)
    v_ref_prime, sd_ref = statistics.reference_series(ds, start, y, cfg.Y_REF_OVER_H * case["h"])
    lags = statistics.lag_steps(dt)
    var_u, var_v, cov_uv, corr = statistics.second_moments_and_correlation(ds, start, mean_u, mean_v, v_ref_prime, sd_ref, lags)
    ds.close()

    print(f"  {case['label']}:")
    sector_cols, plate = panels.sectors(y, x, solid, case)
    remove = solid | plate                                    # solid and plate cells are left out of every statistic
    var_u[remove] = np.nan
    var_v[remove] = np.nan
    cov_uv[remove] = np.nan
    for k in corr:
        corr[k][remove] = np.nan

    ustar = cases.imposed_ustar(case)
    profs = {}
    scal = {}
    for s in cfg.SECTORS:
        profs[s] = sector_profiles(var_u, var_v, cov_uv, corr, sector_cols[s], ustar)
        if profs[s] is not None:
            scal[s] = scalars(y, profs[s], case)
    print(f"Processed: {case['label']}  (dt = {dt:g} s, footprint columns: {int(sector_cols['footprint'].sum())}, "
          f"between: {int(sector_cols['between'].sum())})")
    return {"case": case, "y": y, "profs": profs, "scal": scal}


def sector_profiles(var_u, var_v, cov_uv, corr, cols, ustar):
    """Profiles over the columns `cols`: sigma_v/u*, sigma_u/u*, -u'v'/u*^2, rho_v (best lag), rho_v0 (zero lag)."""
    if not np.any(cols):
        return None
    prof = {}
    prof["sigma_v"] = np.sqrt(np.nanmean(var_v[:, cols], axis=1)) / ustar
    prof["sigma_u"] = np.sqrt(np.nanmean(var_u[:, cols], axis=1)) / ustar
    prof["uv"] = -np.nanmean(cov_uv[:, cols], axis=1) / ustar ** 2

    lags = sorted(corr)
    ny = var_v.shape[0]
    rho_lag = np.zeros((len(lags), ny))                       # sector mean of the correlation, one row per lag
    for i in range(len(lags)):
        rho_lag[i] = np.nanmean(corr[lags[i]][:, cols], axis=1)
    abs_rho = np.abs(np.where(np.isfinite(rho_lag), rho_lag, 0.0))
    best = np.nanargmax(abs_rho, axis=0)                      # lag with the largest |rho| at each height
    prof["rho_v"] = rho_lag[best, np.arange(ny)]
    prof["rho_v0"] = rho_lag[lags.index(0)]
    return prof


def scalars(y, prof, case):
    """Summary numbers of one sector profile."""
    h = case["h"]
    le_lo = cases.lower_panel_edge(case)
    y_ref = cfg.Y_REF_OVER_H * h
    y_mid = cfg.MID_GAP_FRACTION * le_lo

    out = {}
    out["sigma_v_above"] = statistics.value_at(y, prof["sigma_v"], y_ref)
    out["sigma_v_at_h"] = statistics.value_at(y, prof["sigma_v"], h)
    out["sigma_v_mid_gap"] = statistics.value_at(y, prof["sigma_v"], y_mid)
    out["uv_above"] = statistics.value_at(y, prof["uv"], y_ref)
    out["uv_at_h"] = statistics.value_at(y, prof["uv"], h)
    out["uv_mid_gap"] = statistics.value_at(y, prof["uv"], y_mid)
    out["rho_v_mid_gap"] = statistics.value_at(y, prof["rho_v"], y_mid)
    out["rho_v0_mid_gap"] = statistics.value_at(y, prof["rho_v0"], y_mid)

    # decoupling index D and stress ratio
    out["decoupling_index_sigma"] = out["sigma_v_mid_gap"] / out["sigma_v_above"] if out["sigma_v_above"] else np.nan
    out["stress_ratio_mid_over_h"] = out["uv_mid_gap"] / out["uv_at_h"] if out["uv_at_h"] else np.nan

    # minimum of sigma_v in the gap and a near-ground bump below it
    gap = (y > 0.15 * le_lo) & (y < 0.95 * le_lo) & np.isfinite(prof["sigma_v"])
    if np.count_nonzero(gap) >= 4:
        y_gap = y[gap]
        sig_gap = prof["sigma_v"][gap]
        i_min = int(np.argmin(sig_gap))
        out["sigma_v_gap_min"] = float(sig_gap[i_min])
        out["y_gap_min"] = float(y_gap[i_min])
        below = y_gap < y_gap[i_min]                          # the part of the gap below the minimum, towards the ground
        out["near_ground_bump"] = int(np.any(below) and np.max(sig_gap[below]) > cfg.BUMP_RATIO * sig_gap[i_min])
    else:
        out["sigma_v_gap_min"] = np.nan
        out["y_gap_min"] = np.nan
        out["near_ground_bump"] = -1
    return out


def compute(case_list):
    """analyse_case for every case that has data."""
    results = []
    for case in cases.available_cases(case_list):
        results.append(analyse_case(case))
    if not results:
        raise RuntimeError("No case was processed.")
    return results


def run(case_list):
    """Full decoupling analysis: tables, csv files and figures in DECOUPLING_DIR.  Returns the per-case results."""
    os.makedirs(cfg.DECOUPLING_DIR, exist_ok=True)
    results = compute(case_list)
    rows = decoupling_tables.summary_rows(results)
    decoupling_tables.print_summary(rows)
    decoupling_tables.print_group_means(rows)
    decoupling_tables.write_summary(rows)
    for r in results:
        decoupling_tables.write_profile_csv(r)
    for s in cfg.SECTORS:
        decoupling_plots.plot_sector(results, s)
    return results
