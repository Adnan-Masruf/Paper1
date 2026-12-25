"""
Delta S0: difference between the sweep and ejection contributions to the stress, from the third-order moments
(cumulant expansion of Raupach 1981).  y is vertical, so v is the vertical velocity.

    M_ij = mean(u'^i v'^j) / (sigma_u^i sigma_v^j)                         (M11 = correlation coefficient R_uv)

    Delta S0 = [ (M11 / 3) (M03 - M30) + (M21 - M12) ] / ( 2 sqrt(2 pi) M11 )

Delta S0 > 0: sweeps (u' > 0, v' < 0) carry more stress than ejections (u' < 0, v' > 0);  Delta S0 < 0: ejections dominate.

How the profile is made (fluctuations about the window mean at each (x, y) cell, as in the other analyses):
  1. at every cell, time averages of u'u', v'v', u'v', u'^3, v'^3, u'^2 v', u' v'^2  ->  M11, M30, M03, M21, M12 of that cell
  2. at every height, M_ij averaged over the x-columns of the sector (plate and solid cells left out)
  3. Delta S0(y) from the x-averaged M_ij
Heights with |M11| < DELTA_S0_MIN_ABS_M11 are left blank (NaN): there is almost no stress and the ratio blows up.
As a check, Delta S0 is also measured directly from the quadrants:
    Delta S0_quadrant = ( sum of u'v' in sweeps - sum of u'v' in ejections ) / sum of u'v'     (all x and t at that height)

Delta S_tip: the same sweep - ejection stress, divided by the stress at the panel top instead of the local stress
    Delta S_tip(y) = [ S_sweep(y) - S_ejection(y) ] / <u'v'>(h)          (= Delta S0 * <u'v'>(y) / <u'v'>(h))
  cumulant form: at every cell  D = [ (M11/3)(M03 - M30) + (M21 - M12) ] * sigma_u sigma_v / (2 sqrt(2 pi))
                 (= Delta S0 * <u'v'> of the cell, no division by M11), averaged over x, divided by <u'v'>(h)
  quadrant form: (sum of u'v' in sweeps - sum in ejections) / number of snapshots, averaged over x, divided by <u'v'>(h)
  <u'v'>(h): x-average of <u'v'> of the sector, interpolated to y = h (negative, so Delta S_tip > 0 still means sweeps)
"""
import os

import numpy as np

import config as cfg
from core import cases, data_io, panels, statistics
from plotting import delta_s0_plots
from reports import delta_s0_tables

MOMENTS = ("M11", "M30", "M03", "M21", "M12")


def delta_s0(M11, M30, M03, M21, M12):
    """Raupach (1981) third-order cumulant expansion."""
    return ((M11 / 3.0) * (M03 - M30) + (M21 - M12)) / (2.0 * np.sqrt(2.0 * np.pi) * M11)


def analyse_case(case):
    ds = data_io.open_case(case)
    y, x = data_io.coordinates(ds)
    ny, nx = len(y), len(x)
    start = data_io.select_window(data_io.n_valid_snapshots(ds))
    mean_u, mean_v, solid = statistics.window_mean_and_solid(ds, start)
    print(f"  {case['label']}:")
    sector_cols, plate = panels.sectors(y, x, solid, case)

    # sums over time at every cell
    n = np.zeros((ny, nx))
    s_uu = np.zeros((ny, nx))
    s_vv = np.zeros((ny, nx))
    s_uv = np.zeros((ny, nx))
    s_uuu = np.zeros((ny, nx))
    s_vvv = np.zeros((ny, nx))
    s_uuv = np.zeros((ny, nx))
    s_uvv = np.zeros((ny, nx))
    s_sweep = np.zeros((ny, nx))                    # sum of u'v' where u' > 0 and v' < 0
    s_eject = np.zeros((ny, nx))                    # sum of u'v' where u' < 0 and v' > 0
    for t0 in range(0, cfg.N_STEPS, cfg.TIME_CHUNK):
        t1 = min(cfg.N_STEPS, t0 + cfg.TIME_CHUNK)
        u = data_io.read_block(ds, "u", start, t0, t1).astype(np.float64)
        v = data_io.read_block(ds, "v", start, t0, t1).astype(np.float64)
        fluid = statistics.fluid_mask(u, v) & ~plate[None]
        up = np.where(fluid, u - mean_u, 0.0)
        vp = np.where(fluid, v - mean_v, 0.0)
        n += fluid.sum(axis=0)
        s_uu += (up * up).sum(axis=0)
        s_vv += (vp * vp).sum(axis=0)
        s_uv += (up * vp).sum(axis=0)
        s_uuu += (up ** 3).sum(axis=0)
        s_vvv += (vp ** 3).sum(axis=0)
        s_uuv += (up * up * vp).sum(axis=0)
        s_uvv += (up * vp * vp).sum(axis=0)
        s_sweep += np.where((up > 0) & (vp < 0), up * vp, 0.0).sum(axis=0)
        s_eject += np.where((up < 0) & (vp > 0), up * vp, 0.0).sum(axis=0)
    ds.close()

    # normalised moments at every cell
    with np.errstate(invalid="ignore", divide="ignore"):
        su = np.sqrt(s_uu / n)
        sv = np.sqrt(s_vv / n)
        cell = {}
        cell["M11"] = (s_uv / n) / (su * sv)
        cell["M30"] = (s_uuu / n) / su ** 3
        cell["M03"] = (s_vvv / n) / sv ** 3
        cell["M21"] = (s_uuv / n) / (su ** 2 * sv)
        cell["M12"] = (s_uvv / n) / (su * sv ** 2)
        cov = s_uv / n                                                           # <u'v'> of the cell
        d_cell = ((cell["M11"] / 3.0) * (cell["M03"] - cell["M30"]) + (cell["M21"] - cell["M12"])) * su * sv / (2.0 * np.sqrt(2.0 * np.pi))
        d_quad = (s_sweep - s_eject) / n                                         # measured S_sweep - S_ejection of the cell
    remove = solid | plate | (n == 0) | (su == 0) | (sv == 0)
    for name in MOMENTS:
        cell[name][remove] = np.nan
    cov[remove] = np.nan
    d_cell[remove] = np.nan
    d_quad[remove] = np.nan

    # x-average per sector -> profiles
    profs = {}
    for s in cfg.SECTORS:
        cols = sector_cols[s]
        if not np.any(cols):
            profs[s] = None
            continue
        prof = {}
        for name in MOMENTS:
            prof[name] = np.nanmean(cell[name][:, cols], axis=1)
        prof["dS0"] = delta_s0(prof["M11"], prof["M30"], prof["M03"], prof["M21"], prof["M12"])
        keep = ~remove[:, cols]
        sweep = np.where(keep, s_sweep[:, cols], 0.0).sum(axis=1)
        eject = np.where(keep, s_eject[:, cols], 0.0).sum(axis=1)
        total = np.where(keep, s_uv[:, cols], 0.0).sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            prof["dS0_quadrant"] = (sweep - eject) / total
        weak = ~(np.abs(prof["M11"]) >= cfg.DELTA_S0_MIN_ABS_M11)     # almost no stress: Delta S0 is not defined
        prof["dS0"][weak] = np.nan
        prof["dS0_quadrant"][weak] = np.nan

        uv = np.nanmean(cov[:, cols], axis=1)                      # <u'v'>(y) of the sector
        uv_tip = statistics.value_at(y, uv, case["h"])             # <u'v'> at the panel top
        prof["dS_tip"] = np.nanmean(d_cell[:, cols], axis=1) / uv_tip
        prof["dS_tip_quadrant"] = np.nanmean(d_quad[:, cols], axis=1) / uv_tip
        profs[s] = prof
    print(f"Processed: {case['label']}")
    return {"case": case, "y": y, "profs": profs}


def compute(case_list):
    results = []
    for case in cases.available_cases(case_list):
        results.append(analyse_case(case))
    if not results:
        raise RuntimeError("No case was processed.")
    return results


def run(case_list):
    """Delta S0 profiles: csv per case, summary csv and one figure per sector in DELTA_S0_DIR."""
    os.makedirs(cfg.DELTA_S0_DIR, exist_ok=True)
    results = compute(case_list)
    for r in results:
        delta_s0_tables.write_profile_csv(r)
    rows = delta_s0_tables.summary_rows(results)
    delta_s0_tables.write_summary(rows)
    delta_s0_tables.print_summary(rows)
    for s in cfg.SECTORS:
        for kind in cfg.DELTA_S0_PLOTS:
            delta_s0_plots.plot_profiles(results, s, kind)
    return results
