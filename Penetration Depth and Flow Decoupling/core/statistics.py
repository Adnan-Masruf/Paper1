"""
Window statistics on the x-y plane.

Fluctuations are taken about the time mean of the window at every (x, y) cell.  The data are read in chunks of
TIME_CHUNK snapshots, so the loops below run over chunks of time.
"""
import numpy as np

import config as cfg
from core import data_io


def fluid_mask(u, v):
    """True where u and v are finite and not corrupt."""
    return np.isfinite(u) & np.isfinite(v) & (np.abs(u) < cfg.ABS_LIMIT) & (np.abs(v) < cfg.ABS_LIMIT)


def window_mean_and_solid(ds, start):
    """Pass 1: time mean of u and v over the window, and the solid cells (no valid value, or u and v never change)."""
    ny, nx = ds.sizes["y"], ds.sizes["x"]
    nt = cfg.N_STEPS
    sum_u = np.zeros((ny, nx))
    sum_v = np.zeros((ny, nx))
    count = np.zeros((ny, nx))
    u_min = np.full((ny, nx), np.inf, np.float32)
    u_max = np.full((ny, nx), -np.inf, np.float32)
    v_min = np.full((ny, nx), np.inf, np.float32)
    v_max = np.full((ny, nx), -np.inf, np.float32)
    n_bad = np.zeros(nt, dtype=np.int64)          # corrupt values per snapshot
    max_abs = 0.0

    for t0 in range(0, nt, cfg.TIME_CHUNK):
        t1 = min(nt, t0 + cfg.TIME_CHUNK)
        u = data_io.read_block(ds, "u", start, t0, t1)
        v = data_io.read_block(ds, "v", start, t0, t1)
        bad = (np.abs(u) >= cfg.ABS_LIMIT) | (np.abs(v) >= cfg.ABS_LIMIT)
        n_bad[t0:t1] = bad.reshape(t1 - t0, -1).sum(axis=1)
        fin = fluid_mask(u, v)
        max_abs = max(max_abs, float(np.abs(np.where(fin, u, 0.0)).max()))

        sum_u += np.where(fin, u, 0.0).sum(axis=0, dtype=np.float64)
        sum_v += np.where(fin, v, 0.0).sum(axis=0, dtype=np.float64)
        count += fin.sum(axis=0)
        u_min = np.minimum(u_min, np.where(fin, u, np.inf).min(axis=0))
        u_max = np.maximum(u_max, np.where(fin, u, -np.inf).max(axis=0))
        v_min = np.minimum(v_min, np.where(fin, v, np.inf).min(axis=0))
        v_max = np.maximum(v_max, np.where(fin, v, -np.inf).max(axis=0))

    if n_bad.sum() > 0:
        idx = np.where(n_bad > 0)[0]
        print(f"    WARNING: {int(n_bad.sum())} corrupt values (inf or |u|,|v| >= {cfg.ABS_LIMIT:g}) in {len(idx)} snapshots "
              f"(window indices {idx[:8].tolist()}{' ...' if len(idx) > 8 else ''}); they are excluded.  "
              f"Largest valid |u|: {max_abs:.2f} m/s.")

    with np.errstate(invalid="ignore", divide="ignore"):
        mean_u = (sum_u / count).astype(np.float32)
        mean_v = (sum_v / count).astype(np.float32)
    constant = ((u_max - u_min) <= cfg.SOLID_RANGE_TOLERANCE) & ((v_max - v_min) <= cfg.SOLID_RANGE_TOLERANCE)
    solid = (count == 0) | constant
    return mean_u, mean_v, solid


def value_at(y, profile, y_target):
    """Linear interpolation of a profile at y_target, ignoring NaN."""
    ok = np.isfinite(profile)
    if not np.any(ok):
        return np.nan
    return float(np.interp(y_target, y[ok], profile[ok]))


def interp_rows(y, y_target):
    """The two grid rows around y_target and the linear weight of the upper one."""
    upper = int(np.searchsorted(y, y_target))
    if upper == 0:
        return 0, 0, 0.0
    lower = upper - 1
    weight = float((y_target - y[lower]) / (y[upper] - y[lower]))
    return lower, upper, weight


def reference_series(ds, start, y, y_ref):
    """v'(y_ref, x, t): v interpolated to y_ref, minus its time mean at each x.  Returns v'_ref (time, x) and its rms (x)."""
    lower, upper, weight = interp_rows(y, y_ref)
    u = data_io.read_rows(ds, "u", start, [lower, upper])
    v = data_io.read_rows(ds, "v", start, [lower, upper])
    fin = fluid_mask(u, v)
    ok = fin[:, 0, :] & fin[:, 1, :]
    v_ref = (1.0 - weight) * v[:, 0, :] + weight * v[:, 1, :]
    v_ref = np.where(ok, v_ref, np.nan).astype(np.float64)

    v_ref_prime = v_ref - np.nanmean(v_ref, axis=0)
    v_ref_prime = np.nan_to_num(v_ref_prime)
    sd_ref = np.sqrt(np.mean(v_ref_prime ** 2, axis=0))
    return v_ref_prime, sd_ref


def lag_steps(dt):
    """Time lags (in snapshots) searched for the best correlation: about 1 s apart, within +-LAG_MAX_S, zero included."""
    n_max = int(round(cfg.LAG_MAX_S / dt))
    step = max(1, int(round(1.0 / dt)))
    lags = np.arange(-n_max, n_max + 1, step)
    if 0 not in lags:
        lags = np.sort(np.append(lags, 0))
    return lags


def second_moments_and_correlation(ds, start, mean_u, mean_v, v_ref_prime, sd_ref, lags):
    """Pass 2: <u'u'>, <v'v'>, <u'v'> at every cell, and the correlation of v'(y, x, t) with v'_ref(x, t + lag) for each lag."""
    ny, nx = mean_u.shape
    nt = cfg.N_STEPS
    s_uu = np.zeros((ny, nx))
    s_vv = np.zeros((ny, nx))
    s_uv = np.zeros((ny, nx))
    count = np.zeros((ny, nx))
    c_lag = {}
    n_lag = {}
    for k in lags:
        c_lag[k] = np.zeros((ny, nx))
        n_lag[k] = 0

    for t0 in range(0, nt, cfg.TIME_CHUNK):
        t1 = min(nt, t0 + cfg.TIME_CHUNK)
        u = data_io.read_block(ds, "u", start, t0, t1)
        v = data_io.read_block(ds, "v", start, t0, t1)
        fin = fluid_mask(u, v)
        u_prime = np.where(fin, u - mean_u, 0.0).astype(np.float32)
        v_prime = np.where(fin, v - mean_v, 0.0).astype(np.float32)
        s_uu += (u_prime * u_prime).sum(axis=0, dtype=np.float64)
        s_vv += (v_prime * v_prime).sum(axis=0, dtype=np.float64)
        s_uv += (u_prime * v_prime).sum(axis=0, dtype=np.float64)
        count += fin.sum(axis=0)

        t_index = np.arange(t0, t1)
        for k in lags:
            t_lagged = t_index + k
            ok = (t_lagged >= 0) & (t_lagged < nt)
            if not np.any(ok):
                continue
            ref = v_ref_prime[t_lagged[ok]].astype(np.float32)          # (time, x)
            # sum over time of v'(t, y, x) * v'_ref(t + lag, x)
            c_lag[k] += np.einsum("tyx,tx->yx", v_prime[ok], ref, dtype=np.float64)
            n_lag[k] += int(np.count_nonzero(ok))

    corr = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        var_u = s_uu / count
        var_v = s_vv / count
        cov_uv = s_uv / count
        for k in lags:
            if n_lag[k] > 0:
                corr[k] = c_lag[k] / (n_lag[k] * np.sqrt(var_v) * sd_ref[None, :])
    return var_u, var_v, cov_uv, corr
