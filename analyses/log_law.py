"""
Roughness length y0 from a log-law fit in the inertial sublayer (ISL).

    1. d from the pressure-centre method (Jackson 1981), core/jackson.py with LOG_LAW_CV_BUFFERS
    2. Total stress tau(y) = -<u'v'> - <u~ v~> (shear + dispersive, fluid cells only);  u* from USTAR_MODE
    3. ISL check  Phi(y) = kappa (y - d) dU/dy / sqrt(tau);  Phi = 1 in a log layer
    4. y0 with u* and d fixed:  u/u* = (1/kappa) ln((y - d)/y0)  ->  ln y0 = mean( ln(y - d) - kappa u/u* )
       in window W1 (y from h + b FIT_LP to a H + d) and in W2, W3 (csv only)
    5. Envelope of y0: every sub-window of W1 (at least N_MIN points), with d and with d -+ DY_GRID
"""
import os

import numpy as np
from scipy.ndimage import uniform_filter1d

import config as cfg
from core import cases, data_io, jackson
from plotting import log_law_plots
from reports import log_law_tables

TITLE = "Log law: y0 in the inertial sublayer"


def output_dir():
    return cfg.LOG_LAW_DIR


# =============================================================================
# PROFILES
# =============================================================================
def optional_field(data, names):
    """The first of `names` that is in data, or None."""
    for name in names:
        if name in data:
            return np.asarray(data[name], dtype=float)
    return None


def fluid_mean(field, fluid):
    """x-z mean of a field at every height over fluid cells only."""
    good = fluid & np.isfinite(field)
    total = np.where(good, field, 0.0).sum(axis=(0, 2))
    count = good.sum(axis=(0, 2))
    out = np.full(len(total), np.nan)
    ok = count > 0
    out[ok] = total[ok] / count[ok]
    return out


def total_stress(data, u, fluid, y, H, ustar_imposed):
    """Total stress (shear + dispersive) profile [m^2/s^2] and "measured";
    if uv or v is not in the data, the ideal profile u*^2 (1 - y/H) and "ideal"."""
    uv = optional_field(data, ["uv_air", "uv", "u_v", "uv_mean", "upvp", "ruv"])
    v = optional_field(data, ["v_air", "v", "V", "v_mean"])
    if uv is None or v is None:
        return ustar_imposed ** 2 * (1.0 - y / H), "ideal"
    shear = -fluid_mean(uv, fluid)
    u_tilde = u - fluid_mean(u, fluid)[None, :, None]
    v_tilde = v - fluid_mean(v, fluid)[None, :, None]
    dispersive = -fluid_mean(u_tilde * v_tilde, fluid)
    return shear + dispersive, "measured"


def phi_profile(y, u_mean, tau, d):
    """Phi = kappa (y - d) dU/dy / sqrt(tau), U smoothed over SMOOTH_POINTS before dU/dy."""
    good = np.isfinite(u_mean)
    u_filled = np.interp(y, y[good], u_mean[good])
    u_smooth = uniform_filter1d(u_filled, size=cfg.SMOOTH_POINTS, mode="nearest")
    dudy = np.gradient(u_smooth, y)
    phi = np.full(len(y), np.nan)
    ok = (tau > 0.0) & (y - d > 0.0)
    phi[ok] = cfg.KAPPA * (y[ok] - d) * dudy[ok] / np.sqrt(tau[ok])
    return phi


# =============================================================================
# y0 FIT
# =============================================================================
def fit_y0(y_points, u_points, d, ustar, H):
    """y0 in u/u* = (1/kappa) ln((y - d)/y0) with u* and d fixed:  ln y0 = mean( ln(y - d) - kappa u/u* )."""
    if cfg.USE_LOCAL_USTAR:
        ustar_local = ustar * np.sqrt(1.0 - y_points / H)
    else:
        ustar_local = ustar
    ln_y0 = np.mean(np.log(y_points - d) - cfg.KAPPA * u_points / ustar_local)
    return np.exp(ln_y0)


def fit_window(y, u_mean, inside, d, ustar, H):
    """y0 from the whole window, and from every sub-window with at least N_MIN points."""
    y0_full = fit_y0(y[inside], u_mean[inside], d, ustar, H)
    y0_sub = []
    n_in = len(inside)
    for i in range(n_in):
        for j in range(i + cfg.N_MIN - 1, n_in):
            sel = inside[i:j + 1]
            y0_sub.append(fit_y0(y[sel], u_mean[sel], d, ustar, H))
    return y0_full, np.array(y0_sub)


def friction_velocity(case, d, H, tau_max, tau_source):
    """u* used in u/u* (USTAR_MODE)."""
    ustar_imposed = cases.imposed_ustar(case)
    if cfg.USTAR_MODE == "max_stress" and tau_source == "measured":
        return np.sqrt(tau_max)
    if cfg.USTAR_MODE == "corrected":
        return ustar_imposed * np.sqrt(1.0 - d / H)
    if cfg.USTAR_MODE == "max_stress":
        print("    WARNING: uv or v field not found, using the imposed u* instead")
    return ustar_imposed


# =============================================================================
# ONE CASE
# =============================================================================
def compute_case(case):
    data = data_io.read_case(case)
    x, y, z = data_io.grid_axes(data, case)
    pressure = data_io.first_existing(data, ["p_air", "p", "P"], "pressure")
    density = data_io.first_existing(data, ["rho_air", "rho"], "density")
    u = data_io.first_existing(data, ["u_air", "u", "U", "u_mean"], "mean streamwise velocity")
    h = case["h"]
    H = y[-1]

    # 1. displacement height
    d, geometry = jackson.displacement_height(pressure, density, x, y, z, cv_buffers(case), False, False,
                                              n_points=cfg.LOG_LAW_FACE_POINTS)

    # 2. total stress, its maximum below STRESS_SEARCH_FRACTION * H, and u*
    fluid = density >= cfg.RHO_THRESHOLD
    tau, tau_source = total_stress(data, u, fluid, y, H, cases.imposed_ustar(case))
    k_max = int(np.nanargmax(np.where(y <= cfg.STRESS_SEARCH_FRACTION * H, tau, np.nan)))
    tau_max = float(tau[k_max])
    ustar = friction_velocity(case, d, H, tau_max, tau_source)

    # mean profile, and the part shown in the figures (y = h ... PROFILE_FRACTION * H)
    u_mean = fluid_mean(u, fluid & np.isfinite(u))
    keep = (y >= h) & (y - d > 0.0) & (y <= cfg.PROFILE_FRACTION * H) & np.isfinite(u_mean)

    # 3. ISL check
    phi = phi_profile(y, u_mean, tau, d)

    # 4. y0 in every window
    windows = []
    for name, b, a in cfg.LOG_WINDOWS:
        y_low = h + b * cfg.FIT_LP
        y_up = a * H + d
        inside = np.where((y >= y_low) & (y <= y_up) & (y - d > 0.0) & np.isfinite(u_mean))[0]
        win = {"name": name, "y_low": y_low, "y_up": y_up, "n": len(inside), "inside": inside,
               "y0": np.nan, "y0_sub": np.array([np.nan])}
        if len(inside) >= cfg.N_MIN:
            win["y0"], win["y0_sub"] = fit_window(y, u_mean, inside, d, ustar, H)
        windows.append(win)
    w1 = windows[0]
    log_law_tables.print_case(case, d, ustar, tau_max, y[k_max], tau_source, phi, windows)
    if w1["n"] < cfg.N_MIN:
        print(f"    SKIP case: W1 has fewer than {cfg.N_MIN} points")
        return None

    # d' = d - le on the W1 points
    d_prime = d - case["le"]
    y0_dprime, y0_sub_dprime = fit_window(y, u_mean, w1["inside"], d_prime, ustar, H)

    # 5. envelope: sub-windows of W1 with d (window), and with d - dy, d, d + dy (window and d)
    env_win = []
    env_all = []
    for shift in (-cfg.DY_GRID, 0.0, cfg.DY_GRID):
        values = fit_window(y, u_mean, w1["inside"], d + shift, ustar, H)[1]
        for value in values:
            env_all.append(value)
            if shift == 0.0:
                env_win.append(value)

    in_fit = np.zeros(len(y), dtype=bool)
    in_fit[w1["inside"]] = True

    r = dict(case)
    r["lambda_p"] = cases.lambda_p(case["Sx"])
    r["d"] = d
    r["H"] = H
    r["ustar"] = ustar
    r["ustar_imposed"] = cases.imposed_ustar(case)
    r["tau_max"] = tau_max
    r["y_tau_max"] = float(y[k_max])
    r["y_low"] = w1["y_low"]
    r["y_up"] = w1["y_up"]
    r["n_points"] = w1["n"]
    r["n_windows"] = len(w1["y0_sub"])
    r["y0"] = w1["y0"]
    r["y0_median"] = float(np.median(w1["y0_sub"]))
    r["y0_min"] = float(np.min(w1["y0_sub"]))
    r["y0_max"] = float(np.max(w1["y0_sub"]))
    r["d_prime"] = d_prime
    r["y0_dprime"] = y0_dprime
    r["y0_min_dprime"] = float(np.min(y0_sub_dprime))
    r["y0_max_dprime"] = float(np.max(y0_sub_dprime))
    r["phi_mean"] = float(np.nanmean(phi[w1["inside"]]))
    r["phi_min"] = float(np.nanmin(phi[w1["inside"]]))
    r["phi_max"] = float(np.nanmax(phi[w1["inside"]]))
    for win in windows:
        r["y_low_" + win["name"]] = win["y_low"]
        r["y_up_" + win["name"]] = win["y_up"]
        r["n_" + win["name"]] = win["n"]
        r["y0_" + win["name"]] = win["y0"]
        r["y0_min_" + win["name"]] = float(np.nanmin(win["y0_sub"]))
        r["y0_max_" + win["name"]] = float(np.nanmax(win["y0_sub"]))
    r["env_win_low"] = float(np.min(env_win))
    r["env_win_high"] = float(np.max(env_win))
    r["env_all_low"] = float(np.min(env_all))
    r["env_all_high"] = float(np.max(env_all))
    # profiles (y = h ... PROFILE_FRACTION * H) for the figures
    r["xi"] = (y[keep] - d) / H
    r["u_plus"] = u_mean[keep] / ustar
    r["phi"] = phi[keep]
    r["in_fit"] = in_fit[keep]
    return r


def cv_buffers(case):
    """(b_up, b_low, b_min) of the log-law CVs for the le of this case."""
    for key in cfg.LOG_LAW_CV_BUFFERS:
        if np.isclose(key, case["le"]):
            return cfg.LOG_LAW_CV_BUFFERS[key]
    raise KeyError(f"No CV buffers for le = {case['le']} in config.LOG_LAW_CV_BUFFERS.")


# =============================================================================
def run(case_list):
    os.makedirs(cfg.LOG_LAW_DIR, exist_ok=True)
    records = []
    for case in data_io.available_cases(case_list):
        print(f"  {case['label']} ...")
        r = compute_case(case)
        if r is not None:
            records.append(r)
    if not records:
        print("No cases processed.")
        return records
    log_law_tables.print_envelope(records)
    log_law_tables.print_step_check(records)
    log_law_tables.write_summary_csv(records)
    log_law_tables.write_profiles_csv(records)
    plot_all(records)
    return records


def replot():
    """Figures again from y0_fit_summary.csv and y0_fit_profiles.csv of an earlier run."""
    records = log_law_tables.read_csv_files()
    print(f"Read {len(records)} cases from {cfg.LOG_LAW_DIR}")
    plot_all(records)
    return records


def plot_all(records):
    log_law_plots.plot_phi(records)
    log_law_plots.plot_y0_envelope(records)
    log_law_plots.plot_profiles(records)
