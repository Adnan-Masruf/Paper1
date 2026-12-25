"""
Raw against filtered x-spectra: a check that the pitch filter of the penetration analysis removes only the element-coherent
flow (after Chen & Garcia-Mayoral 2026, Appendix B, figure 25, here in 1-D along x because we have one x-y plane).

For each case and each height y = SPECTRA_HEIGHTS_OVER_H * h:
1. u', v' = deviations from the window mean, plate cells set to 0  (exactly as in analyses/penetration.py).
2. The filtered fields u_f, v_f come from the SAME filter as the penetration analysis (penetration.design_x_filter).
3. Premultiplied spectrum along x of the raw and the filtered fields, averaged over the snapshots of the window:
       kx E(kx) at mode n = n * 2 |F_n|^2 / nx^2      (F_n = FFT coefficient along x; the sum over n of E dk = variance)
   divided by u*^2.
4. Wavelength lambda_x = L / n  (L = periodic length).  The modes the filter removes are marked in the figure.

Outputs in SPECTRA_DIR:
    spectra_<case>.csv   lambda_x, mode, removed (1 = filtered out), then kxEuu and kxEvv raw / filtered at every height
    spectra_<case>.png   rows: u, v;  columns: heights;  black line = raw, shaded = filtered, red dotted = removed modes
"""
import os

import numpy as np

import config as cfg
from analyses import penetration
from core import cases, data_io, panels, statistics
from plotting import spectra_plots
from reports import spectra_tables


def height_rows(y, h):
    """Row index closest to each height SPECTRA_HEIGHTS_OVER_H * h."""
    rows = []
    for frac in cfg.SPECTRA_HEIGHTS_OVER_H:
        rows.append(int(np.argmin(np.abs(y - frac * h))))
    return rows


def analyse_case(case):
    ds = data_io.open_case(case)
    y, x = data_io.coordinates(ds)
    nx = len(x)
    dx = float(np.median(np.diff(x)))
    length = nx * dx                                         # periodic length along x
    start = data_io.select_window(data_io.n_valid_snapshots(ds))
    h = case["h"]
    ustar = cases.imposed_ustar(case)
    print(f"  {case['label']}:")

    mean_u, mean_v, solid = statistics.window_mean_and_solid(ds, start)
    sector_cols, plate = panels.sectors(y, x, solid, case)
    n_modes = nx // 2 + 1
    gain = np.ones(n_modes)
    if cfg.FILTER:
        gain = penetration.design_x_filter(ds, start, y, x, case, mean_u, mean_v, plate)

    rows = height_rows(y, h)
    # sums over the snapshots of |F_n|^2, per height row and mode
    raw_u = np.zeros((len(rows), n_modes))
    raw_v = np.zeros((len(rows), n_modes))
    flt_u = np.zeros((len(rows), n_modes))
    flt_v = np.zeros((len(rows), n_modes))
    n_snap = 0
    for t0 in range(0, cfg.N_STEPS, cfg.TIME_CHUNK):
        t1 = min(cfg.N_STEPS, t0 + cfg.TIME_CHUNK)
        u = data_io.read_block(ds, "u", start, t0, t1)
        v = data_io.read_block(ds, "v", start, t0, t1)
        fluid = statistics.fluid_mask(u, v) & ~plate[None]
        u_prime = np.where(fluid, u - mean_u, 0.0)
        v_prime = np.where(fluid, v - mean_v, 0.0)
        # the filtered fields, exactly as in the penetration analysis
        u_f = np.fft.irfft(np.fft.rfft(u_prime, axis=2) * gain, n=nx, axis=2) * fluid
        v_f = np.fft.irfft(np.fft.rfft(v_prime, axis=2) * gain, n=nx, axis=2) * fluid
        for k in range(len(rows)):
            j = rows[k]
            raw_u[k] += (np.abs(np.fft.rfft(u_prime[:, j, :], axis=1)) ** 2).sum(axis=0)
            raw_v[k] += (np.abs(np.fft.rfft(v_prime[:, j, :], axis=1)) ** 2).sum(axis=0)
            flt_u[k] += (np.abs(np.fft.rfft(u_f[:, j, :], axis=1)) ** 2).sum(axis=0)
            flt_v[k] += (np.abs(np.fft.rfft(v_f[:, j, :], axis=1)) ** 2).sum(axis=0)
        n_snap += t1 - t0
    ds.close()

    # premultiplied, normalised spectra; mode 0 (mean) is left out
    modes = np.arange(1, n_modes)
    norm = 2.0 / (nx ** 2 * n_snap * ustar ** 2)
    spec = {}
    for name, arr in (("u_raw", raw_u), ("v_raw", raw_v), ("u_flt", flt_u), ("v_flt", flt_v)):
        spec[name] = arr[:, 1:] * norm * modes[None, :]

    removed = gain[1:] == 0.0
    for k in range(len(rows)):
        keep_u = flt_u[k, 1:].sum() / raw_u[k, 1:].sum() if raw_u[k, 1:].sum() > 0 else np.nan
        keep_v = flt_v[k, 1:].sum() / raw_v[k, 1:].sum() if raw_v[k, 1:].sum() > 0 else np.nan
        print(f"    y = {y[rows[k]]:.2f} m ({y[rows[k]] / h:.2f} h): energy kept u'^2 {keep_u:.3f}, v'^2 {keep_v:.3f}")

    return {"case": case, "h": h, "y_rows": y[rows], "lambda_x": length / modes, "modes": modes,
            "removed": removed, "spec": spec}


def run(case_list):
    os.makedirs(cfg.SPECTRA_DIR, exist_ok=True)
    results = []
    for case in cases.available_cases(case_list):
        r = analyse_case(case)
        spectra_tables.write_csv(r)
        spectra_plots.plot_case(r)
        results.append(r)
    return results
