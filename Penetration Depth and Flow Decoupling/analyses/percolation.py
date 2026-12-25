"""
Percolation diagram of the |u'v'| > H tau_tip structures (Chen & Garcia-Mayoral 2026, Appendix C, figure 28;
del Alamo et al. 2006).  Shows over which range of H the eddies stay separate, to justify H = H_THRESHOLD.

Same detection as the penetration analysis (analyses/penetration.py):
    u', v' = deviations from the window mean, plate cells 0, same x filter;  strong cells |u'v'| > H tau_tip;
    4-neighbour connected regions in the x-y plane, periodic in x.
For every H in PERCOLATION_H (and every PERCOLATION_EVERY-th snapshot of the window), only rows y <= PERCOLATION_YMAX_OVER_H * h:
    N(H)                     = number of separate structures, averaged over the snapshots
    N / N_max                = N(H) divided by its largest value over the H range
    A_largest / A_total      = area of the largest structure / area of all structures, summed over the snapshots
                               (the paper uses volumes; one plane gives areas)
At large H only the cores of the strongest eddies are found (few, small).  As H falls, N rises and the eddies grow;
then they start to merge, N falls and A_largest / A_total jumps towards 1 (the percolation crisis).
A good H lies before the crisis: the eddies are still separate but not reduced to thin cores.

Outputs in PERCOLATION_DIR:  percolation_<case>.csv  and  percolation_diagram.png (one panel per Sx, one colour per le).
"""
import os

import numpy as np

import config as cfg
from analyses import penetration
from core import cases, data_io, panels, statistics
from plotting import percolation_plots
from reports import percolation_tables


def h_values():
    """The H values of the sweep (log spaced), with H_THRESHOLD added."""
    values = list(np.logspace(np.log10(cfg.PERCOLATION_H_MIN), np.log10(cfg.PERCOLATION_H_MAX), cfg.PERCOLATION_N_H))
    values.append(cfg.H_THRESHOLD)
    return np.array(sorted(set(values)))


def analyse_case(case):
    ds = data_io.open_case(case)
    y, x = data_io.coordinates(ds)
    nx = len(x)
    start = data_io.select_window(data_io.n_valid_snapshots(ds))
    h = case["h"]
    print(f"  {case['label']}:")

    mean_u, mean_v, solid = statistics.window_mean_and_solid(ds, start)
    sector_cols, plate = panels.sectors(y, x, solid, case)
    tau_tip = penetration.tip_stress(ds, start, y, case, mean_u, mean_v, plate)
    gain = None
    if cfg.FILTER:
        gain = penetration.design_x_filter(ds, start, y, x, case, mean_u, mean_v, plate)

    rows = np.ones(len(y), bool)
    if cfg.PERCOLATION_YMAX_OVER_H is not None:
        rows = y <= cfg.PERCOLATION_YMAX_OVER_H * h

    H_list = h_values()
    n_sum = np.zeros(len(H_list))              # sum over snapshots of the number of structures
    a_largest = np.zeros(len(H_list))          # sum over snapshots of the area of the largest structure [cells]
    a_total = np.zeros(len(H_list))            # sum over snapshots of the area of all structures [cells]
    n_snap = 0

    for t0 in range(0, cfg.N_STEPS, cfg.TIME_CHUNK):
        t1 = min(cfg.N_STEPS, t0 + cfg.TIME_CHUNK)
        u = data_io.read_block(ds, "u", start, t0, t1)
        v = data_io.read_block(ds, "v", start, t0, t1)
        fluid = statistics.fluid_mask(u, v) & ~plate[None]
        u_prime = np.where(fluid, u - mean_u, 0.0)
        v_prime = np.where(fluid, v - mean_v, 0.0)
        if gain is not None:
            u_prime = np.fft.irfft(np.fft.rfft(u_prime, axis=2) * gain, n=nx, axis=2) * fluid
            v_prime = np.fft.irfft(np.fft.rfft(v_prime, axis=2) * gain, n=nx, axis=2) * fluid
        abs_uv = np.abs(u_prime * v_prime)[:, rows, :]
        fluid = fluid[:, rows, :]

        for t in range(abs_uv.shape[0]):
            if (t0 + t) % cfg.PERCOLATION_EVERY != 0:
                continue
            n_snap += 1
            for k in range(len(H_list)):
                strong = (abs_uv[t] > H_list[k] * tau_tip) & fluid[t]
                lab, n = penetration.periodic_label(strong)
                if n == 0:
                    continue
                sizes = np.bincount(lab.ravel())[1:]          # cells per label (label 0 = background left out)
                sizes = sizes[sizes > 0]                      # labels merged across the x boundary are empty
                n_sum[k] += len(sizes)
                a_largest[k] += sizes.max()
                a_total[k] += sizes.sum()
    ds.close()

    n_mean = n_sum / max(1, n_snap)
    n_over_max = n_mean / n_mean.max() if n_mean.max() > 0 else np.full(len(H_list), np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        largest_over_total = a_largest / a_total
    k = int(np.argmin(np.abs(H_list - cfg.H_THRESHOLD)))
    print(f"    {n_snap} snapshots; at H = {cfg.H_THRESHOLD:g}: N/N_max = {n_over_max[k]:.2f}, "
          f"A_largest/A_total = {largest_over_total[k]:.2f};  N_max at H = {H_list[int(np.argmax(n_mean))]:.2f}")
    return {"case": case, "H": H_list, "n_mean": n_mean, "n_over_max": n_over_max, "largest_over_total": largest_over_total}


def run(case_list):
    os.makedirs(cfg.PERCOLATION_DIR, exist_ok=True)
    results = []
    for case in cases.available_cases(case_list):
        r = analyse_case(case)
        percolation_tables.write_csv(r)
        results.append(r)
    if results:
        percolation_plots.plot_diagram(results)
    return results
