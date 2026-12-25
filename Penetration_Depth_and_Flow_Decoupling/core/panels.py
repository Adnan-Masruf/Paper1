"""
Panel (plate) cells and the x-sectors.

XY_prime.nc has no density, so the plate cells are taken from the time-averaged file of the same case (core/avg_file.py) (rho < RHO_THRESHOLD,
mean over z >= 0.5), mapped onto the XY_prime grid by nearest neighbour.  If that file cannot be read, the panel geometry
(tilted rectangles from panel_geometry_from_xml.csv) is used instead.

Sectors (boolean masks over the x-columns):
    "all"        every column
    "footprint"  columns that contain plate cells (under and around the panels)
    "between"    columns at least SECTOR_MARGIN_M away from any plate cell (the open space between panels)
"""

import numpy as np
from scipy.ndimage import binary_dilation

import config as cfg
from core import avg_file, cases


def panel_mask_from_density(x, y, case):
    """Plate-cell mask (ny, nx) on the XY_prime grid from rho of the time-averaged file; None if it cannot be read."""
    rho = avg_file.read_density(case)
    if rho is None:
        return None
    panel_xy = np.nanmean(rho < cfg.RHO_THRESHOLD, axis=2) >= 0.5          # (x, y) in the time-averaged file
    x_avg, y_avg = avg_file.coordinates(case, x)
    ix = np.clip(np.rint(np.interp(x, x_avg, np.arange(len(x_avg)))).astype(int), 0, len(x_avg) - 1)
    iy = np.clip(np.rint(np.interp(y, y_avg, np.arange(len(y_avg)))).astype(int), 0, len(y_avg) - 1)
    return panel_xy[np.ix_(ix, iy)].T


def intervals(x, cols):
    """Contiguous x-intervals of a boolean column mask, for printing."""
    out = []
    start = None
    for i in range(len(cols)):
        if cols[i] and start is None:
            start = i
        if (not cols[i] or i == len(cols) - 1) and start is not None:
            end = i if cols[i] else i - 1
            out.append((float(x[start]), float(x[end])))
            start = None
    return out


def panel_intervals(case, n_panels):
    """x-range [x_min, x_max] of each panel from the geometry table."""
    x0 = cfg.GEOMETRY[case["Sx"]][0]
    out = []
    for i in range(n_panels):
        x_min = x0 + i * case["Sx"]
        out.append((x_min, x_min + cfg.PANEL_X_WIDTH))
    return out


def plate_polygon(x, y, case, n_panels, sign):
    """Boolean (ny, nx) mask of the tilted plates (rotated rectangles); sign = +1 rising with x, -1 falling."""
    a = np.deg2rad(cfg.PANEL_TILT_DEG)
    X, Y = np.meshgrid(x, y)
    mask = np.zeros_like(X, dtype=bool)
    for x_min, x_max in panel_intervals(case, n_panels):
        xc = 0.5 * (x_min + x_max)
        if sign > 0:
            Xl = X
        else:
            Xl = 2.0 * xc - X                                  # mirror for a panel that falls with x
        xa = x_min + cfg.PANEL_THICKNESS * np.sin(a)           # lower edge corner
        s = (Xl - xa) * np.cos(a) + (Y - case["le"]) * np.sin(a)      # along the plate
        n = -(Xl - xa) * np.sin(a) + (Y - case["le"]) * np.cos(a)     # across the plate
        mask = mask | ((s >= 0) & (s <= cfg.PANEL_LENGTH) & (n >= 0) & (n <= cfg.PANEL_THICKNESS))
    return mask


def widen(cols, m):
    """Columns within m cells of a True column."""
    return binary_dilation(cols, structure=np.ones(2 * m + 1, bool))


def sectors(y, x, solid_data, case):
    """Returns ({"all", "footprint", "between"} column masks, plate mask (ny, nx) with one cell of margin)."""
    dx = float(np.median(np.diff(x)))
    m = max(1, int(round(cfg.SECTOR_MARGIN_M / dx)))
    all_cols = np.ones(len(x), bool)

    # --- 1. density of the time-averaged file ---
    if cfg.PANEL_MASK_SOURCE == "density":
        panel = panel_mask_from_density(x, y, case)
        if panel is not None:
            zone = (y >= case["le"] - 0.5) & (y <= case["h"] + 0.5) & (y > 0.5)
            cols = np.any(panel[zone, :], axis=0)
            plate = solid_data | binary_dilation(panel, structure=np.ones((3, 3), bool))
            iv = intervals(x, cols)
            text = ", ".join(f"[{a:.2f}, {b:.2f}]" for a, b in iv[:4])
            print(f"    density mask: {int(panel.sum())} plate cells, {int(cols.sum())} footprint columns, {len(iv)} panels; "
                  f"x-intervals: {text}{' ...' if len(iv) > 4 else ''}")
            # check against the XY_prime data: cells where u and v never change are solid in the plane itself
            solid_zone = solid_data & zone[:, None]
            if solid_zone.sum() >= 10:
                inside = float(np.mean(binary_dilation(panel, structure=np.ones((3, 3), bool))[solid_zone]))
                print(f"    check: {100 * inside:.0f} % of the constant (solid) XY_prime cells in the panel zone lie on the density mask")
                if inside < 0.5:
                    print("    WARNING: the density mask does not match the solid cells of the XY_prime plane.")
            return {"all": all_cols, "footprint": cols, "between": ~widen(cols, m)}, plate
        print("    falling back to the panel geometry.")

    # --- 2. geometry ---
    n_panels = cases.number_of_panels(case)
    cols = np.zeros(len(x), bool)
    for x_min, x_max in panel_intervals(case, n_panels):
        cols = cols | ((x >= x_min) & (x <= x_max))

    zone = (y >= case["le"] - cfg.PANEL_ZONE_PAD) & (y <= case["le"] + cfg.PANEL_RISE + cfg.PANEL_ZONE_PAD) & (y > 0.5)
    data_cells = solid_data & zone[:, None]
    n_data = int(data_cells.sum())
    overlap_up = int((plate_polygon(x, y, case, n_panels, +1) & data_cells).sum())
    overlap_down = int((plate_polygon(x, y, case, n_panels, -1) & data_cells).sum())
    if cfg.PANEL_TILT_SIGN == "auto":
        sign = +1 if overlap_up >= overlap_down else -1
        if n_data >= 10:
            note = f"tilt auto: {'rising' if sign > 0 else 'falling'} with x (overlap +1: {overlap_up}, -1: {overlap_down})"
        else:
            note = "tilt assumed rising (no constant cells in the panel zone to test it)"
    else:
        sign = int(cfg.PANEL_TILT_SIGN)
        note = "tilt set by hand"
    poly = plate_polygon(x, y, case, n_panels, sign)
    plate = solid_data | binary_dilation(poly, structure=np.ones((3, 3), bool))

    data_cols = np.any(data_cells, axis=0)
    overlap = float(np.mean(cols[data_cols])) if data_cols.any() else np.nan
    print(f"    geometry: {n_panels} panels, {int(cols.sum())} footprint columns; constant cells in the panel zone: {n_data}; "
          f"fraction of them inside the footprint columns: {overlap:.2f}; {note}")
    if data_cols.any() and overlap < 0.5:
        print("    WARNING: the constant cells do not sit where the geometry puts the panels (x origin or panel count?).  "
              "Using the columns where the data are constant instead.")
        cols = data_cols
    return {"all": all_cols, "footprint": cols, "between": ~widen(cols, m)}, plate
