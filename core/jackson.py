"""
Jackson (1981) displacement height d from the pressure on a control volume (CV) around each panel.

For each panel:
    1. the panel cells (rho < RHO_THRESHOLD in any z) are grouped into connected panels;
    2. a rectangle is fitted to each panel (principal axes of its cells) and widened by the CV buffers;
    3. the spanwise-mean pressure is integrated along the lower and upper long faces of the rectangle:
           force   D_i = integral (p_upper - p_lower) ds
           moment  M_i = integral [(p_upper - p_ref) y_upper - (p_lower - p_ref) y_lower] ds
d = sum(M_i) / sum(D_i) over all panels with a finite D_i and M_i.

Ground-mounted panels (le = 0): the lower face runs below y = 0, so only the part of the lower face inside the domain is
used, and the upper face uses exactly the same along-panel interval (same length, points directly opposite).
"""
import numpy as np
from scipy import ndimage
from scipy.integrate import trapezoid
from scipy.interpolate import RegularGridInterpolator

import config as cfg
from core import data_io


# =============================================================================
# PANELS AND CONTROL VOLUMES
# =============================================================================
def panel_mask(density):
    """(nx, ny) True where a panel is, in any z plane."""
    if density.ndim == 3:
        return np.any(density < cfg.RHO_THRESHOLD, axis=2)
    return density < cfg.RHO_THRESHOLD


def fit_rectangle(mask, x, y, b_up, b_low, b_min):
    """Rectangle around the cells of one panel, along the principal axes of the cells, widened by
    b_up (above), b_low (below) and b_min (at both ends).  Returns the 4 corners (4, 2) or None."""
    ix, iy = np.where(mask)
    if len(ix) == 0:
        return None
    points = np.column_stack([x[ix], y[iy]])
    center = np.mean(points, axis=0)
    centered = points - center
    eigenvalues, eigenvectors = np.linalg.eigh(np.cov(centered.T))
    order = np.argsort(eigenvalues)[::-1]
    major = eigenvectors[:, order[0]]          # along the panel
    minor = eigenvectors[:, order[1]]          # normal to the panel
    if minor[1] < 0.0:                         # normal points up
        minor = -minor
    s = centered @ major
    n = centered @ minor
    s_min = np.min(s) - b_min
    s_max = np.max(s) + b_min
    n_min = np.min(n) - b_low
    n_max = np.max(n) + b_up
    corners = np.vstack([
        center + s_min * major + n_min * minor,
        center + s_max * major + n_min * minor,
        center + s_max * major + n_max * minor,
        center + s_min * major + n_max * minor,
    ])
    return corners


def control_volumes(mask, x, y, buffers):
    """One rectangle per connected group of at least MIN_PANEL_CELLS panel cells, in label order."""
    b_up, b_low, b_min = buffers
    labels, n_groups = ndimage.label(mask)
    cvs = []
    for group in range(1, n_groups + 1):
        cells = labels == group
        if np.count_nonzero(cells) < cfg.MIN_PANEL_CELLS:
            continue
        corners = fit_rectangle(cells, x, y, b_up, b_low, b_min)
        if corners is not None:
            cvs.append(corners)
    return cvs


def pressure_faces(corners):
    """Lower and upper long faces of the CV, each as (2, 2) [start, end], both running in the same direction,
    so the same fraction along both faces gives points directly opposite each other."""
    lower = np.vstack([corners[0], corners[1]])
    upper = np.vstack([corners[2], corners[3]])
    if np.mean(lower[:, 1]) > np.mean(upper[:, 1]):
        lower, upper = upper, lower
    if np.dot(lower[1] - lower[0], upper[1] - upper[0]) < 0.0:
        upper = upper[::-1].copy()
    return lower, upper


# =============================================================================
# PRESSURE INTEGRALS
# =============================================================================
def face_pressure(interp, face, fracs, z, span):
    """Points along one face at the given fractions, and the spanwise-mean pressure times the span there."""
    points = face[0][None, :] + fracs[:, None] * (face[1] - face[0])[None, :]
    n = len(fracs)
    nz = len(z)
    query = np.zeros((n * nz, 3))
    query[:, 0] = np.repeat(points[:, 0], nz)
    query[:, 1] = np.repeat(points[:, 1], nz)
    query[:, 2] = np.tile(z, n)
    p = interp(query).reshape(n, nz)
    return points, data_io.mean_over_z(p) * span


def inside_fractions(face, x, y, n_points):
    """Fractions along the face (out of n_points) whose point is inside the x-y domain; None if fewer than 2."""
    fracs = np.linspace(0.0, 1.0, n_points)
    points = face[0][None, :] + fracs[:, None] * (face[1] - face[0])[None, :]
    inside = (points[:, 0] >= x[0]) & (points[:, 0] <= x[-1]) & (points[:, 1] >= y[0]) & (points[:, 1] <= y[-1])
    index = np.flatnonzero(inside)
    if index.size < 2:
        return None
    return np.linspace(fracs[index[0]], fracs[index[-1]], n_points)


def cv_force_moment(pressure, corners, x, y, z, match_faces, n_points):
    """Force D and moment M of one CV, and the face information for the CV check figure.
    match_faces=True: use only the part of the lower face inside the domain, on both faces (le = 0)."""
    lower, upper = pressure_faces(corners)
    info = {"lower_full": lower, "upper_full": upper, "lower_used": np.empty((0, 2)), "upper_used": np.empty((0, 2)),
            "fraction_interval": (np.nan, np.nan), "matched_length": np.nan}

    if match_faces:
        fracs = inside_fractions(lower, x, y, n_points)
        if fracs is None:
            return np.nan, np.nan, info
    else:
        fracs = np.linspace(0.0, 1.0, n_points)

    if len(z) > 1:
        span = z[-1] - z[0] + (z[1] - z[0])
    else:
        span = 1.0
    interp = RegularGridInterpolator((x, y, z), pressure, bounds_error=False, fill_value=np.nan)
    points_low, p_low = face_pressure(interp, lower, fracs, z, span)
    points_up, p_up = face_pressure(interp, upper, fracs, z, span)

    face_length = np.linalg.norm(lower[1] - lower[0])
    dist = (fracs - fracs[0]) * face_length
    info["lower_used"] = np.vstack([points_low[0], points_low[-1]])
    info["upper_used"] = np.vstack([points_up[0], points_up[-1]])
    info["fraction_interval"] = (float(fracs[0]), float(fracs[-1]))
    info["matched_length"] = float((fracs[-1] - fracs[0]) * face_length)

    valid = np.isfinite(p_low) & np.isfinite(p_up)
    if np.count_nonzero(valid) < 2:
        return np.nan, np.nan, info

    p_ref = np.nanmean(np.concatenate([p_low[valid], p_up[valid]]))
    force_density = p_up - p_low
    moment_density = (p_up - p_ref) * points_up[:, 1] - (p_low - p_ref) * points_low[:, 1]
    force = trapezoid(force_density[valid], x=dist[valid])
    moment = trapezoid(moment_density[valid], x=dist[valid])
    return force, moment, info


# =============================================================================
# DISPLACEMENT HEIGHT OF ONE CASE
# =============================================================================
def displacement_height(pressure, density, x, y, z, buffers, match_faces, drop_last_cv, n_points=None):
    """Jackson d [m] of one case, and the geometry (mask, CVs, forces, moments, faces) for the CV check figure.
    n_points = points along each face (None: N_FACE_POINTS)."""
    if n_points is None:
        n_points = cfg.N_FACE_POINTS
    mask = panel_mask(density)
    all_cvs = control_volumes(mask, x, y, buffers)
    cvs = all_cvs
    excluded = []
    if drop_last_cv and len(all_cvs) > 1:
        cvs = all_cvs[:-1]
        excluded = all_cvs[-1:]

    forces = []
    moments = []
    faces = []
    for corners in cvs:
        force, moment, info = cv_force_moment(pressure, corners, x, y, z, match_faces, n_points)
        forces.append(force)
        moments.append(moment)
        faces.append(info)

    force_sum = 0.0
    moment_sum = 0.0
    n_valid = 0
    for i in range(len(cvs)):
        if np.isfinite(forces[i]) and np.isfinite(moments[i]):
            force_sum += forces[i]
            moment_sum += moments[i]
            n_valid += 1
    d = np.nan
    if n_valid > 0 and not np.isclose(force_sum, 0.0):
        d = float(moment_sum / force_sum)

    geometry = {"panel_mask": mask, "cvs": cvs, "excluded_cvs": excluded, "forces": np.array(forces, dtype=float),
                "moments": np.array(moments, dtype=float), "face_info": faces, "n_valid": n_valid}
    return d, geometry
