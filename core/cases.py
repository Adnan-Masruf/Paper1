"""The list of cases and the numbers that belong to one case (h, lambda_p)."""
import numpy as np

import config as cfg


def case_name(sx, le):
    """Sx = 6.6, le = 1.94  ->  Sx6_6_le1_94_u4 (folder name of the time-averaged case)."""
    sx_tag = f"{sx:g}".replace(".", "_")
    le_tag = f"{le:g}".replace(".", "_")
    return f"Sx{sx_tag}_le{le_tag}_u4"


def panel_top(sx, le):
    """Panel top height h [m]: H_OF_LE, unless the case is listed in H_EXCEPTIONS."""
    for key in cfg.H_EXCEPTIONS:
        if np.isclose(key[0], sx) and np.isclose(key[1], le):
            return cfg.H_EXCEPTIONS[key]
    for key in cfg.H_OF_LE:
        if np.isclose(key, le):
            return cfg.H_OF_LE[key]
    raise KeyError(f"No panel top height h for le = {le} in config.H_OF_LE.")


def build_cases(case_pairs):
    """One dictionary per (Sx, le) pair."""
    case_list = []
    for sx, le in case_pairs:
        case = {
            "name": case_name(sx, le),
            "label": f"Sx{sx:g} le{le:g}",
            "Sx": float(sx),
            "le": float(le),
            "h": panel_top(sx, le),
        }
        case_list.append(case)
    return case_list


def lambda_p(sx):
    """Plan-area density lambda_p = L cos(tilt) / Sx."""
    return cfg.PANEL_LENGTH * np.cos(np.deg2rad(cfg.TILT_DEG)) / sx


def panel_extent(case):
    """l_p = h - (le + LE_OFFSET): the height the panel spans, used in d'/l_p and L_s/l_p."""
    return case["h"] - (case["le"] + cfg.LE_OFFSET)


def imposed_ustar(case):
    """Imposed friction velocity u* of the forcing: USTAR_LE388 for le = 3.88 (except Sx = 6.6), else USTAR_DEFAULT."""
    if must_scale(case):
        return cfg.USTAR_LE388
    return cfg.USTAR_DEFAULT


def must_scale(case):
    """le = 3.88 cases (except Sx = 6.6) are scaled by F."""
    return np.isclose(case["le"], 3.88) and not np.isclose(case["Sx"], 6.6)


def cv_buffers(case):
    """(b_up, b_low, b_min) of the control volume for the le of this case."""
    for key in cfg.CV_BUFFERS:
        if np.isclose(key, case["le"]):
            return cfg.CV_BUFFERS[key]
    raise KeyError(f"No CV buffers for le = {case['le']} in config.CV_BUFFERS.")
