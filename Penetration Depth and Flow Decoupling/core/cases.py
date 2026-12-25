"""The list of cases and the numbers that belong to one case (h, le', u*, number of panels, lambda_p)."""
import os

import numpy as np

import config as cfg


def case_name(sx, le):
    """Sx = 6.6, le = 1.94  ->  P_Sx6_6_le_1_94 (folder name of the case)."""
    sx_tag = f"{sx:g}".replace(".", "_")
    le_tag = f"{le:.2f}".replace(".", "_")
    return f"P_Sx{sx_tag}_le_{le_tag}"


def build_cases(sx_list, le_list):
    """One dictionary per (Sx, le) pair."""
    case_list = []
    for sx in sx_list:
        for le in le_list:
            case = {
                "name": case_name(sx, le),
                "label": f"Sx{sx:g} le{le:g}",
                "Sx": sx,
                "le": le,
                "h": cfg.H_OF_LE[le],
            }
            case_list.append(case)
    return case_list


def case_file(case):
    return os.path.join(cfg.CASE_DIR, case["name"], cfg.FILE_NAME)


def available_cases(case_list):
    """The cases whose data file exists; the others are reported and skipped."""
    found = []
    for case in case_list:
        if os.path.isfile(case_file(case)):
            found.append(case)
        else:
            print(f"SKIP: {case['label']} -- {case_file(case)} not found.")
    return found


def lower_panel_edge(case):
    """le' = le - LE_OFFSET."""
    return case["le"] - cfg.LE_OFFSET


def imposed_ustar(case):
    if np.isclose(case["le"], 3.88) and not np.isclose(case["Sx"], 6.6):
        return cfg.USTAR_LE388
    return cfg.USTAR_DEFAULT


def number_of_panels(case):
    if np.isclose(case["Sx"], 5.0) and np.isclose(case["le"], 3.88):
        return 9
    return cfg.GEOMETRY[case["Sx"]][1]


def lambda_p(sx):
    """Plan-area density lambda_p = L cos(tilt) / Sx."""
    return cfg.LAMBDA_P_LENGTH * np.cos(np.deg2rad(cfg.TILT_DEG)) / sx
