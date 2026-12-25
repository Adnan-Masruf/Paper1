#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 25 12:04:40 2026

@author: adnan
"""

from netCDF4 import Dataset


def load_case(case_path):

    nc = Dataset(case_path)

    data = {
        "x": nc.variables["x"][:],
        "y": nc.variables["y"][:],
        "z": nc.variables["z"][:],
        "u": nc.variables["u"][:],
        "v": nc.variables["v"][:],
        "w": nc.variables["w"][:],
        "p": nc.variables["p"][:],
        "rho": nc.variables["rho"][:],

        "uv": nc.variables["uv"][:],
        "uw": nc.variables["uw"][:],
        "vw": nc.variables["vw"][:],
        "uu": nc.variables["uu"][:],
        "vv": nc.variables["vv"][:],
        "ww": nc.variables["ww"][:],

# =============================================================================
#         "uv_sgs": nc.variables["uv_sgs"][:],
#         "vu_sgs": nc.variables["vu_sgs"][:]
# =============================================================================
    }

    nc.close()

    return data


def load_case_heated(case_path):

    nc = Dataset(case_path)

    data = {
        "x": nc.variables["x"][:],
        "y": nc.variables["y"][:],
        "z": nc.variables["z"][:],
        "u": nc.variables["u"][:],
        "v": nc.variables["v"][:],
        "w": nc.variables["w"][:],

        # "p": nc.variables["p"][:],

        "rho": nc.variables["rho"][:],

        "uv": nc.variables["uv"][:],
        "uw": nc.variables["uw"][:],
        "vw": nc.variables["vw"][:],

        "uu": nc.variables["uu"][:],
        "vv": nc.variables["vv"][:],
        "ww": nc.variables["ww"][:],

        "uT": nc.variables["uT"][:],
        "vT": nc.variables["vT"][:],
        "wT": nc.variables["wT"][:],

        "T": nc.variables["T"][:]
    }

    nc.close()

    return data
