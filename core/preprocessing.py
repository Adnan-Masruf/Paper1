#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mask solid panels and rescale flow fields to a target velocity."""

import numpy as np


def _as_float_copy(data, key):
    """Return a writable float copy without modifying the loaded data."""
    return np.array(data[key], dtype=float, copy=True)


def _horizontal_mean_profile(field):
    """Return a y profile from a field ordered as (x, y, z)."""
    field = np.asarray(field, dtype=float)
    if field.ndim != 3:
        raise ValueError(
            f"Expected a 3-D field ordered as (x, y, z), got {field.shape}."
        )
    return np.nanmean(field, axis=(0, 2))


def _reference_velocity(
    u_air,
    target_velocity,
    reference_height=None,
    y_physical=None,
):
    """Calculate the original reference velocity and multiplicative factor."""
    profile = _horizontal_mean_profile(u_air)

    if reference_height is None:
        original_velocity = float(profile[-1])
        reference_description = "top y plane"
    else:
        if y_physical is None:
            raise ValueError(
                "y_physical must be supplied when reference_height is used."
            )

        y_physical = np.asarray(y_physical, dtype=float)
        if len(y_physical) != len(profile):
            raise ValueError(
                "y_physical and the velocity profile have different lengths: "
                f"{len(y_physical)} and {len(profile)}."
            )
        if not (
            np.nanmin(y_physical)
            <= reference_height
            <= np.nanmax(y_physical)
        ):
            raise ValueError(
                f"reference_height={reference_height} is outside "
                f"[{np.nanmin(y_physical)}, {np.nanmax(y_physical)}]."
            )

        valid = np.isfinite(y_physical) & np.isfinite(profile)
        if np.count_nonzero(valid) < 2:
            raise ValueError("Not enough valid points to interpolate U_ref.")

        y_valid = y_physical[valid]
        u_valid = profile[valid]
        order = np.argsort(y_valid)
        original_velocity = float(
            np.interp(
                reference_height,
                y_valid[order],
                u_valid[order],
            )
        )
        reference_description = f"y={reference_height:g} m"

    if not np.isfinite(original_velocity) or np.isclose(original_velocity, 0.0):
        raise ValueError(
            f"Invalid original reference velocity: {original_velocity}."
        )
    if not np.isfinite(target_velocity) or target_velocity <= 0.0:
        raise ValueError(f"Invalid target velocity: {target_velocity}.")

    scale_factor = float(target_velocity / original_velocity)
    return original_velocity, scale_factor, reference_description


def _scale_pressure_about_mean(p_air, velocity_scale_factor):
    """
    Scale the dynamic/gauge part of pressure by f^2.

    Retaining the mean avoids multiplying an arbitrary constant pressure datum.
    Pressure differences, pressure gradients, and pressure drag all scale by f^2.
    """
    pressure_mean = float(np.nanmean(p_air))
    scaled_pressure = pressure_mean + (
        velocity_scale_factor**2 * (p_air - pressure_mean)
    )
    return scaled_pressure, pressure_mean


def preprocess(
    data,
    #u_ref,
    rho_threshold=1.179,
    reference_height=None,
    y_physical=None,
    scale_pressure=True,
):
    """
    Mask panels and rescale a non-heated case to a target reference velocity.

    Parameters
    ----------
    data : mapping
        Loaded fields ordered as (x, y, z).
    u_ref : float
        Target reference velocity in m/s.
    rho_threshold : float
        Cells with rho below this value are treated as solid panels.
    reference_height : float or None
        Common physical y location used to determine the original U_ref.
        If None, the last y plane is used.
    y_physical : array or None
        Physical y coordinates. Required when reference_height is provided.
    scale_pressure : bool
        If True, pressure deviations are multiplied by f^2 so that pressure
        drag is consistent with the velocity normalization.

    Notes
    -----
    This is a similarity-based post-processing transformation, not a new CFD
    solution. It assumes the relevant drag coefficients do not change strongly
    with Reynolds number over the scaling range.
    """
    u = _as_float_copy(data, "u")
    v = _as_float_copy(data, "v")
    w = _as_float_copy(data, "w")
    p = _as_float_copy(data, "p")
    rho = _as_float_copy(data, "rho")

    uv = _as_float_copy(data, "uv")
    uw = _as_float_copy(data, "uw")
    uu = _as_float_copy(data, "uu")
    vv = _as_float_copy(data, "vv")
    vw = _as_float_copy(data, "vw")
    ww = _as_float_copy(data, "ww")

    air_mask = rho >= rho_threshold

    u_air = np.where(air_mask, u, np.nan)
    v_air = np.where(air_mask, v, np.nan)
    w_air = np.where(air_mask, w, np.nan)
    p_air = np.where(air_mask, p, np.nan)

    uv_air = np.where(air_mask, uv, np.nan)
    uw_air = np.where(air_mask, uw, np.nan)
    uu_air = np.where(air_mask, uu, np.nan)
    vv_air = np.where(air_mask, vv, np.nan)
    vw_air = np.where(air_mask, vw, np.nan)
    ww_air = np.where(air_mask, ww, np.nan)

# =============================================================================
#     original_u_ref, factor, reference_description = _reference_velocity(
#         u_air=u_air,
#         target_velocity=u_ref,
#         reference_height=reference_height,
#         y_physical=y_physical,
#     )
# =============================================================================

# =============================================================================
#     # First-order velocity quantities scale with f.
#     u_air *= factor
#     v_air *= factor
#     w_air *= factor
# 
#     # Second-order velocity quantities scale with f^2.
#     second_order_factor = factor**2
#     uv_air *= second_order_factor
#     uw_air *= second_order_factor
#     uu_air *= second_order_factor
#     vv_air *= second_order_factor
#     vw_air *= second_order_factor
#     ww_air *= second_order_factor
# 
#     if scale_pressure:
#         p_air, pressure_reference_mean = _scale_pressure_about_mean(
#             p_air,
#             factor,
#         )
#     else:
#         pressure_reference_mean = float(np.nanmean(p_air))
# =============================================================================

    return {
        "u_air": u_air,
        "v_air": v_air,
        "w_air": w_air,
        "p_air": p_air,
        "uv_air": uv_air,
        "uu_air": uu_air,
        "uw_air": uw_air,
        "vv_air": vv_air,
        "vw_air": vw_air,
        "ww_air": ww_air,
     #   "u_ref": float(u_ref),
      #  "u_ref_original": original_u_ref,
    #    "velocity_scale_factor": factor,
       # "second_order_scale_factor": second_order_factor,
        "reference_height": reference_height,
   #     "reference_description": reference_description,
        "pressure_scaled": bool(scale_pressure),
     #   "pressure_reference_mean": pressure_reference_mean,
        "x": data["x"],
        "y": data["y"],
        "z": data["z"],
        "rho": rho,
    }


def preprocess_heated(
    data,
    u_ref=4.0,
    rho_threshold=1.177,
    reference_height=None,
    y_physical=None,
):
    """Mask and velocity-normalize a heated case."""
    u = _as_float_copy(data, "u")
    v = _as_float_copy(data, "v")
    w = _as_float_copy(data, "w")
    rho = _as_float_copy(data, "rho")

    uv = _as_float_copy(data, "uv")
    uw = _as_float_copy(data, "uw")
    uu = _as_float_copy(data, "uu")
    vv = _as_float_copy(data, "vv")
    vw = _as_float_copy(data, "vw")
    ww = _as_float_copy(data, "ww")

    uT = _as_float_copy(data, "uT")
    vT = _as_float_copy(data, "vT")
    wT = _as_float_copy(data, "wT")
    temperature = _as_float_copy(data, "T")

    air_mask = rho >= rho_threshold

    u_air = np.where(air_mask, u, np.nan)
    v_air = np.where(air_mask, v, np.nan)
    w_air = np.where(air_mask, w, np.nan)
    temperature_air = np.where(air_mask, temperature, np.nan)

    uv_air = np.where(air_mask, uv, np.nan)
    uw_air = np.where(air_mask, uw, np.nan)
    uu_air = np.where(air_mask, uu, np.nan)
    vv_air = np.where(air_mask, vv, np.nan)
    vw_air = np.where(air_mask, vw, np.nan)
    ww_air = np.where(air_mask, ww, np.nan)

    uT_air = np.where(air_mask, uT, np.nan)
    vT_air = np.where(air_mask, vT, np.nan)
    wT_air = np.where(air_mask, wT, np.nan)

    original_u_ref, factor, reference_description = _reference_velocity(
        u_air=u_air,
        target_velocity=u_ref,
        reference_height=reference_height,
        y_physical=y_physical,
    )

    u_air *= factor
    v_air *= factor
    w_air *= factor

    second_order_factor = factor**2
    uv_air *= second_order_factor
    uw_air *= second_order_factor
    uu_air *= second_order_factor
    vv_air *= second_order_factor
    vw_air *= second_order_factor
    ww_air *= second_order_factor

    # Temperature is not rescaled, so velocity-temperature moments scale by f.
    uT_air *= factor
    vT_air *= factor
    wT_air *= factor

    return {
        "u_air": u_air,
        "v_air": v_air,
        "w_air": w_air,
        "T_air": temperature_air,
        "uv_air": uv_air,
        "uu_air": uu_air,
        "uw_air": uw_air,
        "vv_air": vv_air,
        "vw_air": vw_air,
        "ww_air": ww_air,
        "uT_air": uT_air,
        "vT_air": vT_air,
        "wT_air": wT_air,
        "u_ref": float(u_ref),
        "u_ref_original": original_u_ref,
        "velocity_scale_factor": factor,
        "second_order_scale_factor": second_order_factor,
        "reference_height": reference_height,
        "reference_description": reference_description,
        "x": data["x"],
        "y": data["y"],
        "z": data["z"],
        "rho": rho,
    }
