"""Parametric localisation of a filament from a measured field map.

A field map does not determine a 3D current path uniquely (Midha et al.,
PR Applied 2024), so we fit a few parameters of a known geometry instead:
filament position (x0, y0) and current I.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from ..fields.biot_savart import device_sources, field


def model_bz(params, observers, h=10e-9, lead_length=20e-6):
    x0, y0, current = params
    return field(device_sources(current, x0, y0, h, lead_length), observers)[:, 2]


def fit_filament(bz_measured, observers, guess=(0.0, 0.0, 50e-6), noise_t=None, **geom):
    """Fit (x0, y0, I) to the z-component of a field map.

    Returns a dict with best-fit values and 1-sigma errors (from the Jacobian,
    scaled by the residual noise or by noise_t if given).
    """
    scale = np.array([1e-7, 1e-7, 1e-5])  # metres, metres, amperes -> O(1) variables

    def resid(p):
        return model_bz(p * scale, observers, **geom) - bz_measured

    res = least_squares(resid, np.asarray(guess) / scale, x_scale="jac")
    dof = max(1, len(bz_measured) - 3)
    sigma2 = (noise_t**2) if noise_t is not None else np.sum(res.fun**2) / dof
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * sigma2
        err = np.sqrt(np.diag(cov)) * scale
    except np.linalg.LinAlgError:
        err = np.full(3, np.nan)
    best = res.x * scale
    return {"x0": best[0], "y0": best[1], "current": best[2],
            "x0_err": err[0], "y0_err": err[1], "current_err": err[2], "success": res.success}
