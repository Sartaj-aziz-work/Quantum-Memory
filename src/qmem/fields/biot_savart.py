"""Magnetic field of a vertical filament and its electrode leads (magpylib, SI units).

Geometry (same as the first estimate in the proposal):
  bottom lead along -x at z = 0, ending at the filament foot (x0, y0, 0)
  filament   vertical from (x0, y0, 0) to (x0, y0, h)
  top lead   along +y at z = h, starting at the filament top
The sensor plane sits below the device at z = -standoff.
"""

from __future__ import annotations

import magpylib as magpy
import numpy as np


def device_sources(current, x0=0.0, y0=0.0, h=10e-9, lead_length=20e-6):
    """Return (bottom_lead, filament, top_lead) magpylib Polyline sources."""
    bottom = magpy.current.Polyline(current=current,
                                    vertices=[(x0 - lead_length, y0, 0.0), (x0, y0, 0.0)])
    fil = magpy.current.Polyline(current=current, vertices=[(x0, y0, 0.0), (x0, y0, h)])
    top = magpy.current.Polyline(current=current,
                                 vertices=[(x0, y0, h), (x0, y0 + lead_length, h)])
    return bottom, fil, top


def sensor_grid(half_width=1e-6, n=101, standoff=50e-9):
    """Square grid of observer points (n*n, 3) in the plane z = -standoff."""
    xs = np.linspace(-half_width, half_width, n)
    X, Y = np.meshgrid(xs, xs, indexing="xy")
    return np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, -standoff)])


def field(sources, observers):
    """Total B field (T) of the given sources at the observers, shape (N, 3)."""
    return np.atleast_2d(magpy.getB(list(sources), observers, sumup=True))


def filament_share(current=100e-6, standoff=10e-9, h=10e-9, lead_length=20e-6,
                   probe_xy=(0.05e-6, 0.05e-6)):
    """|B_filament| / |B_total| at one probe point below the device."""
    bottom, fil, top = device_sources(current, h=h, lead_length=lead_length)
    p = np.array([[probe_xy[0], probe_xy[1], -standoff]])
    b_fil = np.linalg.norm(field([fil], p))
    b_tot = np.linalg.norm(field([bottom, fil, top], p))
    return b_fil / b_tot
