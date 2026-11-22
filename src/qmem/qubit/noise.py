"""Device noise -> qubit dephasing, and the charge-noise budget.

Chain: device voltage noise -> gate voltage -> qubit frequency (df/dV) -> phase -> T2*.
Two routes are provided:
  * the quasi-static Gaussian formula T2* = sqrt(2) / (2 pi sigma_f), and
  * direct simulation from a voltage time trace, which also covers
    non-Gaussian random telegraph noise (Paladino et al., RMP 2014).
"""

from __future__ import annotations

import numpy as np

from .. import constants as c


def rtn_trace(n, dt, amplitude, rate_up, rate_down, rng=None):
    """Two-level random telegraph voltage trace (values 0 or amplitude)."""
    rng = np.random.default_rng(rng)
    v = np.empty(n)
    state = rng.random() < rate_up / (rate_up + rate_down)
    p_up, p_down = 1 - np.exp(-rate_up * dt), 1 - np.exp(-rate_down * dt)
    u = rng.random(n)
    for i in range(n):
        if state and u[i] < p_down:
            state = False
        elif not state and u[i] < p_up:
            state = True
        v[i] = amplitude if state else 0.0
    return v


def t2star_gaussian(sigma_f_hz):
    """Quasi-static Gaussian dephasing time, s."""
    return np.sqrt(2.0) / (2.0 * np.pi * np.asarray(sigma_f_hz))


def coherence_from_traces(v_traces, dt, dfdv_hz_per_v, n_steps):
    """Ramsey coherence |<exp(i phi(t))>| averaged over many independent voltage traces.

    v_traces: array (n_shots, >= n_steps). Each shot is one free-evolution run.
    Returns times (s) and coherence values.
    """
    v = np.asarray(v_traces)[:, :n_steps]
    f = dfdv_hz_per_v * (v - v.mean())
    phi = 2 * np.pi * np.cumsum(f, axis=1) * dt
    coh = np.abs(np.mean(np.exp(1j * phi), axis=0))
    t = np.arange(1, n_steps + 1) * dt
    return t, coh


def t2star_from_coherence(t, coh):
    """First time the coherence falls below 1/e (NaN if it never does)."""
    below = np.nonzero(coh < np.exp(-1))[0]
    return t[below[0]] if below.size else np.nan


def max_voltage_noise(lever_arm_ev_per_v, charge_noise_ev=c.CHARGE_NOISE_RANGE_EV[0]):
    """Largest gate-voltage noise density (V/sqrt(Hz) at 1 Hz) that stays below intrinsic
    charge noise: S_V^(1/2) < A_mu / alpha. The lever arm must come from the qubit design
    or a cited paper; it is not set here on purpose.
    """
    return charge_noise_ev / lever_arm_ev_per_v
