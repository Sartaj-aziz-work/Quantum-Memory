"""Stochastic filament (memristor) models.

Starting point: the threshold voltage of Cambridge's volatile hBN memristors
follows an Ornstein-Uhlenbeck process from cycle to cycle
(Song et al., Adv. Electron. Mater. 2024):

    dV_th = theta * (mu - V_th) * delta + sigma * dW

Next steps (see docs/roadmap.md): non-volatile MoS2 mode with compliance-current
dependent retention, RTN layer, and self-heating for 4 K operation.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import norm

from .. import constants as c


class OUThreshold:
    """Cycle-to-cycle threshold voltage as a discrete Ornstein-Uhlenbeck process."""

    def __init__(self, theta=c.HBN_OU_THETA, mu=c.HBN_OU_MU, sigma=c.HBN_OU_SIGMA, delta=1.0):
        if not 0 < theta * delta < 2:
            raise ValueError("theta*delta must be in (0, 2) for a stationary process")
        self.theta, self.mu, self.sigma, self.delta = theta, mu, sigma, delta

    @property
    def stationary_std(self) -> float:
        """Long-run standard deviation of V_th (AR(1) form of the OU update)."""
        phi = 1.0 - self.theta * self.delta
        return self.sigma * np.sqrt(self.delta) / np.sqrt(1.0 - phi**2)

    def simulate(self, n_cycles: int, v0: float | None = None, rng=None) -> np.ndarray:
        """Return n_cycles successive threshold voltages."""
        rng = np.random.default_rng(rng)
        v = np.empty(n_cycles)
        v[0] = self.mu if v0 is None else v0
        noise = rng.standard_normal(n_cycles - 1) * self.sigma * np.sqrt(self.delta)
        for i in range(1, n_cycles):
            v[i] = v[i - 1] + self.theta * (self.mu - v[i - 1]) * self.delta + noise[i - 1]
        return v

    def switching_probability(self, v_pulse) -> np.ndarray:
        """Probability that a pulse of amplitude v_pulse exceeds the (stationary) threshold."""
        return norm.cdf((np.asarray(v_pulse) - self.mu) / self.stationary_std)


class VolatileFilament:
    """Minimal volatile (self-resetting) filament: ON above V_th, OFF below V_hold.

    Resistances default to Song 2024 values (LRS ~1.34 MOhm, HRS ~17.8 GOhm at 1 uA
    compliance). Used to generate switching sequences for lock-in sensing studies.
    """

    def __init__(self, threshold: OUThreshold | None = None, v_hold=c.HBN_VHOLD_MEAN,
                 r_on=1.34e6, r_off=17.8e9, i_compliance=1e-6):
        self.threshold = threshold or OUThreshold()
        self.v_hold, self.r_on, self.r_off, self.i_cc = v_hold, r_on, r_off, i_compliance

    def respond(self, v_pulses, rng=None) -> np.ndarray:
        """Filament current for a train of pulses (one threshold sample per pulse)."""
        v_pulses = np.asarray(v_pulses, dtype=float)
        vth = self.threshold.simulate(len(v_pulses), rng=rng)
        on = v_pulses >= vth
        i = np.where(on, np.minimum(v_pulses / self.r_on, self.i_cc), v_pulses / self.r_off)
        return i
