"""Multi-grain ferroelectric (HZO FeFET) model with nucleation-limited switching.

Each grain switches independently (NLS picture, Tagantsev et al., PRB 2002).
Its switching time follows Merz's law, tau = tau0 * exp(Ea / E), with the
activation field Ea spread from grain to grain. Scaled FeFETs with few grains
switch in discrete, stochastic steps (Khan et al., Nat. Electron. 2020).

The threshold voltage shift is taken as linear in the net polarisation.
Parameter values here are placeholders: calibrate them to HZO data.
"""

from __future__ import annotations

import numpy as np


class MultiGrainFeFET:
    def __init__(self, n_grains=30, t_fe=10e-9, memory_window=1.0, vt0=0.5,
                 ea_mean=2.0e8, ea_rel_spread=0.25, tau0=1e-12, rng=None):
        """
        n_grains       grains under the gate
        t_fe           ferroelectric thickness, m (field E = V / t_fe)
        memory_window  full threshold-voltage window, V
        vt0            threshold at zero net polarisation, V
        ea_mean        mean activation field, V/m (placeholder)
        ea_rel_spread  relative spread (lognormal sigma) of Ea across grains
        tau0           attempt time, s
        """
        self.rng = np.random.default_rng(rng)
        self.n, self.t_fe, self.mw, self.vt0, self.tau0 = n_grains, t_fe, memory_window, vt0, tau0
        self.ea = ea_mean * self.rng.lognormal(0.0, ea_rel_spread, n_grains)
        self.state = -np.ones(n_grains)  # start fully "down"

    @property
    def polarisation(self) -> float:
        """Net normalised polarisation in [-1, 1]."""
        return float(self.state.mean())

    @property
    def threshold(self) -> float:
        """Threshold voltage; up-polarisation lowers it (n-channel convention)."""
        return self.vt0 - 0.5 * self.mw * self.polarisation

    def pulse(self, v: float, width: float) -> float:
        """Apply one gate pulse and return the new threshold voltage."""
        if v == 0 or width <= 0:
            return self.threshold
        target = np.sign(v)
        e_field = abs(v) / self.t_fe
        tau = self.tau0 * np.exp(self.ea / e_field)
        p_switch = 1.0 - np.exp(-width / tau)
        flip = (self.state != target) & (self.rng.random(self.n) < p_switch)
        self.state[flip] = target
        return self.threshold
