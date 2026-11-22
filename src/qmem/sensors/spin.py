"""Spin-sensor sensitivity and signal-to-noise helpers."""

from __future__ import annotations

import numpy as np

from .. import constants as c


def shot_noise_sensitivity(linewidth_hz, contrast, count_rate_hz, gamma=c.VB_GAMMA):
    """Shot-noise-limited CW-ODMR magnetic sensitivity, T / sqrt(Hz).

    eta = 4 / (3 sqrt(3)) * linewidth / (gamma * contrast * sqrt(R))
    (Lorentzian line; standard expression, e.g. Levine et al., Nanophotonics 2019.)
    """
    return 4.0 / (3.0 * np.sqrt(3.0)) * linewidth_hz / (gamma * contrast * np.sqrt(count_rate_hz))


def snr(signal_t, sensitivity_t_per_rthz, integration_time_s):
    """Signal-to-noise ratio for a field signal after a given integration time."""
    noise = sensitivity_t_per_rthz / np.sqrt(integration_time_s)
    return np.asarray(signal_t) / noise


def lockin_snr(signal_t, sensitivity_t_per_rthz, integration_time_s, duty=0.5):
    """SNR when the signal is switched on/off and demodulated (square-wave lock-in).

    First-order placeholder: the signal is present only for the ON fraction
    (duty) of the time. Replace with the full demodulation model (square-wave
    reference, filter bandwidth, switching jitter) in Step 3.
    """
    return snr(signal_t, sensitivity_t_per_rthz, integration_time_s) * duty


def temperature_shift_hz(delta_t_k, dd_dt=c.VB_DD_DT):
    """ODMR line shift (Hz) from a temperature change, using dD/dT."""
    return dd_dt * np.asarray(delta_t_k)
