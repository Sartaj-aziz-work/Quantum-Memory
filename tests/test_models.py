import numpy as np
import pytest

from qmem import constants as c
from qmem.devices.domain import MultiGrainFeFET
from qmem.devices.filament import OUThreshold, VolatileFilament
from qmem.fields.biot_savart import device_sources, field, filament_share, sensor_grid
from qmem.inverse.fit import fit_filament, model_bz
from qmem.qubit.noise import (
    coherence_from_traces,
    max_voltage_noise,
    rtn_trace,
    t2star_from_coherence,
    t2star_gaussian,
)
from qmem.sensors.spin import shot_noise_sensitivity, snr


# ---- devices -------------------------------------------------------------
def test_ou_stationary_std_matches_simulation():
    ou = OUThreshold()
    v = ou.simulate(200_000, rng=1)[1000:]
    assert v.mean() == pytest.approx(ou.mu, abs=0.01)
    assert v.std() == pytest.approx(ou.stationary_std, rel=0.03)


def test_switching_probability_monotonic():
    p = OUThreshold().switching_probability(np.linspace(0.2, 2.0, 50))
    assert np.all(np.diff(p) > 0) and p[0] < 0.05 and p[-1] > 0.95


def test_volatile_filament_current_limited():
    i = VolatileFilament().respond(np.full(100, 3.0), rng=0)
    assert np.all(i <= 1e-6 + 1e-15)


def test_fefet_switches_with_strong_pulse():
    fe = MultiGrainFeFET(rng=0)
    vt_before = fe.threshold
    fe.pulse(4.0, 1e-6)
    assert fe.threshold < vt_before
    assert fe.polarisation > 0


# ---- fields --------------------------------------------------------------
def test_long_lead_matches_infinite_wire():
    bottom, _, _ = device_sources(1.0, x0=10e-6, lead_length=20e-6)
    d = 100e-9
    b = np.linalg.norm(field([bottom], np.array([[0.0, 0.0, -d]])))
    assert b == pytest.approx(c.MU0 * 1.0 / (2 * np.pi * d), rel=1e-3)


def test_filament_share_falls_with_standoff():
    near, far = filament_share(standoff=10e-9), filament_share(standoff=1e-6)
    assert near > 0.03 and far < 0.005 and near > far


# ---- sensors -------------------------------------------------------------
def test_sensitivity_scaling():
    a = shot_noise_sensitivity(10e6, 0.01, 1e6)
    b = shot_noise_sensitivity(10e6, 0.01, 4e6)
    assert a / b == pytest.approx(2.0)
    assert snr(1e-6, 1e-6, 4.0) == pytest.approx(2.0)


# ---- inverse -------------------------------------------------------------
def test_fit_recovers_filament_position():
    obs = sensor_grid(half_width=0.5e-6, n=31, standoff=20e-9)
    truth = (40e-9, -30e-9, 100e-6)
    rng = np.random.default_rng(3)
    bz = model_bz(truth, obs) + rng.normal(0, 2e-6, len(obs))
    out = fit_filament(bz, obs, guess=(0.0, 0.0, 80e-6))
    assert out["x0"] == pytest.approx(truth[0], abs=5e-9)
    assert out["y0"] == pytest.approx(truth[1], abs=5e-9)
    assert out["current"] == pytest.approx(truth[2], rel=0.02)


# ---- qubit noise ---------------------------------------------------------
def test_trace_simulation_matches_gaussian_formula():
    rng = np.random.default_rng(0)
    sigma_v, dfdv = 100e-6, 100e6  # quasi-static: one random offset per shot
    offsets = rng.normal(0, sigma_v, 4000)
    n, dt = 400, 0.25e-6
    traces = np.repeat(offsets[:, None], n, axis=1)
    t, coh = coherence_from_traces(traces, dt, dfdv, n)
    expected = t2star_gaussian(dfdv * sigma_v)
    assert t2star_from_coherence(t, coh) == pytest.approx(expected, rel=0.05)


def test_rtn_levels_and_budget():
    v = rtn_trace(10_000, 1e-6, 50e-6, 1e3, 1e3, rng=0)
    assert set(np.unique(v)) <= {0.0, 50e-6}
    assert max_voltage_noise(0.1, 1e-6) == pytest.approx(1e-5)
