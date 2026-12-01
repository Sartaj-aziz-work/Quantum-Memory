import json
from pathlib import Path

import numpy as np
import pytest

from qmem.devices.ecm import ECMDevice, ECMParams, ou_series, simmons_decay_length_nm


@pytest.fixture(scope="module")
def dev():
    return ECMDevice(ECMParams())


def test_simmons_length():
    assert simmons_decay_length_nm(1.0) == pytest.approx(0.0976, rel=1e-3)


def test_compliance_respected(dev):
    for n in range(dev.p.n_max + 1):
        i, v_dev = dev.operating_point(n, 3.0)
        assert i <= dev.p.i_cc * (1 + 1e-12)
        assert v_dev <= 3.0 + 1e-12


def test_resistance_limits(dev):
    assert dev.resistance(0) == pytest.approx(dev.p.r_leak, rel=1e-3)
    assert dev.resistance(dev.p.n_max) < 1e6


def test_hysteresis_vth_above_vhold(dev):
    r = [dev.dc_sweep(rng=s) for s in range(10)]
    vth = np.array([x["v_th"] for x in r])
    vh = np.array([x["v_hold"] for x in r])
    assert np.all(np.isfinite(vth))
    assert np.all(vth > vh)


def test_volatile_relaxes_at_zero_bias(dev):
    r = dev.pulse(2.0, 1e-6, t_after=50e-6, rng=1)
    assert r["switched"]
    assert np.isfinite(r["relaxation"])


def test_switching_probability_monotonic(dev):
    p_lo = dev.switching_probability(0.9, 20e-9, trials=150, rng=2)
    p_hi = dev.switching_probability(1.6, 20e-9, trials=150, rng=2)
    assert p_hi >= p_lo
    p_short = dev.switching_probability(1.3, 5e-9, trials=150, rng=3)
    p_long = dev.switching_probability(1.3, 200e-9, trials=150, rng=3)
    assert p_long >= p_short


def test_stationary_basin_matches_detailed_balance():
    """With the fast-basin shortcut forced on, long-time occupancy must equal
    the birth-death stationary distribution."""
    d = ECMDevice(ECMParams(fast_threshold=1e300))  # pure exact SSA
    d_fast = ECMDevice(ECMParams(fast_threshold=50.0))
    v = 0.25
    states = np.arange(d.p.n_max + 1)
    r_f, r_b = d.rates(states, v)
    logw = np.concatenate([[0.0], np.cumsum(np.log(r_f[:-1] + 1e-300) - np.log(r_b[1:] + 1e-300))])
    pi = np.exp(logw - logw.max()); pi /= pi.sum()
    n_mode = int(np.argmax(pi))
    rng = np.random.default_rng(0)
    ends = [d_fast.run([(1e-3, v)], n0=n_mode, rng=rng, record_events=False)["seg_end_n"][0] for _ in range(300)]
    assert abs(np.mean(np.array(ends) == n_mode) - pi[n_mode]) < 0.08


def test_cryogenic_hook_slows_relaxation():
    warm = ECMDevice(ECMParams(t0=300.0)).pulse(2.0, 1e-6, t_after=1e-3, rng=4)
    cold = ECMDevice(ECMParams(t0=200.0)).pulse(2.0, 1e-6, t_after=1e-3, rng=4)
    if cold["switched"]:
        assert not np.isfinite(cold["relaxation"]) or cold["relaxation"] > warm["relaxation"]


def test_ou_series_stats():
    x = ou_series(20000, 1.0, 0.1, theta=0.55, rng=0)
    z = np.log(x)
    assert np.std(z) == pytest.approx(0.1, rel=0.05)
    phi = np.sum((z[1:] - z.mean()) * (z[:-1] - z.mean())) / np.sum((z[:-1] - z.mean()) ** 2)
    assert 1 - phi == pytest.approx(0.55, abs=0.03)


def test_calibrated_params_file_if_present():
    f = Path(__file__).resolve().parents[1] / "data" / "processed" / "hbn_params.json"
    if not f.exists():
        pytest.skip("run scripts/calibrate_hbn.py first")
    rep = json.loads(f.read_text())
    s = rep["simulated"]
    assert s["v_th_mean"] == pytest.approx(0.96, abs=0.1)
    assert s["v_hold_mean"] == pytest.approx(0.20, abs=0.08)
    assert s["t0_s"][2] > s["t0_s"][0]


# ---- step 1b: neck growth and series-resistor circuit -------------------------
NECK = ECMParams(ea=0.95, eb=0.30, alpha=0.82, d_close=0.40, e_neck=0.36, alpha_neck=0.09,
                 m_max=200, eta=3.2e-7, r_series=0.94e6, i_cc=np.inf)


def test_series_resistor_operating_point():
    d = ECMDevice(NECK)
    k = NECK.n_hops
    i, v_dev = d.operating_point(k, 2.0)
    assert i == pytest.approx(2.0 / (d.resistance(k) + NECK.r_series))
    assert v_dev + i * NECK.r_series == pytest.approx(2.0)


def test_neck_lowers_resistance():
    d = ECMDevice(NECK)
    k = NECK.n_hops
    assert d.resistance(k + 4) == pytest.approx(d.resistance(k) / 5, rel=1e-3)


def test_relaxation_grows_with_pulse_width():
    d = ECMDevice(NECK)
    rng = np.random.default_rng(0)
    t0 = [np.nanmedian([d.pulse(2.0, w, t_after=20e-6, rng=rng)["relaxation"] for _ in range(40)])
          for w in (0.5e-6, 2e-6)]
    assert t0[1] > 2 * t0[0]


def test_on_current_rises_during_pulse():
    d = ECMDevice(NECK)
    rng = np.random.default_rng(1)
    r = [d.pulse(2.0, 2e-6, t_after=0, rng=rng) for _ in range(30)]
    assert np.nanmedian([x["i_end"] for x in r]) > np.nanmedian([x["i_on"] for x in r])


def test_no_neck_reduces_to_step1():
    p = ECMParams(m_max=1)
    assert p.k_max == p.n_hops


def test_params_roundtrip_inf():
    assert ECMParams.from_dict(NECK.to_dict()) == NECK


# ---- step 2: MoS2 physics (vacancy pathways, Gibbs-Thomson, deposition overpotential) ----
MOS2 = ECMParams(ea=0.70, alpha=2.19, eb=0.34, e_neck=0.92, alpha_neck=1.43, d_close=0.10, r_tip=2.0,
                 c_vac=0.085, de_pristine=0.3, e_gt=0.44, v_dep=0.25, v_dep_w=0.05, n_hops=8,
                 r_leak=5e7, eta=3.2e-7, m_max=3000, i_cc=1e-3)


def test_r_tip_zero_is_old_field_law():
    p = ECMParams(alpha=0.8, d_close=0.4)
    d = ECMDevice(p)
    k = np.arange(p.k_max + 1)
    rf, _ = d.rates(k, 0.5)
    kt = 8.617333262e-5 * 300.0
    du = 0.8 * d.operating_point(k, 0.5)[1] / d.gap(k)
    expect = p.nu0 * np.exp(-np.maximum(p.ea - du, 0) / (kt + 8.617333262e-5 * p.r_th
                                                         * np.abs(np.prod(d.operating_point(k, 0.5), axis=0))))
    assert np.allclose(rf[:-1], expect[:-1], rtol=1e-9)


def test_negative_bias_never_grows_neck():
    d = ECMDevice(MOS2)
    k = np.arange(MOS2.n_hops, MOS2.k_max)
    rf, _ = d.rates(k, -0.3, np.inf)
    assert np.all(rf == 0)


def test_gibbs_thomson_thin_necks_dissolve_faster():
    d = ECMDevice(MOS2.with_(neck_lin=100))
    _, rb = d.rates(np.array([MOS2.n_hops + 1, MOS2.n_hops + 50]), 0.0)
    assert rb[0] > 100 * rb[1]


def test_vacancy_factor_scales_all_ion_rates():
    hi, lo = ECMDevice(MOS2), ECMDevice(MOS2.with_(c_vac=1e-3))
    k = np.arange(MOS2.k_max + 1)
    _, rb_h = hi.rates(k, 0.0)
    _, rb_l = lo.rates(k, 0.0)
    ratio = rb_h[1:MOS2.n_hops] / rb_l[1:MOS2.n_hops]
    assert np.allclose(ratio, ratio[0]) and ratio[0] > 10


def test_mfpt_matches_ssa():
    d = ECMDevice(MOS2)
    k0 = MOS2.n_hops + 10
    mf = d.mfpt_down(0.0, k0, d.k_off())
    rng = np.random.default_rng(0)
    ts = []
    for _ in range(150):
        out = d.run([(50 * mf, 0.0)], n0=k0, rng=rng)
        off = d.resistance(out["ev_n"]) > d.r_on_threshold()
        ts.append(out["ev_t"][off][0])
    assert np.mean(ts) == pytest.approx(mf, rel=0.15)


def test_compliance_sets_on_resistance():
    d = ECMDevice(MOS2)
    r = [d.bipolar_sweep(i_cc_set=icc, v_neg=-0.01, rng=1) for icc in (1e-4, 1e-3)]
    vc = [d.resistance(x["k_after_set"]) * icc for x, icc in zip(r, (1e-4, 1e-3))]
    assert all(0.15 < v < 0.45 for v in vc)


def test_retention_grows_with_compliance():
    d = ECMDevice(MOS2)
    ret = []
    for icc in (1e-5, 1e-4, 1e-3):
        x = d.bipolar_sweep(i_cc_set=icc, v_neg=-0.01, rng=2)
        k = x["k_after_set"]
        ret.append(d.retention(k, 0.0) if d.resistance(k) < d.r_on_threshold() else 0.0)
    assert ret[0] < 1e-3 < ret[1] < ret[2]
    assert ret[2] > 5000.0
