"""Stochastic compact model of an electrochemical-metallization (Ag filament) memristor.

Physical picture (one weak spot of the device)
-----------------------------------------------
Silver from the active electrode has formed a filament through most of the
switching layer. Two things can change:

1. The gap between the filament tip and the inert electrode (``n_hops`` steps
   of length ``a``). Forward hops close it, backward hops reopen it.
2. Once the gap is at its minimum ``d_close`` (filament "connected"), the neck
   thickens: Ag ions carried by the current add atoms to the contact (``m`` =
   atoms in the contact cross-section). Each atom is one more parallel
   tunnelling channel, so resistance falls as R/m. Before the gap can reopen
   the neck has to dissolve.

Rates (1/s), with dU = alpha * V_dev / (gap + r_tip) (eV; alpha, gap, r_tip in nm).
The field at an atomically sharp tip ~ V/gap for a wide gap but saturates near
V/r_tip when the gap closes (sphere-plane geometry); r_tip = 0 gives V/gap.
    gap closing   f * nu0 * exp(-max(Ea - dU, 0) / kT)
    gap opening   f * nu0 * exp(-max(Eb + dU, 0) / kT)
    neck growth   eta * max(I, 0) / q * S(V_dev)          (Ag+ supplied by the anode)
    neck loss     f * nu0 * exp(-max(En(m) + alpha_n * V_dev / gap, 0) / kT)

    En(m) = En - e_gt / sqrt(m)      Gibbs-Thomson: a thin neck (high curvature)
                                     has a higher chemical potential and dissolves
                                     faster. e_gt = 0 switches this off.
    S(V)  = 1 - exp(-max(V - v_dep, 0) / v_dep_w)
                                     deposition needs an overpotential; v_dep = None
                                     gives S = 1 (pure Faradaic growth). Under a
                                     current limit this makes the ON state settle at
                                     V_dev ~ v_dep, i.e. R_on ~ V_C / I_cc (Ielmini).
    f = c + (1 - c) exp(-dE_p / kT)  pathway factor: ions move mostly through
                                     vacancy-related pathways (fraction c, e.g. S
                                     vacancies in MoS2); paths without a vacancy cost
                                     dE_p more. c_vac = None gives f = 1.

Electrical:
    R_device = [R0 * exp(gap / lam) / m] || R_leak,  R0 = h/2e^2, lam from Simmons
    circuit  = source -> r_series -> device, active current limit i_cc
Thermal:  T = T0 + (R_th / m) * |I * V_dev|   (a thicker neck conducts heat away)

Large necks: states with m > neck_lin are grouped on a geometric grid (ratio
neck_ratio). A step between levels m_j -> m_j+1 needs (m_j+1 - m_j) atoms, so
its rate is the per-atom rate divided by that number (mean-time preserving).

Simulation: exact Gillespie SSA for piecewise-constant voltage; groups of states
exchanging very fast in both directions are treated as locally equilibrated.
Exact mean first-passage times (``mfpt_down``) give long retention times.

Units: SI for time, voltage, current, resistance, temperature; eV; nm.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from functools import lru_cache

import numpy as np

K_B_EV = 8.617333262e-5  # Boltzmann constant, eV/K
R_QUANTUM = 12906.4037  # h / 2e^2, Ohm
HBAR = 1.054571817e-34
M_E = 9.1093837015e-31
Q_E = 1.602176634e-19


def simmons_decay_length_nm(barrier_ev: float) -> float:
    """Tunnelling decay length lam (nm) for R ~ exp(x/lam): lam = hbar / (2 sqrt(2 m phi))."""
    kappa = np.sqrt(2.0 * M_E * barrier_ev * Q_E) / HBAR  # 1/m
    return 1e9 / (2.0 * kappa)


@lru_cache(maxsize=64)
def neck_levels(m_max: int, neck_lin: int, neck_ratio: float) -> tuple:
    """Neck sizes represented in the chain: every atom up to neck_lin, then geometric."""
    lv = list(range(1, min(m_max, neck_lin) + 1))
    m = float(lv[-1])
    while lv[-1] < m_max:
        m = max(m * neck_ratio, lv[-1] + 1)
        lv.append(int(min(round(m), m_max)))
    return tuple(lv)


@dataclass(frozen=True)
class ECMParams:
    # energies (eV)
    ea: float = 1.0  # gap-closing hop barrier
    eb: float = 0.33  # gap-opening (dissolution) hop barrier
    e_neck: float | None = None  # neck-atom dissolution barrier for a large neck (None -> eb)
    e_gt: float = 0.0  # Gibbs-Thomson destabilisation of a 1-atom neck: En(m) = En - e_gt/sqrt(m)
    # geometry (nm)
    alpha: float = 0.80  # field coupling: dU = alpha * V_dev / gap
    alpha_neck: float | None = None  # field coupling of neck-atom dissolution (None -> alpha)
    r_tip: float = 0.0  # field saturation length (tip radius), nm; 0 = field ~ V/gap
    n_hops: int = 9  # hops from the remnant gap to the connected state
    d_close: float = 0.15  # tunnel gap left when connected
    a: float = 0.25  # hop length (~Ag-Ag spacing)
    tunnel_barrier: float = 1.0  # eV, sets lam via Simmons
    # neck growth
    m_max: int = 1  # max neck atoms (1 = no thickening, the step-1 model)
    eta: float = 0.0  # Ag atoms deposited at the neck per electron
    v_dep: float | None = None  # deposition overpotential (V); None = no threshold
    v_dep_w: float = 0.05  # width of the deposition onset (V)
    neck_lin: int = 30  # atom-by-atom neck states up to this size
    neck_ratio: float = 1.1  # geometric grid above neck_lin
    # ion pathways (vacancies)
    c_vac: float | None = None  # fraction of pathways through vacancies (None = factor 1)
    de_pristine: float = 0.3  # extra barrier on vacancy-free pathways (eV)
    # electrical
    r0: float = R_QUANTUM  # single-channel contact resistance at zero gap
    r_leak: float = 17.8e9  # leakage through the film (HRS), Ohm
    r_series: float = 0.0  # external series resistor, Ohm
    i_cc: float = 1e-6  # active compliance current, A (np.inf = none)
    # thermal
    t0: float = 300.0  # ambient temperature, K
    r_th: float = 1e7  # thermal resistance of a one-atom filament, K/W (divided by m)
    # kinetics
    nu0: float = 1e13  # attempt frequency, Hz
    # numerics
    fast_threshold: float = 200.0  # hops per remaining segment time above which a pair is "fast"

    @property
    def lam(self) -> float:
        return simmons_decay_length_nm(self.tunnel_barrier)

    @property
    def n_max(self) -> int:
        """Index of the connected state with a single-atom neck."""
        return self.n_hops

    @property
    def levels(self) -> np.ndarray:
        return np.array(neck_levels(self.m_max, self.neck_lin, self.neck_ratio))

    @property
    def k_max(self) -> int:
        return self.n_hops + len(neck_levels(self.m_max, self.neck_lin, self.neck_ratio)) - 1

    @property
    def x_res(self) -> float:
        """Remnant gap after full dissolution (nm)."""
        return self.d_close + self.n_hops * self.a

    @property
    def an(self) -> float:
        return self.alpha if self.alpha_neck is None else self.alpha_neck

    @property
    def en(self) -> float:
        return self.eb if self.e_neck is None else self.e_neck

    def with_(self, **kw) -> ECMParams:
        return replace(self, **kw)

    def to_dict(self) -> dict:
        d = asdict(self)
        if np.isinf(d["i_cc"]):
            d["i_cc"] = "inf"
        return d

    @classmethod
    def from_dict(cls, d: dict) -> ECMParams:
        d = dict(d)
        if d.get("i_cc") == "inf":
            d["i_cc"] = np.inf
        return cls(**d)


class ECMDevice:
    """Chain-state Ag-filament memristor (gap hops, then neck thickening)."""

    def __init__(self, params: ECMParams | None = None):
        self.p = params or ECMParams()
        p = self.p
        lv = p.levels
        self._m = np.concatenate([np.ones(p.n_hops), lv]).astype(float)  # neck size per state
        dm = np.diff(lv).astype(float)
        self._dm_up = np.concatenate([np.ones(p.n_hops), dm, [1.0]])  # atoms needed to go up
        self._dm_dn = np.concatenate([np.ones(p.n_hops + 1), dm])  # atoms lost going down

    # ---- static characteristics -----------------------------------------
    def gap(self, k):
        p = self.p
        return p.d_close + np.maximum(p.n_hops - np.asarray(k), 0) * p.a

    def neck(self, k):
        return self._m[np.asarray(k)]

    def resistance(self, k):
        """Device resistance (Ohm): m tunnelling channels in parallel with film leakage."""
        p = self.p
        r_gap = p.r0 * np.exp(self.gap(k) / p.lam) / self.neck(k)
        return 1.0 / (1.0 / r_gap + 1.0 / p.r_leak)

    def operating_point(self, k, v_applied, i_cc=None):
        """(current, device voltage) for source -> r_series -> device, with active limit i_cc."""
        p = self.p
        i_cc = p.i_cc if i_cc is None else i_cc
        r = self.resistance(k)
        i = np.clip(v_applied / (r + p.r_series), -i_cc, i_cc)
        return i, i * r

    def rates(self, k_all, v_applied, i_cc=None):
        """Forward (closing / thickening) and backward (opening / thinning) rates, 1/s."""
        p = self.p
        k_all = np.asarray(k_all)
        m = self.neck(k_all)
        i, v_dev = self.operating_point(k_all, v_applied, i_cc)
        kt = K_B_EV * (p.t0 + p.r_th / m * np.abs(i * v_dev))
        f = 1.0 if p.c_vac is None else p.c_vac + (1.0 - p.c_vac) * np.exp(-p.de_pristine / kt)
        g = np.maximum(self.gap(k_all), 0.05) + p.r_tip
        du = p.alpha * v_dev / g
        in_gap = k_all < p.n_hops
        grow = p.eta * np.maximum(i, 0.0) / Q_E
        if p.v_dep is not None:
            grow = grow * (1.0 - np.exp(-np.maximum(v_dev - p.v_dep, 0.0) / p.v_dep_w))
        r_f = np.where(in_gap,
                       f * p.nu0 * np.exp(-np.maximum(p.ea - du, 0.0) / kt),
                       grow / self._dm_up[k_all])
        r_f = np.where(k_all < p.k_max, r_f, 0.0)
        gap_side = k_all <= p.n_hops
        e_neck = p.en - p.e_gt / np.sqrt(m) + p.an * v_dev / g
        e_back = np.where(gap_side, p.eb + du, e_neck)
        r_b = f * p.nu0 * np.exp(-np.maximum(e_back, 0.0) / kt) / self._dm_dn[k_all]
        r_b = np.where(k_all > 0, r_b, 0.0)
        return r_f, r_b

    # ---- stochastic simulation ------------------------------------------
    def run(self, segments, n0=0, rng=None, record_events=True):
        """Simulate a piecewise-constant waveform.

        segments: sequence of (duration_s, voltage_V) or (duration_s, voltage_V, i_cc_A)
        Returns dict with
          seg_end_n   state at the end of each segment
          ev_t, ev_n  hop events (time, new state) when record_events

        When events are recorded, an equilibrated basin is never allowed to span the
        ON/OFF boundary, so every threshold crossing is an exact, timed event
        (first-passage times stay correct). Sweeps without events skip this.
        """
        rng = np.random.default_rng(rng)
        p = self.p
        states = np.arange(p.k_max + 1)
        split = self.k_off() if record_events else -1  # pair (split, split+1) is never lumped
        n = int(n0)
        t = 0.0
        seg_end_n = np.empty(len(segments), dtype=int)
        ev_t, ev_n = [], []
        for s, seg in enumerate(segments):
            dur, v = seg[0], seg[1]
            icc = seg[2] if len(seg) > 2 else None
            t_end = t + dur
            r_f, r_b = self.rates(states, v, icc)
            while True:
                remaining = t_end - t
                if remaining <= 0:
                    break
                fast = (r_f[:-1] * remaining > p.fast_threshold) & (r_b[1:] * remaining > p.fast_threshold)
                lo, hi = n, n
                while lo > 0 and fast[lo - 1] and lo - 1 != split:
                    lo -= 1
                while hi < p.k_max and fast[hi] and hi != split:
                    hi += 1
                if lo == hi:  # exact single-event step
                    rf, rb = r_f[n], r_b[n]
                    tot = rf + rb
                    if tot <= 1e-250:
                        break
                    tau = rng.exponential(1.0 / tot)
                    if t + tau >= t_end:
                        break
                    t += tau
                    n += 1 if rng.random() < rf / tot else -1
                    if record_events:
                        ev_t.append(t)
                        ev_n.append(n)
                else:  # locally equilibrated basin [lo, hi]
                    k = np.arange(lo, hi + 1)
                    logw = np.concatenate([[0.0], np.cumsum(np.log(r_f[lo:hi]) - np.log(r_b[lo + 1:hi + 1]))])
                    w = np.exp(logw - logw.max())
                    pi = w / w.sum()
                    out_hi = pi[-1] * r_f[hi]
                    out_lo = pi[0] * r_b[lo]
                    lam_out = out_hi + out_lo
                    tau = rng.exponential(1.0 / lam_out) if lam_out > 1e-250 else np.inf
                    if t + tau >= t_end:
                        n = int(rng.choice(k, p=pi))
                        t = t_end
                        if record_events:
                            ev_t.append(t)
                            ev_n.append(n)
                        break
                    t += tau
                    n = hi + 1 if rng.random() < out_hi / lam_out else lo - 1
                    if record_events:
                        ev_t.append(t)
                        ev_n.append(n)
            t = t_end
            seg_end_n[s] = n
        return {"seg_end_n": seg_end_n, "ev_t": np.array(ev_t), "ev_n": np.array(ev_n, dtype=int)}

    @staticmethod
    def state_at(out, t, n0=0):
        """State at time t from a run() result with recorded events."""
        idx = np.searchsorted(out["ev_t"], t, side="right") - 1
        return n0 if idx < 0 else int(out["ev_n"][idx])

    # ---- exact mean first-passage times (constant bias) ---------------------
    def mfpt_down(self, v, k_start, k_target, i_cc=None):
        """Mean time (s) to first reach state k_target < k_start at constant bias v.
        Birth-death chain with a reflecting top: tau_i (i -> i-1) = (1 + f_i tau_{i+1}) / b_i."""
        r_f, r_b = self.rates(np.arange(self.p.k_max + 1), v, i_cc)
        tau = np.zeros(self.p.k_max + 2)
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            for i in range(self.p.k_max, k_target, -1):
                tau[i] = (1.0 + r_f[i] * tau[i + 1]) / r_b[i] if r_b[i] > 0 else np.inf
            return float(np.sum(tau[k_target + 1:k_start + 1]))

    def k_off(self):
        """Highest state that still counts as OFF."""
        r = self.resistance(np.arange(self.p.k_max + 1))
        return int(np.max(np.nonzero(r > self.r_on_threshold())[0]))

    def retention(self, k_start, v_read=0.0, i_cc=None):
        """Mean time for an ON state k_start to fall back to OFF at the read bias."""
        return self.mfpt_down(v_read, k_start, self.k_off(), i_cc)

    # ---- standard experiments ------------------------------------------------
    def r_on_threshold(self):
        """ON if R is below the geometric mean of the fully open and just-connected states."""
        return np.sqrt(self.resistance(0) * self.resistance(self.p.n_hops))

    def dc_sweep(self, v_max=1.6, v_step=0.01, t_step=10e-3, n0=0, rng=None):
        """Triangular DC sweep 0 -> v_max -> 0 (parameter analyser, uses i_cc).

        Returns voltages, currents (end of each step), V_th, V_hold, final state.
        V_th: first up-sweep voltage where the device is ON.
        V_hold: last down-sweep voltage at which it is still ON.
        """
        up = np.arange(v_step, v_max + v_step / 2, v_step)
        down = up[::-1][1:]
        volts = np.concatenate([up, down, [0.0]])
        out = self.run([(t_step, v) for v in volts], n0=n0, rng=rng, record_events=False)
        n_end = out["seg_end_n"]
        i, _ = self.operating_point(n_end, volts)
        on = self.resistance(n_end) < self.r_on_threshold()
        n_up = len(up)
        v_th = volts[:n_up][on[:n_up]][0] if on[:n_up].any() else np.nan
        on_down = on[n_up:-1]
        if np.isnan(v_th):
            v_hold = np.nan
        elif on_down.all():
            v_hold = 0.0
        else:
            first_off = np.argmax(~on_down)
            v_hold = volts[n_up:-1][first_off - 1] if first_off > 0 else volts[n_up - 1]
        return {"v": volts, "i": i, "v_th": v_th, "v_hold": v_hold, "n_final": int(n_end[-1])}

    def bipolar_sweep(self, v_pos=0.8, v_neg=-1.0, i_cc_set=1e-3, i_cc_reset=np.inf,
                      v_step=0.01, t_step=10e-3, n0=0, rng=None):
        """Bipolar DC sweep 0 -> v_pos -> 0 (limit i_cc_set) -> v_neg -> 0 (limit i_cc_reset).

        Returns v, i, v_set (first ON, positive branch), on_at_zero (still ON after the
        positive branch = non-volatile), v_reset (first OFF on the negative branch, < 0),
        k_after_set (state at the end of the positive branch), final state.
        """
        up = np.arange(v_step, v_pos + v_step / 2, v_step)
        dn = up[::-1][1:]
        neg = np.arange(-v_step, v_neg - v_step / 2, -v_step)
        back = neg[::-1][1:]
        volts = np.concatenate([up, dn, [0.0], neg, back, [0.0]])
        iccs = np.concatenate([np.full(len(up) + len(dn) + 1, i_cc_set),
                               np.full(len(neg) + len(back) + 1, i_cc_reset)])
        out = self.run([(t_step, v, c) for v, c in zip(volts, iccs)], n0=n0, rng=rng, record_events=False)
        k = out["seg_end_n"]
        i = np.array([self.operating_point(kk, vv, cc)[0] for kk, vv, cc in zip(k, volts, iccs)])
        on = self.resistance(k) < self.r_on_threshold()
        n_pos = len(up) + len(dn) + 1
        v_set = volts[:len(up)][on[:len(up)]][0] if on[:len(up)].any() else np.nan
        on_at_zero = bool(on[n_pos - 1])
        v_reset = np.nan
        if on_at_zero:
            seg = slice(n_pos, n_pos + len(neg))
            off = ~on[seg]
            if off.any():
                v_reset = volts[seg][np.argmax(off)]
        return {"v": volts, "i": i, "v_set": v_set, "on_at_zero": on_at_zero, "v_reset": v_reset,
                "k_after_set": int(k[n_pos - 1]), "n_final": int(k[-1])}

    def pulse(self, v_pulse, width, t_after=5e-6, v_read=0.0, n0=0, rng=None, t_settle=50e-9):
        """Single rectangular pulse.

        Returns switched, delay (pulse start -> ON), relaxation (pulse end -> OFF),
        i_on (current t_settle after switching), i_end (current at pulse end),
        m_end (neck atoms at pulse end).
        """
        out = self.run([(width, v_pulse), (t_after, v_read)], n0=n0, rng=rng)
        ev_t, ev_n = out["ev_t"], out["ev_n"]
        thr = self.r_on_threshold()
        on_ev = self.resistance(ev_n) < thr if ev_n.size else np.array([], bool)
        res = {"switched": False, "delay": np.nan, "relaxation": np.nan,
               "i_on": np.nan, "i_end": np.nan, "m_end": np.nan}
        in_pulse = ev_t < width
        if not np.any(on_ev & in_pulse):
            return res
        delay = ev_t[on_ev & in_pulse][0]
        k_end = self.state_at(out, np.nextafter(width, 0), n0)
        res.update(switched=True, delay=delay, m_end=int(self.neck(k_end)),
                   i_end=float(self.operating_point(k_end, v_pulse)[0]))
        k_on = self.state_at(out, min(delay + t_settle, np.nextafter(width, 0)), n0)
        res["i_on"] = float(self.operating_point(k_on, v_pulse)[0])
        if self.resistance(k_end) < thr:
            after = (ev_t >= width) & (~on_ev)
            res["relaxation"] = ev_t[after][0] - width if after.any() else np.inf
        return res

    def switching_probability(self, v_pulse, width, trials=200, rng=None):
        rng = np.random.default_rng(rng)
        hits = sum(self.pulse(v_pulse, width, t_after=0.0, rng=rng)["switched"] for _ in range(trials))
        return hits / trials


def ou_series(n, mean, rel_sigma, theta=0.55, rng=None):
    """Cycle-to-cycle Ornstein-Uhlenbeck series (Song et al. 2024 form), returned as
    multiplicative factors around ``mean`` with stationary relative spread ``rel_sigma``."""
    rng = np.random.default_rng(rng)
    phi = 1.0 - theta
    step_sigma = rel_sigma * np.sqrt(1.0 - phi**2)
    z = np.empty(n)
    z[0] = rng.normal(0.0, rel_sigma)
    for k in range(1, n):
        z[k] = phi * z[k - 1] + rng.normal(0.0, step_sigma)
    return mean * np.exp(z - rel_sigma**2 / 2)


def ou_offsets(n, sigma, theta=0.55, rng=None):
    """Additive zero-mean OU offsets with stationary std ``sigma`` and reversion ``theta``."""
    rng = np.random.default_rng(rng)
    phi = 1.0 - theta
    z = np.empty(n)
    z[0] = rng.normal(0.0, sigma)
    for k in range(1, n):
        z[k] = phi * z[k - 1] + rng.normal(0.0, sigma * np.sqrt(1.0 - phi**2))
    return z
