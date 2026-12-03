"""
How each site is sampled inside one replica (constant_ph_utils.sampling), at
function level: hand-worked cases of every count, the autocorrelation time
against series whose τ is known exactly, and every field against the
independent reference (tests/reference.py) on synthetic replicas with memory.
"""

import math

import numpy as np
import pytest

import constant_ph_utils as cph
from tests import reference as ref
from tests.synth import basic_rows, generate, table_rows

RTOL = 1e-10


def single(lam, dt=100.0, t0=0.0):
    """A single-site replica (coordinate 1) as a mapping, frames every dt ps."""
    lam = np.asarray(lam, dtype=float)
    return {1: np.column_stack([t0 + dt * np.arange(lam.size), lam])}


def histidine(states, dt=100.0):
    """A three-state histidine (coordinates 1-3) from states 1, 2, 3 or 0 (none on)."""
    lam = np.zeros((3, len(states)))
    for i, s in enumerate(states):
        if s:
            lam[s - 1, i] = 0.97
        lam[:, i] += 0.01 if s else 1 / 3
    t = dt * np.arange(len(states))
    return {c + 1: np.column_stack([t, lam[c]]) for c in range(3)}


def markov(rng, n, tau, p=0.5):
    """0/1 two-state Markov chain with stationary mean p and τ = (1 + r) / (2 (1 - r))."""
    r = (2 * tau - 1) / (2 * tau + 1)
    leave = ((1 - r) * p, (1 - r) * (1 - p))          # from 0, from 1
    u = rng.random(n)
    x = np.empty(n)
    s = int(rng.random() < p)
    for i in range(n):
        x[i] = s
        if u[i] < leave[s]:
            s = 1 - s
    return x


# ------------------------------------------------------------ hand cases ---

def test_counts_of_a_single_site():
    """
    λ = .1 .5 .1 .9 .5 .5 .95 .1 every 100 ps: states P U P D U U D P, so 5
    assigned frames, 2 changes (P->D, D->P; the unassigned frames are
    skipped), starting protonated. Carrying the last state through unassigned
    frames: P P P D D D D P, 0.4 ns in each state, the longest stay 4 of 8
    frames. Halves: P U P D (2/3 protonated) and U U D P (1/2).
    """
    s = cph.replica_sampling((1,), single([.1, .5, .1, .9, .5, .5, .95, .1]))
    assert list(cph.site_states((1,), single([.1, .5, .1, .9, .5, .5, .95, .1]))) == \
        [1, -1, 1, 0, -1, -1, 0, 1]
    assert (s.n_frames, s.n_assigned, s.unassigned_share) == (8, 5, 3 / 8)
    assert (s.dt_ps, s.window_ns, s.start_state) == (100.0, 0.8, 1)
    assert (s.transitions, s.transitions_100ps, s.tautomer_transitions) == (2, 2, None)
    assert (s.time_protonated_ns, s.time_deprotonated_ns) == (pytest.approx(0.4), pytest.approx(0.4))
    assert s.longest_dwell_share == 0.5
    assert (s.proton_first_half, s.proton_second_half) == (pytest.approx(2 / 3), 0.5)


def test_thresholds_are_strict():
    """λ exactly 0.2 or 0.8 is unassigned (eq 18)."""
    states = cph.site_states((1,), single([0.2, 0.8, 0.1999, 0.8001]))
    assert list(states) == [-1, -1, 1, 0]


def test_start_is_the_first_assigned_frame():
    """
    The start state is that of the first assigned frame, not of frame 0; the
    frames before it are in no state.
    """
    s = cph.replica_sampling((1,), single([0.5, 0.5, 0.9, 0.1]))
    assert s.start_state == 0 and s.transitions == 1
    assert (s.time_protonated_ns, s.time_deprotonated_ns) == (0.1, 0.1)
    assert s.longest_dwell_share == 0.25


def test_histidine_tautomers_are_not_protonation_changes():
    """
    A histidine P, D2, D3, U, P: 2 changes of protonation (P->D2, D3->P) and 1
    of tautomer (D2->D3), which leaves the protonated fraction unchanged. A
    frame with two states on cannot happen when the λ sum to 1, and is not
    assigned.
    """
    s = cph.replica_sampling((1, 2, 3), histidine([1, 2, 3, 0, 1]))
    assert (s.transitions, s.tautomer_transitions, s.start_state) == (2, 1, 1)
    assert (s.n_assigned, s.time_protonated_ns, s.time_deprotonated_ns) == \
        (4, pytest.approx(0.2), pytest.approx(0.3))
    two_on = histidine([1, 2])
    two_on[3][1, 1] = 0.95                               # states 2 and 3 on in frame 1
    assert list(cph.site_states((1, 2, 3), two_on)) == [1, -1]


def test_no_assigned_frame_and_no_change():
    """
    With no assigned frame, nothing is defined (NaN or None), and nothing is
    counted. A site that never changes state has no τ: the series holds no
    information on its memory, so τ, N_eff and the reliability flag are
    undefined, not made up.
    """
    s = cph.replica_sampling((1,), single([0.5] * 6))
    assert (s.n_assigned, s.start_state, s.transitions, s.tau_reliable) == (0, None, 0, None)
    for name in ("longest_dwell_share", "proton_first_half", "proton_second_half",
                 "tau_ns", "n_eff_tau"):
        assert math.isnan(getattr(s, name)), name
    assert (s.time_protonated_ns, s.time_deprotonated_ns) == (0.0, 0.0)

    s = cph.replica_sampling((1,), single([0.05] * 6))
    assert (s.start_state, s.transitions, s.longest_dwell_share) == (1, 0, 1.0)
    assert math.isnan(s.tau_ns) and math.isnan(s.n_eff_tau) and s.tau_reliable is None


def test_changes_at_100_ps_compare_output_intervals():
    """
    The changes are also counted over the frames at every 100 ps: the same
    as all frames for λ written every 100 ps or for stays of 100 ps, none for
    stays of 50 ps that the 100-ps frames all catch in one state, and
    undefined when λ was written less often.
    """
    rng = np.random.default_rng(5)
    lam = np.where(rng.random(400) < 0.5, 0.05, 0.95)
    s = cph.replica_sampling((1,), single(lam, dt=100.0))
    assert s.transitions_100ps == s.transitions > 100
    # every 1 ps, 50 frames per state: 99 changes, none seen at 0, 100, 200 ... ps
    flip = np.tile(np.r_[np.full(50, 0.05), np.full(50, 0.95)], 50)
    s = cph.replica_sampling((1,), single(flip, dt=1.0))
    assert (s.transitions, s.transitions_100ps) == (99, 0)
    # every 1 ps, 100 frames per state: each 100-ps frame is in the next stay
    slow = np.tile(np.r_[np.full(100, 0.05), np.full(100, 0.95)], 25)
    s = cph.replica_sampling((1,), single(slow, dt=1.0))
    assert (s.transitions, s.transitions_100ps) == (49, 49)
    assert cph.replica_sampling((1,), single(lam, dt=200.0)).transitions_100ps is None


def test_tau_is_converted_with_the_time_per_assigned_frame():
    """
    τ (in assigned frames) is converted to ns with window / assigned frames,
    so that unassigned frames do not shorten it: with every other frame
    unassigned, an assigned frame stands for 2 dt.
    """
    rng = np.random.default_rng(6)
    x = markov(rng, 4000, tau=10.0)
    lam = np.full(8000, 0.5)
    lam[::2] = np.where(x == 1, 0.05, 0.95)
    s = cph.replica_sampling((1,), single(lam, dt=10.0))
    tau, _ = cph.integrated_autocorrelation_time(x)
    assert s.tau_ns == pytest.approx(tau * 2 * 10.0 / 1000, rel=1e-12)
    assert s.n_eff_tau == pytest.approx(4000 / (2 * tau), rel=1e-12)


# ------------------------------------------- τ against known answers ---

def test_markov_tau_is_recovered_in_long_series_and_low_in_short_ones():
    """
    A two-state Markov chain has τ = (1 + r) / (2 (1 - r)) exactly. Over 1000 τ
    the estimate is within its sampling error (about 15 % here); over 10 τ it
    is biased low, as expected of any estimator from a short series.
    """
    rng = np.random.default_rng(7)
    tau = 20.0
    long = [cph.integrated_autocorrelation_time(markov(rng, 20000, tau))[0] for _ in range(9)]
    assert np.median(long) == pytest.approx(tau, rel=0.10)
    assert all(abs(t / tau - 1) < 0.45 for t in long)
    short = [cph.integrated_autocorrelation_time(markov(rng, 200, tau))[0] for _ in range(200)]
    assert np.nanmedian(short) < 0.85 * tau


def test_ar1_tau():
    """AR(1), x_t = φ x_{t-1} + ε_t, has τ = (1 + φ) / (2 (1 - φ)): 9.5 for φ = 0.9."""
    rng = np.random.default_rng(8)
    phi, n = 0.9, 200000
    eps = rng.normal(size=n)
    x = np.empty(n)
    x[0] = eps[0] / math.sqrt(1 - phi ** 2)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + eps[i]
    tau, tau_sokal = cph.integrated_autocorrelation_time(x)
    assert tau == pytest.approx(9.5, rel=0.10) and tau_sokal == pytest.approx(9.5, rel=0.10)


def test_long_markov_series_is_reliable():
    """A Markov site sampled over 1000 τ: τ reliable, and Geyer agrees with Sokal."""
    rng = np.random.default_rng(9)
    x = markov(rng, 20000, tau=20.0, p=0.3)
    s = cph.replica_sampling((1,), single(np.where(x == 1, 0.05, 0.95), dt=1.0))
    assert s.tau_reliable is True
    assert s.tau_ns == pytest.approx(0.020, rel=0.3) and s.proton_first_half == pytest.approx(0.3, abs=0.05)


def test_slow_hidden_mode_shows_in_tau():
    """
    A site that flips fast (τ = 5 frames) but is protonated 75 % of the time in
    one conformation and 25 % in another, between which it moves only every
    5000 frames, changes state hundreds of times. Its τ is not that of the
    flips: with three conformation changes it is over 20 times longer, and
    with one it is marked as not reliable. (Neither result measures the
    uncertainty that the few conformation changes leave: only replicas can.)
    """
    rng = np.random.default_rng(10)
    for rooms in ((0.75, 0.25, 0.75, 0.25), (0.75, 0.25)):
        x = np.concatenate([markov(rng, 5000, tau=5.0, p=p) for p in rooms])
        s = cph.replica_sampling((1,), single(np.where(x == 1, 0.05, 0.95), dt=1.0))
        assert s.transitions > 250 * len(rooms)
        if len(rooms) == 4:
            assert s.tau_ns * 1000 > 20 * 5.0
        else:
            assert s.tau_reliable is False


def test_estimators_match_the_reference_definitions():
    """FFT autocovariance, Geyer's sequences and Sokal's window equal the direct definitions."""
    rng = np.random.default_rng(11)
    for x in (markov(rng, 3000, 15.0), markov(rng, 501, 3.0, p=0.1),
              np.r_[np.zeros(400), np.ones(100)], np.array([0.0, 1.0]),
              np.tile([0.0, 1.0], 50)):
        tau, tau_sokal = cph.integrated_autocorrelation_time(x)
        for got, expected in ((tau, ref.tau_geyer(list(x))), (tau_sokal, ref.tau_sokal(list(x)))):
            assert got == pytest.approx(expected, rel=RTOL, nan_ok=True), (len(x), got, expected)


# ----------------------------------------------- against the reference ---

def test_every_field_matches_the_reference_on_synthetic_replicas():
    """
    Three replicas of the standard system whose states have memory (a Markov
    chain, τ = 30 frames) and 10 % unassigned frames, at 2 ps: every field of
    every site equals the independent reference.
    """
    data = generate(basic_rows(), n_frames=4000, dt=2.0, markov_tau=30.0, seed=21)
    table = table_rows(data.rows)
    sites = cph.build_sites(_as_table(table))
    for rep in data.replicas:
        mapping = {c: np.column_stack([data.time[rep], lam]) for c, lam in data.lam[rep].items()}
        for site, ref_site in zip(sites, ref.sites(table)):
            got = cph.replica_sampling(site, mapping)
            expected = ref.sampling(ref_site, data.lam[rep], list(data.time[rep]))
            for name in cph.sampling.FIELDS:
                g, e = getattr(got, name), expected[name]
                if e is None or isinstance(e, bool):
                    assert g is e, (rep, site.resid, name, g, e)
                else:
                    assert g == pytest.approx(e, rel=RTOL, nan_ok=True), (rep, site.resid, name)
            truth = data.truth[(site.index, site.chain, rep)]       # the states drawn
            assert cph.site_fraction(site, mapping) == pytest.approx(truth, rel=1e-12)


def _as_table(rows):
    import pandas as pd
    return pd.DataFrame([dict(r, coordinateFile=f"cphmd-coord-{r['coord']}.xvg") for r in rows])


def test_group_sampling_is_replicas_by_chains():
    """
    group_sampling holds one ReplicaSampling per replica and chain; array()
    gives a field as (replicas, chains) floats, None as NaN and flags as 1/0.
    """
    data = generate(basic_rows("A") + basic_rows("B"), n_frames=1500, markov_tau=10.0, seed=22)
    sites = cph.build_sites(_as_table(table_rows(data.rows)))
    group = next(g for g in cph.build_groups(sites, ["A", "B"]) if g.resid == 10)
    replicas = [{c: np.column_stack([data.time[r], lam]) for c, lam in data.lam[r].items()}
                for r in data.replicas]
    gs = cph.group_sampling(group, replicas)
    assert gs.chains == ("A", "B") and len(gs.per_replica) == 3
    transitions = gs.array("transitions")
    assert transitions.shape == (3, 2)
    assert transitions[1, 1] == cph.replica_sampling(group.sites[1], replicas[1]).transitions
    assert np.isnan(gs.array("tautomer_transitions")).all()            # Asp: None
    assert set(np.unique(gs.array("tau_reliable"))) <= {0.0, 1.0}
    with pytest.raises(ValueError, match="no field 'tau'"):
        gs.array("tau")
