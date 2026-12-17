"""
The record of a barrier search across rounds (constant_ph_utils.barrier_record),
the neighbours of every site (constant_ph_utils.neighbours), and both through
``cph-barrier --previous``.

The rules: every row of the next-barrier table, rules (a)-(d), the settled
states, the worked example of constantph-barrier-setup (METHOD.md §6), and a
replay that gives the same record twice, adapted from that project's
tests/test_rules.py. The record from barrier_check.csv rows: "raised" from
consecutive barriers, the neighbours that turn a fixed raise into one grid
step, the kind of the next round and the final verdicts.

The neighbours, on small .gro and index files written here: two consecutive
glutamates, two chains with the same residue numbers, a protein split across
the periodic box (rectangular and triclinic), residue numbers that wrap after
99 999, and every error (a residue with two CB atoms, an index group across
two residues or of another structure).

End to end, on a synthetic system with three replicas: three rounds (search,
search, confirmation) with the mdp fragment of each round used for the next,
a seeded site, a barrier other than the one proposed, the neighbours, and
every input error of the new options.
"""

import json
import math
import random

import numpy as np
import pandas as pd
import pytest

from constant_ph_utils import barrier_record as rules
from constant_ph_utils.barrier_cli import main as barrier_main
from constant_ph_utils.barrier_record import FAIL, PASS, Result
from constant_ph_utils.mdp import read_lambda_dynamics_settings, site_atom_sets
from constant_ph_utils.neighbours import (beta_carbons, index_group, minimum_image_distance,
                                          neighbour_pairs, read_gro, read_index)
from constant_ph_utils.residues import build_sites
from constant_ph_utils.inputs import read_lambda_reference
from tests.conftest import assert_user_error, run_cli
from tests.synth import make_fixture, mdp_text, structure_text

G = rules.Grid(7.5, 30.0, 0.5)
nan = math.nan


def R(rnd, b, verdict, strength="clear", up=nan, down=nan, reach=30.0, **kw):
    return Result(round=rnd, barrier=b, verdict=verdict, clear=strength == "clear",
                  predicted_up=up, predicted_down=down, reach=reach, **kw)


def decide(hist):
    h, st = rules.replay(hist, G)
    nb, code, rule = rules.next_barrier(h, st, G)
    return h, st, nb, code, rule


def interval(st):
    return (None if math.isnan(st.b_fail) else st.b_fail, None if math.isnan(st.b_pass) else st.b_pass)


# ------------------------------------------------------------------------ grid ---

def test_grid():
    assert G.n == 45 and G.on(7.5) and G.on(30.0) and G.on(13.5)
    assert not G.on(13.25) and not G.on(7.0) and not G.on(30.5)
    assert G.above(7.5) == 8.0 and G.above(13.0) == 13.5 and G.above(13.2) == 13.5
    assert G.floor(15.75) == 15.5 and G.floor(15.5) == 15.5 and G.floor(13.9) == 13.5
    assert G.floor(13.9999999999) == 14.0                                     # float noise is not a step


# ------------------------------------------------------------ the worked example ---

def test_worked_example_of_the_method():
    """METHOD.md §6: 7.5 FAIL -> 18 PASS -> 13 FAIL -> midpoint 15.5 PASS (borderline, agrees) -> 14."""
    hist = [R(1, 7.5, FAIL, up=18)]
    _, st, nb, code, _ = decide(hist)
    assert interval(st) == (7.5, None) and (nb, code) == (18.0, "predicted_up")
    hist.append(R(2, 18.0, PASS, down=13, raised=True))
    _, st, nb, code, _ = decide(hist)
    assert interval(st) == (7.5, 18.0) and (nb, code) == (13.0, "predicted_down") and not st.settled
    hist.append(R(3, 13.0, FAIL, up=19))
    _, st, nb, code, rule = decide(hist)
    assert interval(st) == (13.0, 18.0) and (nb, code) == (15.5, "midpoint") and "midpoint of 13 and 18" in rule
    hist.append(R(4, 15.5, PASS, "borderline", down=14, raised=True))
    h, st, nb, code, _ = decide(hist)
    assert h[-1].status == rules.IN_USE and interval(st) == (13.0, 15.5) and (nb, code) == (14.0, "predicted_down")
    assert [x.status for x in h] == [rules.IN_USE] * 4


# ---------------------------------------------------------- every row of the table ---

def test_row_pass_goes_to_the_downward_prediction_not_at_or_below_b_fail():
    _, st, nb, code, _ = decide([R(1, 7.5, FAIL, up=12), R(2, 12.0, PASS, down=10, raised=True)])
    assert (nb, code) == (10.0, "predicted_down")
    _, st, nb, code, rule = decide([R(1, 9.0, FAIL, up=12), R(2, 12.0, PASS, down=7.5, raised=True)])
    assert (nb, code) == (9.5, "predicted_down") and "next grid value above B_fail" in rule


def test_row_pass_at_its_own_downward_prediction_is_settled():
    _, st, nb, code, _ = decide([R(1, 7.5, FAIL, up=12), R(2, 12.0, PASS, down=12, raised=True)])
    assert st.settled and "downward prediction says 11.5 fails" in st.settled_reason
    assert (nb, code) == (12.0, "settled")


def test_row_fail_goes_to_the_upward_prediction_capped_at_the_reach():
    assert decide([R(1, 7.5, FAIL, up=18)])[2:4] == (18.0, "predicted_up")
    assert decide([R(1, 7.5, FAIL, up=25, reach=19.5)])[2:4] == (19.5, "capped_reach")
    nb, code, rule = decide([R(1, 7.5, FAIL, up=nan, reach=30)])[2:]          # none passes: counts as 30
    assert (nb, code) == (30.0, "predicted_up") and "no barrier of the grid predicted to pass" in rule
    assert decide([R(1, 7.5, FAIL, up=nan, reach=21)])[2:4] == (21.0, "capped_reach")
    assert decide([R(1, 7.5, FAIL, up=18, reach=7.5)])[2:4] == (8.0, "min_raise")   # reach at the barrier: one step


def test_row_fail_never_at_or_below_b_fail():
    nb, code, rule = decide([R(1, 20.0, FAIL, up=22), R(2, 15.0, FAIL, up=16)])[2:]
    assert (nb, code) == (20.5, "min_raise") and "next grid value above B_fail" in rule


def test_row_fail_with_prediction_at_or_above_b_pass_takes_the_midpoint():
    hist = [R(1, 7.5, FAIL, up=16), R(2, 16.0, PASS, down=13, raised=True), R(3, 13.0, FAIL, up=16)]
    assert decide(hist)[2:4] == (14.5, "midpoint")                            # (13 + 16) / 2 = 14.5
    hist = [R(1, 7.5, FAIL, up=14.5), R(2, 14.5, PASS, down=13, raised=True), R(3, 13.0, FAIL, up=15)]
    assert decide(hist)[2:4] == (13.5, "midpoint")                            # 13.75 rounded down
    hist = [R(1, 7.5, FAIL, up=16), R(2, 16.0, PASS, down=13, raised=True), R(3, 13.0, FAIL, up=15, reach=14)]
    assert decide(hist)[2:4] == (14.0, "capped_reach")                        # below B_pass: capped at the reach


def test_row_borderline_fail_set_aside_c_goes_above_the_barrier_just_run():
    h, st, nb, code, _ = decide([R(1, 7.5, FAIL, up=16), R(2, 16.0, FAIL, "borderline", up=17, raised=True)])
    assert h[1].status == rules.ASIDE_C and "raised" in h[1].note
    assert interval(st) == (7.5, None) and (nb, code) == (17.0, "aside_c_predicted_up")
    nb, code, rule = decide([R(1, 7.5, FAIL, up=16),
                             R(2, 16.0, FAIL, "borderline", up=20, reach=16, raised=True)])[2:]
    assert (nb, code) == (16.5, "aside_c_min_raise") and "above the barrier just run (c)" in rule
    hist = [R(1, 7.5, FAIL, up=16), R(2, 16.0, PASS, down=13, raised=True), R(3, 13.0, FAIL, up=17),
            R(4, 14.5, FAIL, "borderline", up=16, raised=True)]               # midpoint 14.5 -> above 14.5
    h, st, nb, code, _ = decide(hist)
    assert h[3].status == rules.ASIDE_C and interval(st) == (13.0, 16.0) and nb == 15.0


def test_row_borderline_fail_goes_to_the_lowest_replica_prediction():
    """
    A borderline FAIL moves to the lowest of its replicas' own predictions,
    the smallest raise that one replica says is enough, never less than one
    grid step above B_fail; a clear FAIL, or two borderline FAILs that count
    as one clear FAIL (d), to the average prediction.
    """
    nb, code, rule = decide([R(1, 7.5, FAIL, "borderline", up=9.0, lowest_replica_up=8.5)])[2:]
    assert (nb, code) == (8.5, "lowest_replica")
    assert rule.startswith("borderline FAIL: lowest replica prediction 8.5") and "(the replicas' average predicts 9)" in rule
    # one replica already passes at the barrier run: one grid step above B_fail
    assert decide([R(1, 7.5, FAIL, "borderline", up=11.5, lowest_replica_up=7.5)])[2:4] == (8.0, "min_raise")
    assert decide([R(1, 7.5, FAIL, up=9.0, lowest_replica_up=8.5)])[2:4] == (9.0, "predicted_up")
    # not known (an older record): the average prediction
    assert decide([R(1, 7.5, FAIL, "borderline", up=9.0)])[2:4] == (9.0, "predicted_up")
    # (d): round 2, at the same barrier, counts as clear
    h, _, nb, code, _ = decide([R(1, 9.0, FAIL, "borderline", up=10, lowest_replica_up=9.5),
                                R(2, 9.0, FAIL, "borderline", up=12, lowest_replica_up=10)])
    assert "(d)" in h[1].note and h[1].counts_clear and not h[1].clear and (nb, code) == (12.0, "predicted_up")
    # set aside by (c): above the barrier just run, and the lowest replica
    hist = [R(1, 7.5, FAIL, up=10), R(2, 10.0, FAIL, "borderline", up=14, lowest_replica_up=11, raised=True)]
    assert decide(hist)[2:4] == (11.0, "aside_c_lowest_replica")
    # at or above B_pass: the midpoint, as for any FAIL
    hist = [R(1, 7.5, FAIL, up=16), R(2, 16.0, PASS, down=13, raised=True),
            R(3, 13.0, FAIL, "borderline", up=17, lowest_replica_up=16)]
    assert decide(hist)[2:4] == (14.5, "midpoint")
    # capped at the data reach, as the average prediction is
    assert decide([R(1, 7.5, FAIL, "borderline", up=14, lowest_replica_up=12, reach=10)])[2:4] == \
        (10.0, "capped_reach")
    nb, code, rule = decide([R(1, 7.5, FAIL, up=nan), R(2, 30.0, FAIL, "borderline", up=nan, raised=True)])[2:]
    assert nb == 30.0 and "lowered to 30, the highest barrier" in rule       # cannot go above the grid


def test_row_borderline_fail_set_aside_b_stays():
    h, st, nb, code, _ = decide([R(1, 10.0, FAIL, up=15), R(2, 15.0, PASS, down=11, raised=True),
                                 R(3, 15.0, FAIL, "borderline", up=16)])
    assert h[2].status == rules.ASIDE_B and "round 2" in h[2].note
    assert interval(st) == (10.0, 15.0) and not st.settled and (nb, code) == (15.0, "stay_b")


def test_never_passed_stays_at_the_top():
    _, st, nb, code, _ = decide([R(1, 7.5, FAIL, up=nan), R(2, 30.0, FAIL, up=nan, raised=True)])
    assert st.never_passed and (nb, code) == (30.0, "never_passed")


# ---------------------------------------------------------------- rules (a)-(d) ---

def test_rule_a_newer_clear_result_wins():
    h, st = rules.replay([R(1, 7.5, FAIL, up=15), R(2, 15.0, PASS, down=12, raised=True), R(3, 15.0, FAIL, up=17)], G)
    assert h[1].status == rules.ASIDE_A and "round 3" in h[1].note and h[2].status == rules.IN_USE
    assert interval(st) == (15.0, None)
    h, st = rules.replay([R(1, 12.0, FAIL), R(2, 10.0, PASS, down=10)], G)   # a clear PASS below a FAIL
    assert h[0].status == rules.ASIDE_A and interval(st) == (None, 10.0)


def test_rule_b_borderline_never_overturns():
    h, st = rules.replay([R(1, 12.0, FAIL), R(2, 10.0, PASS, "borderline", down=10)], G)
    assert h[1].status == rules.ASIDE_B and interval(st) == (12.0, None)
    h, st = rules.replay([R(1, 7.5, FAIL, up=12), R(2, 12.0, PASS, "borderline", down=9, raised=True)], G)
    assert h[1].status == rules.IN_USE and interval(st) == (7.5, 12.0)     # agrees with the record: in use


def test_rule_c_only_borderline_fails_after_a_raise_or_seeding():
    h, _ = rules.replay([R(1, 7.5, FAIL, up=12), R(2, 12.0, FAIL, up=14, raised=True)], G)
    assert h[1].status == rules.IN_USE                                      # clear: in use
    h, _ = rules.replay([R(1, 7.5, FAIL, up=12), R(2, 12.0, PASS, "borderline", down=10, raised=True)], G)
    assert h[1].status == rules.IN_USE                                      # a PASS is never set aside by (c)
    h, _ = rules.replay([R(1, 9.0, FAIL, up=12), R(2, 12.0, FAIL, "borderline", up=13),
                         R(3, 12.0, FAIL, "borderline", up=13, seeded=True)], G)
    assert h[1].status == rules.IN_USE and h[2].status == rules.ASIDE_C and "seeded" in h[2].note
    h, _ = rules.replay([R(1, 7.5, FAIL, "borderline", up=12, seeded=True)], G)
    assert h[0].status == rules.ASIDE_C                                     # seeded in round 1 too


def test_rule_d_two_borderline_fails_in_a_row_at_one_barrier():
    base = [R(1, 10.0, FAIL, up=15), R(2, 15.0, PASS, down=12, raised=True)]
    b1 = R(3, 15.0, FAIL, "borderline", up=16)
    h, st = rules.replay(base + [b1, R(4, 15.0, FAIL, "borderline", up=16)], G)
    assert h[2].status == rules.ASIDE_B and h[3].status == rules.IN_USE and "round 3" in h[3].note
    assert h[1].status == rules.ASIDE_A and interval(st) == (15.0, None)    # the PASS at 15 is overturned
    h, st = rules.replay([R(1, 10.0, FAIL, "borderline", up=12), R(2, 12.0, FAIL, "borderline", up=13)], G)
    assert "clear" not in h[1].note                                         # different barriers: no pair
    h, st = rules.replay(base + [R(3, 15.0, FAIL, "borderline", up=16, seeded=True),
                                 R(4, 15.0, FAIL, "borderline", up=16)], G)
    assert h[2].status == rules.ASIDE_C and h[3].status == rules.ASIDE_B   # a (c) result does not start a pair
    assert interval(st) == (10.0, 15.0)


# --------------------------------------------------------------- settled states ---

def test_settled_states_and_reopening():
    _, st, nb, code, _ = decide([R(1, 7.5, PASS, down=7.5)])
    assert st.settled and "lowest barrier" in st.settled_reason and (nb, code) == (7.5, "settled")
    hist = [R(1, 7.5, FAIL, up=13), R(2, 13.0, PASS, down=11, raised=True), R(3, 11.0, FAIL, up=12.5),
            R(4, 12.5, PASS, down=11.5, raised=True), R(5, 11.5, FAIL, up=12)]
    _, st, nb, code, _ = decide(hist)
    assert interval(st) == (11.5, 12.5) and not st.settled and (nb, code) == (12.0, "predicted_up")
    _, st, nb, code, _ = decide(hist + [R(6, 12.0, FAIL, up=12.5, raised=True)])
    assert st.settled and "one grid step above B_fail" in st.settled_reason and (nb, code) == (12.5, "settled")
    # settled by its downward prediction; a borderline FAIL keeps it settled, a second one in a row reopens it (d)
    hist = [R(1, 7.5, FAIL, up=13), R(2, 13.0, PASS, down=13, raised=True)]
    assert decide(hist)[1].settled
    hist.append(R(3, 13.0, FAIL, "borderline", up=14))
    h, st, nb, code, _ = decide(hist)
    assert h[2].status == rules.ASIDE_B and st.settled and (nb, code) == (13.0, "settled")
    hist.append(R(4, 13.0, FAIL, "borderline", up=14))
    h, st, nb, code, _ = decide(hist)
    assert not st.settled and interval(st) == (13.0, None) and (nb, code) == (14.0, "predicted_up")
    # ... and a clear FAIL reopens it at once (a)
    h, st, nb, _, _ = decide([R(1, 7.5, FAIL, up=13), R(2, 13.0, PASS, down=13, raised=True), R(3, 13.0, FAIL, up=15)])
    assert not st.settled and h[1].status == rules.ASIDE_A and nb == 15.0


# --------------------------------------------------- replay, rounds, confirmation ---

def test_replay_gives_the_same_record_twice_and_ignores_input_order():
    hist = [R(1, 7.5, FAIL, up=16), R(2, 16.0, PASS, down=13, raised=True), R(3, 13.0, FAIL, "borderline", up=14),
            R(4, 13.0, FAIL, "borderline", up=14), R(5, 14.0, FAIL, "borderline", up=15, raised=True),
            R(6, 14.0, PASS, down=14)]
    snap = [(x.status, x.note) for x in hist]
    a = rules.replay(hist, G)
    b = rules.replay(hist, G)
    shuffled = hist[:]
    random.Random(3).shuffle(shuffled)
    c = rules.replay(shuffled, G)
    key = lambda r: [(x.round, x.status, x.note) for x in r[0]] + [interval(r[1]), r[1].settled]
    assert key(a) == key(b) == key(c)
    assert [(x.status, x.note) for x in hist] == snap                       # the caller's history is not changed


def test_next_kind_and_confirmation():
    open_, settled = rules.State(), rules.State(settled=True)
    assert rules.next_kind([open_, settled], 1, 4) == rules.SEARCH
    assert rules.next_kind([settled, settled], 1, 4) == rules.CONFIRMATION
    assert rules.next_kind([open_], 4, 4) == rules.CONFIRMATION
    st = rules.State(b_fail=13.0, b_pass=15.5)
    assert rules.confirmation_barrier(st, 14.0)[:2] == (15.5, "confirm_b_pass")
    assert rules.confirmation_barrier(rules.State(b_fail=20.0), 21.0)[:2] == (21.0, "confirm_latest")
    assert [rules.confirmation_verdict(v, c) for v, c in [(PASS, True), (PASS, False), (FAIL, False), (FAIL, True)]] \
        == ["confirmed", "confirmed (borderline)", "not confirmed (borderline)", "not confirmed"]
    h, _ = rules.replay([R(1, 7.5, FAIL, up=12), R(2, 12.0, FAIL, kind=rules.CONFIRMATION)], G)
    assert h[1].status == rules.CONFIRMATION


def test_no_data_reach_one_step_only_if_something_else_changes():
    h, st = rules.replay([R(1, 7.5, FAIL, up=nan, reach=7.5)], G)             # reach = the barrier run
    nb, code, rule = rules.next_barrier(h, st, G, "GLUT 93 moves 7.5→17", 5.0)
    assert (nb, code) == (8.0, "min_raise") and "because GLUT 93 moves 7.5→17" in rule
    nb, code, rule = rules.next_barrier(h, st, G, "", 5.0)                    # nothing else changes: the fixed raise
    assert (nb, code) == (12.5, "blind_raise") and "nothing else changes" in rule
    assert rules.next_barrier(h, st, G, None, 5.0)[:2] == (8.0, "min_raise")  # not known: one step
    assert rules.next_barrier(h, st, G, "", 0.0)[:2] == (8.0, "min_raise")    # no fixed raise set: one step
    # never beyond the prediction, B_pass or the top of the grid
    h, st = rules.replay([R(1, 7.5, FAIL, up=10, reach=7.5)], G)
    nb, code, rule = rules.next_barrier(h, st, G, "", 5.0)
    assert (nb, code) == (10.0, "blind_raise") and "the prediction is lower" in rule
    h, st = rules.replay([R(1, 7.5, FAIL, up=12), R(2, 12.0, PASS, down=9, raised=True),
                          R(3, 9.0, FAIL, up=11, reach=9)], G)
    assert rules.next_barrier(h, st, G, "", 5.0)[0] == 11.0                   # 11 < B_pass 12
    h, st = rules.replay([R(1, 7.5, FAIL, up=nan), R(2, 27.0, FAIL, up=nan, reach=27, raised=True)], G)
    assert rules.next_barrier(h, st, G, "", 5.0)[0] == 30.0
    h, st = rules.replay([R(1, 7.5, FAIL, up=18, reach=30)], G)               # a site with data reach: unaffected
    assert rules.next_barrier(h, st, G, "", 5.0)[:2] == rules.next_barrier(h, st, G, "X moves", 5.0)[:2] \
        == (18.0, "predicted_up")
    h, st = rules.replay([R(1, 7.5, FAIL, up=10), R(2, 10.0, FAIL, "borderline", up=nan, reach=10, raised=True)], G)
    assert rules.next_barrier(h, st, G, "", 5.0)[:2] == (15.0, "aside_c_blind_raise")
    assert rules.next_barrier(h, st, G, "X moves", 5.0)[0] == 10.5


# ------------------------------------------------- the record from table rows ---

def _row(rnd, resid, barrier, verdict, clear=True, predicted=nan, reach=30.0, seeded=False,
         kind="search", resname="GLUT"):
    return dict(chain="A", resname=resname, resid=resid, round=rnd, round_kind=kind, barrier=barrier,
                seeded=seeded, verdict=verdict, clear=clear, predicted_barrier=predicted, reach=reach)


def test_record_reads_raised_from_consecutive_barriers():
    checks = pd.DataFrame([_row(1, 20, 7.5, FAIL, predicted=12), _row(2, 20, 12.0, PASS, predicted=10),
                           _row(3, 20, 10.0, FAIL, False, predicted=11)])
    record, sites = rules.build_record(checks, G)
    assert list(record.raised) == [False, True, False]
    assert list(record.predicted_up.isna()) == [False, True, False]
    assert list(record.predicted_down.isna()) == [True, False, True]
    assert list(record.b_pass_after.fillna(0)) == [0, 12.0, 12.0]
    assert record.status.iloc[2] == rules.IN_USE and interval(sites[("A", "GLUT", 20)][1]) == (10.0, 12.0)
    again, _ = rules.build_record(checks.iloc[::-1], G)                        # rebuilt: same record
    pd.testing.assert_frame_equal(record, again)


def test_borderline_fails_of_the_bundled_run_take_their_lowest_replica():
    """
    Glu363 and Glu472 of the bundled run at K = 1.5 (barrier_check.csv of
    cph-barrier, replicas MD1-MD3): both borderline FAILs at 7.5. Glu363's
    replicas predict 8.5, 10 and 9 (average 9): 8.5. Glu472's MD1 already
    passes at 7.5 (MD2 14, MD3 9.5, average 11.5): one grid step, 8. Glu364,
    a clear FAIL, keeps its average prediction 11.5 (replicas 12, 11.5, 11).
    A replica without a prediction on the grid is left out of the lowest.
    """
    def row(resid, clear, average, md1, md2, md3):
        return dict(_row(1, resid, 7.5, FAIL, clear, predicted=average), predicted_barrier_MD1=md1,
                    predicted_barrier_MD2=md2, predicted_barrier_MD3=md3)
    checks = pd.DataFrame([row(363, False, 9.0, 8.5, 10.0, 9.0), row(472, False, 11.5, 7.5, 14.0, 9.5),
                           row(364, True, 11.5, 12.0, 11.5, 11.0), row(500, False, 20.0, nan, 18.0, nan),
                           row(501, False, nan, nan, nan, nan)])
    record, table, _ = rules.next_barriers(checks, G)
    assert dict(zip(table.resid, table.next_barrier)) == {363: 8.5, 472: 8.0, 364: 11.5, 500: 18.0, 501: 30.0}
    assert list(table.rule_code) == ["lowest_replica", "min_raise", "predicted_up", "lowest_replica",
                                     "predicted_up"]
    assert list(record.lowest_replica_up.fillna(0)) == [8.5, 7.5, 11.0, 18.0, 0]


def test_neighbours_turn_the_fixed_raise_into_one_grid_step():
    """
    GLUT 20 fails with no data reach. Its neighbour GLUT 21 fails too and
    moves: one grid step. Without neighbours, or with a neighbour that
    stays (GLUT 22, settled at 7.5): the fixed raise.
    """
    checks = pd.DataFrame([_row(1, 20, 7.5, FAIL, predicted=nan, reach=7.5),
                           _row(1, 21, 7.5, FAIL, predicted=11),
                           _row(1, 22, 7.5, PASS, predicted=7.5)])
    key = {r: ("A", "GLUT", r) for r in (20, 21, 22)}
    _, table, summary = rules.next_barriers(checks, G, {key[20]: [key[21]], key[21]: [key[20]], key[22]: []})
    nxt = dict(zip(table.resid, table.next_barrier))
    assert nxt == {20: 8.0, 21: 11.0, 22: 7.5}
    assert "because A:GLUT 21 moves 7.5→11" in table.rule.iloc[0]
    assert list(table.neighbours_changing) == ["A:GLUT 21 7.5→11", "A:GLUT 20 7.5→8", ""]
    _, table, _ = rules.next_barriers(checks, G, {key[20]: [key[22]], key[21]: [], key[22]: [key[20]]})
    assert table.next_barrier.iloc[0] == 12.5 and "fixed raise of 5" in table.rule.iloc[0]
    _, table, _ = rules.next_barriers(checks, G, None)
    assert table.next_barrier.iloc[0] == 12.5 and "neighbours_changing" not in table
    assert (summary["round"], summary["next_kind"], summary["settled"], summary["open"]) == (1, "search", 1, 2)


def test_the_kind_of_the_next_round_and_the_final_verdicts():
    one = [_row(1, 20, 7.5, FAIL, predicted=12), _row(1, 22, 7.5, PASS, predicted=7.5)]
    two = [_row(2, 20, 12.0, PASS, predicted=11), _row(2, 22, 7.5, PASS, predicted=7.5)]
    _, _, summary = rules.next_barriers(pd.DataFrame(one + two), G, max_search_rounds=3)
    assert summary["next_kind"] == "search" and summary["search_rounds"] == 2
    _, table, summary = rules.next_barriers(pd.DataFrame(one + two), G, max_search_rounds=2)
    assert summary["next_kind"] == "confirmation" and "2 search rounds" in summary["reason"]
    assert list(table.next_barrier) == [12.0, 7.5] and list(table.proposal) == [11.0, 7.5]
    three = [_row(3, 20, 12.0, FAIL, False, kind="confirmation"), _row(3, 22, 7.5, PASS, kind="confirmation")]
    _, table, summary = rules.next_barriers(pd.DataFrame(one + two + three), G, max_search_rounds=2)
    assert summary["next_kind"] == "none" and list(table.final) == ["not confirmed (borderline)", "confirmed"]


# ------------------------------------------------------------------ neighbours ---

def _gro(lines, box="5.00000 5.00000 5.00000"):
    return "test\n" + f"{len(lines):5d}\n" + "\n".join(lines) + "\n" + box + "\n"


def _atom(resid, resname, name, number, x, y=1.0, z=1.0):
    return f"{resid % 100000:5d}{resname:<5s}{name:>5s}{number % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}"


def _sites_and_sets(root, rows):
    """The sites of ``rows`` and their atom sets, as the command builds them."""
    fx = make_fixture(root, rows, n_frames=10)
    (root / "MD.mdp").write_text(mdp_text(rows))
    sites = build_sites(read_lambda_reference(str(fx.root / "lambdareference.dat")))
    return sites, site_atom_sets(read_lambda_dynamics_settings(str(root / "MD.mdp")), sites)


def test_consecutive_residues_have_their_own_beta_carbon(tmp_path):
    """Two glutamates in a row: each atom set takes the CB of its own residue."""
    rows = [("GLUT", 472, "A", 1), ("GLUT", 473, "A", 1)]
    sites, sets = _sites_and_sets(tmp_path, rows)
    atoms = [_atom(472, "GLUT", n, i + 1, x) for i, (n, x) in enumerate([("N", 1.0), ("CB", 1.1), ("CG", 1.2)])]
    atoms += [_atom(473, "GLUT", n, i + 4, x) for i, (n, x) in enumerate([("N", 2.0), ("CB", 2.3), ("CG", 2.4)])]
    (tmp_path / "s.gro").write_text(_gro(atoms))
    (tmp_path / "i.ndx").write_text("[ LAMBDA1 ]\n3\n[ LAMBDA2 ]\n6\n")
    beta = beta_carbons(sites, sets, read_gro(str(tmp_path / "s.gro")), read_index(str(tmp_path / "i.ndx")))
    np.testing.assert_allclose(beta[:, 0], [1.1, 2.3])


def test_two_chains_with_the_same_residue_numbers(tmp_path):
    """
    GLUT 20 and LYST 21 in chain A and in chain B: the atom numbers decide,
    never the residue number. Were chain A's last residue and chain B's first
    the same number and name, the .gro (and GROMACS) would merge them into one
    residue with two CB atoms, and the run would stop (see the errors below).
    """
    rows = [("GLUT", 20, "A", 1), ("LYST", 21, "A", 1), ("GLUT", 20, "B", 1), ("LYST", 21, "B", 1)]
    sites, sets = _sites_and_sets(tmp_path, rows)
    gro, ndx = structure_text(rows, [(1.0, 1.0, 1.0), (2.0, 1.0, 1.0), (3.0, 1.0, 1.0), (4.0, 1.0, 1.0)])
    (tmp_path / "s.gro").write_text(gro)
    (tmp_path / "i.ndx").write_text(ndx)
    beta = beta_carbons(sites, sets, read_gro(str(tmp_path / "s.gro")), read_index(str(tmp_path / "i.ndx")))
    assert [(s.chain, s.resid) for s in sites] == [("A", 20), ("A", 21), ("B", 20), ("B", 21)]
    np.testing.assert_allclose(beta[:, 0], [1.0, 2.0, 3.0, 4.0])


def test_residue_numbers_that_wrap(tmp_path):
    """Residue 99 999 is followed by 100 000, printed 0: two residues, matched modulo 100 000."""
    rows = [("GLUT", 99999, "A", 1), ("GLUT", 100000, "A", 1)]
    sites, sets = _sites_and_sets(tmp_path, rows)
    gro, ndx = structure_text(rows, [(1.0, 1.0, 1.0), (2.0, 1.0, 1.0)])
    (tmp_path / "s.gro").write_text(gro)
    (tmp_path / "i.ndx").write_text(ndx)
    structure = read_gro(str(tmp_path / "s.gro"))
    assert structure.residues == ((99999, "GLUT"), (0, "GLUT"))
    beta = beta_carbons(sites, sets, structure, read_index(str(tmp_path / "i.ndx")))
    np.testing.assert_allclose(beta[:, 0], [1.0, 2.0])


def test_gro_reader_follows_the_decimal_points(tmp_path):
    """Coordinates written with 5 decimals (10 columns each) and a triclinic box."""
    line = f"{1:5d}{'GLUT':<5s}{'CB':>5s}{1:5d}{1.23456:10.5f}{2.5:10.5f}{-0.125:10.5f}"
    (tmp_path / "s.gro").write_text(_gro([line], box="4.0 4.0 4.0 0 0 2.0 0 2.0 2.0"))
    s = read_gro(str(tmp_path / "s.gro"))
    np.testing.assert_allclose(s.positions[0], [1.23456, 2.5, -0.125])
    np.testing.assert_allclose(s.box, [[4, 0, 0], [2, 4, 0], [2, 2, 4]])
    assert s.atom_names == ("CB",)


def test_index_groups_match_as_grompp_does(tmp_path):
    """The first group with the name, ignoring case."""
    (tmp_path / "i.ndx").write_text("[ System ]\n1 2 3\n4\n[ lambda1 ]\n5 6\n[ LAMBDA1 ]\n7\n")
    groups = read_index(str(tmp_path / "i.ndx"))
    assert index_group(groups, "LAMBDA1") == [5, 6] and index_group(groups, "system") == [1, 2, 3, 4]
    with pytest.raises(ValueError, match="no index group 'LAMBDA2'"):
        index_group(groups, "LAMBDA2")


def test_minimum_image_in_rectangular_and_triclinic_boxes():
    """A pair split across the box is close; in a triclinic box the shortest image wins."""
    box = np.diag([5.0, 5.0, 5.0])
    assert minimum_image_distance([0.1, 1, 1], [4.9, 1, 1], box) == pytest.approx(0.2)
    tric = np.array([[4.0, 0, 0], [2.0, 4.0, 0], [2.0, 2.0, 4.0]])
    a, b = np.array([0.1, 0.1, 0.1]), np.array([2.0, 2.0, 3.9])            # b − a − c = (−0.1, −0.1, −0.2)
    brute = min(np.linalg.norm(b - a + i * tric[0] + j * tric[1] + k * tric[2])
                for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3))
    assert minimum_image_distance(a, b, tric) == pytest.approx(brute) == pytest.approx(math.sqrt(0.06))
    assert minimum_image_distance([0, 0, 0], [3, 4, 0], np.zeros((3, 3))) == pytest.approx(5.0)   # no box


def test_neighbour_pairs_within_the_cutoff():
    """Point 3 is 1 Å from point 0 and 6.97 Å from point 1 across the box; point 2 is 7.1 Å from point 1."""
    positions = np.array([[0.0, 0, 0], [6.9, 0, 0], [14.0, 0, 0], [0, 49.0, 0]])
    pairs = neighbour_pairs(positions, np.diag([50.0, 50.0, 50.0]), 7.0)
    assert [(i, j) for i, j, _ in pairs] == [(0, 1), (0, 3), (1, 3)]
    assert [d for _, _, d in pairs] == pytest.approx([6.9, 1.0, math.hypot(6.9, 1.0)])


@pytest.mark.parametrize("ndx, atoms, message", [
    ("[ LAMBDA1 ]\n3 6\n[ LAMBDA2 ]\n6\n", None, r"its atoms belong to 2 residues"),
    ("[ LAMBDA1 ]\n3\n[ LAMBDA2 ]\n6\n", [("GLUT", 20, ["N", "CB", "CB"]), ("GLUT", 21, ["N", "CB", "CG"])],
     r"its residue has 2 CB atoms"),
    ("[ LAMBDA1 ]\n3\n[ LAMBDA2 ]\n6\n", [("GLUT", 20, ["N", "CA", "CG"]), ("GLUT", 21, ["N", "CB", "CG"])],
     r"its residue has 0 CB atoms"),
    ("[ LAMBDA1 ]\n6\n[ LAMBDA2 ]\n3\n", None, r"its atoms belong to GLUT 21 in .*is the index file of this structure"),
    ("[ LAMBDA1 ]\n3\n[ LAMBDA2 ]\n60\n", None, r"atom 60 is not in .*6 atoms"),
    ("[ LAMBDA1 ]\n3\n[ LAMBDA2 ]\n", None, r"the index group is empty"),
])
def test_neighbour_errors_name_the_site(tmp_path, ndx, atoms, message):
    rows = [("GLUT", 20, "A", 1), ("GLUT", 21, "A", 1)]
    sites, sets = _sites_and_sets(tmp_path, rows)
    atoms = atoms or [("GLUT", 20, ["N", "CB", "CG"]), ("GLUT", 21, ["N", "CB", "CG"])]
    lines, n = [], 0
    for resname, resid, names in atoms:
        for name in names:
            n += 1
            lines.append(_atom(resid, resname, name, n, 0.1 * n))
    (tmp_path / "s.gro").write_text(_gro(lines))
    (tmp_path / "i.ndx").write_text(ndx)
    with pytest.raises(ValueError, match=r"atom set \d \(GLUT 2\d, chain 'A', index group LAMBDA\d\): " + message):
        beta_carbons(sites, sets, read_gro(str(tmp_path / "s.gro")), read_index(str(tmp_path / "i.ndx")))


# ------------------------------------------------------------------ end to end ---

ROWS = [("ASPT", 10, "A", 1), ("GLUT", 20, "A", 1), ("HSPT", 30, "A", 3), ("LYST", 40, "A", 1)]


def _run(fx, out, *extra, mdp="MD.mdp"):
    args = ["--lambdaref-path", fx.root, "--paths-md", *fx.replica_dirs.values(),
            "--mdp", fx.root / mdp, "--out", out, "--begin", 0, "--grid", 7.5, 10, 0.5,
            "--threads", 2, "--barrier-k", 1, *extra]
    return run_cli([str(a) for a in args], fx.root.parent, main=barrier_main)


def _mdp_from_fragment(fx, folder, name, change=None):
    """The mdp file of the next round: MD.mdp with the barrier lines of barriers_next.mdp."""
    lines = (fx.root.parent / folder / "barriers_next.mdp").read_text().splitlines()
    barriers = [float(line.split("=")[1]) for line in lines if not line.startswith(";")]
    if change:
        barriers = [change.get(i, b) for i, b in enumerate(barriers)]
    (fx.root / name).write_text(mdp_text(ROWS, barrier=lambda i, row: barriers[i]))
    return barriers


@pytest.fixture(scope="module")
def three_rounds(tmp_path_factory):
    """
    10 % of the frames unassigned in every replica: with the 0.05 floor every
    site fails in round 1; with --floor 0.2 every site passes in rounds 2 and 3.
    Round 2 is seeded at GLUT 20; with --max-search-rounds 2 round 3 is the
    confirmation round, and GLUT 20 runs 0.5 above its B_pass.
    """
    base = tmp_path_factory.mktemp("barrier_rounds")
    fx = make_fixture(base / "system", ROWS, dt=2.0, n_frames=6000, frac=lambda s, chain, r: 0.5)
    (fx.root / "MD.mdp").write_text(mdp_text(ROWS))
    gro, ndx = structure_text(ROWS, [(1.0, 1.0, 1.0), (1.6, 1.0, 1.0), (3.0, 1.0, 1.0), (5.5, 1.0, 1.0)])
    (fx.root / "start.gro").write_text(gro)
    (fx.root / "index.ndx").write_text(ndx)
    structure = ["--structure", fx.root / "start.gro", "--index", fx.root / "index.ndx"]
    one = _run(fx, "round1", *structure, "--max-search-rounds", 2).check()
    (fx.root / "MD2.mdp").write_text((base / "round1/next_round.mdp").read_text())   # as written by round 1
    two = _run(fx, "round2", *structure, "--max-search-rounds", 2, "--floor", 0.2, "--previous", "round1",
               "--seeded", "A:GLUT:20", mdp="MD2.mdp").check()
    nxt = pd.read_csv(base / "round2/barriers_next.csv")
    third = _mdp_from_fragment(fx, "round2", "MD3.mdp", change={1: float(nxt.next_barrier.iloc[1]) + 0.5})
    three = _run(fx, "round3", *structure, "--max-search-rounds", 2, "--floor", 0.2,
                 "--previous", "round1", "round2", mdp="MD3.mdp").check()
    return fx, base, (one, two, three), third


def test_round_one_proposes_the_upward_predictions(three_rounds):
    fx, base, (one, _, _), _ = three_rounds
    check = pd.read_csv(base / "round1/barrier_check.csv")
    nxt = pd.read_csv(base / "round1/barriers_next.csv")
    assert set(check.verdict) == {"FAIL"} and set(check["round"]) == {1} and set(check.round_kind) == {"search"}
    assert not check.seeded.any()
    for c, n in zip(check.itertuples(), nxt.itertuples()):
        expected = min(c.predicted_barrier if np.isfinite(c.predicted_barrier) else 10.0, c.reach)
        if c.reach <= c.barrier:                                 # no reach: one step, or the fixed raise
            assert 8.0 <= n.next_barrier <= 10.0
        else:
            assert n.next_barrier == max(expected, 8.0)
    lines = (base / "round1/barriers_next.mdp").read_text().splitlines()
    assert lines[0].startswith("; Barriers of round 2 (search)")
    assert lines[2:] == [f"lambda-dynamics-atom-set{i + 1}-barrier = {b:g}" for i, b in enumerate(nxt.next_barrier)]
    full = (base / "round1/next_round.mdp").read_text().splitlines()
    assert full[0].startswith("; Barriers of round 2 (search) set by cph-barrier on round 1")
    assert full[0].endswith("the rest as in MD.mdp")
    assert full[1:] == mdp_text(ROWS, barrier=lambda i, row: f"{nxt.next_barrier.iloc[i]:g}").splitlines()
    summary = json.loads((base / "round1/next_round.json").read_text())
    assert (summary["round"], summary["next_kind"], summary["neighbours"]) == (1, "search", True)
    pairs = pd.read_csv(base / "round1/neighbours.csv")
    assert [(r.resid_1, r.resid_2) for r in pairs.itertuples()] == [(10, 20)]   # Cβ 6 Å apart; the others ≥ 14 Å
    assert pairs.distance.iloc[0] == pytest.approx(6.0)
    assert "Neighbours: 1 pair(s)" in one.stdout and "Round 1 (search): 0 settled, 4 open" in one.stdout


def test_round_two_builds_the_record(three_rounds):
    fx, base, (_, two, _), _ = three_rounds
    record = pd.read_csv(base / "round2/pass_fail_record.csv")
    check1 = pd.read_csv(base / "round1/barrier_check.csv")
    check2 = pd.read_csv(base / "round2/barrier_check.csv")
    assert len(record) == 8 and set(check2["round"]) == {2}
    assert list(check2.seeded) == [False, True, False, False]
    r2 = record[record["round"] == 2].set_index("resid")
    assert r2.seeded.to_dict() == {10: False, 20: True, 30: False, 40: False}
    raised = dict(zip(check2.resid, check2.barrier > check1.barrier))
    assert r2.raised.to_dict() == raised
    assert (r2.b_pass_after == r2.barrier).all() and (r2.b_fail_after == 7.5).all()
    assert set(r2.verdict) == {"PASS"}
    assert "neighbour_barriers" in record and record.neighbour_barriers.iloc[0].startswith("A:GLUT 20")
    summary = json.loads((base / "round2/next_round.json").read_text())
    assert (summary["round"], summary["search_rounds"], summary["next_kind"]) == (2, 2, "confirmation")
    nxt = pd.read_csv(base / "round2/barriers_next.csv")
    assert (nxt.next_barrier == nxt.b_pass).all() and set(nxt.rule_code) == {"confirm_b_pass"}
    assert "Round 2 (search), after 1 earlier round(s)" in two.stdout
    assert "next round: confirmation (2 search rounds have run (--max-search-rounds 2))" in two.stdout


def test_round_three_gives_the_final_verdicts(three_rounds):
    fx, base, (_, _, three), third = three_rounds
    final = pd.read_csv(base / "round3/confirmation.csv")
    assert list(final.final) == ["confirmed"] * 4 and list(final.barrier) == third
    assert not any((base / "round3" / name).exists()
                   for name in ("barriers_next.csv", "barriers_next.mdp", "next_round.mdp"))
    summary = json.loads((base / "round3/next_round.json").read_text())
    assert (summary["round_kind"], summary["next_kind"]) == ("confirmation", "none")
    assert len(pd.read_csv(base / "round3/pass_fail_record.csv")) == 12
    assert "Note: 1 site(s) were simulated at another barrier than round 2 proposed: GLUT 20" in three.stdout
    assert "Round 3 (confirmation): final verdicts: 4 confirmed." in three.stdout


def test_no_round_follows_the_confirmation_round(three_rounds):
    fx, base, _, _ = three_rounds
    res = _run(fx, "round4", "--previous", "round1", "round2", "round3", mdp="MD3.mdp")
    assert_user_error(res, r"round 3 \(round3\) was the confirmation round, which ends a search")
    assert not (base / "round4").exists()


@pytest.mark.parametrize("extra, message", [
    (["--previous", "round2"], r"round2 holds round 2, but it is given as round 1"),
    (["--previous", "round1", "--grid", 7.5, 12, 0.5], r"used the grid \[7.5, 10.0, 0.5\].*same --grid"),
    (["--previous", "nowhere"], r"--previous nowhere: no barrier_check.csv"),
    (["--seeded", "A:GLUT:99"], r"--seeded A:GLUT:99: no such site"),
    (["--seeded", "GLUT-20"], r"--seeded GLUT-20: write a site as CHAIN:RESNAME:RESID"),
    (["--seeded", "A:GLUT:x"], r"the residue number must be an integer"),
    (["--structure", "system/start.gro"], r"--structure and --index go together"),
    (["--structure", "system/none.gro", "--index", "system/index.ndx"], r"--structure: file not found"),
    (["--neighbour-cutoff", 0], r"--neighbour-cutoff must be a positive distance"),
    (["--blind-raise", 0.3], r"--blind-raise must be 0 or a multiple of the grid step 0.5"),
    (["--max-search-rounds", 0], r"--max-search-rounds must be at least 1"),
])
def test_input_errors_of_the_record(three_rounds, extra, message):
    fx, base, _, _ = three_rounds
    assert_user_error(_run(fx, "bad", *extra), message)
    assert not (base / "bad").exists()


def test_results_are_never_overwritten(three_rounds):
    """An --out folder that holds anything, an earlier round's included, stops the run before reading."""
    fx, base, _, _ = three_rounds
    before = (base / "round2/barrier_check.csv").read_bytes()
    assert_user_error(_run(fx, "round2", "--previous", "round1"), r"--out round2 already exists and is not an empty")
    assert (base / "round2/barrier_check.csv").read_bytes() == before
    (base / "empty").mkdir()
    _run(fx, "empty").check()                                    # an empty folder is fine


def test_one_mdp_per_replica_gives_one_next_mdp_per_replica(tmp_path):
    """
    With one --mdp per replica, each gets its own next_round_<replica>.mdp,
    which keeps that replica's other settings (here its ref-t comment).
    """
    fx = make_fixture(tmp_path / "system", ROWS, dt=2.0, n_frames=6000, frac=lambda s, chain, r: 0.5)
    paths = []
    for label in fx.replicas:
        path = fx.root / f"{label}.mdp"
        path.write_text(mdp_text(ROWS).replace("ref-t = 300.0", f"ref-t = 300.0 ; {label}"))
        paths.append(path)
    args = ["--lambdaref-path", fx.root, "--paths-md", *fx.replica_dirs.values(),
            "--mdp", *paths, "--out", "out", "--begin", 0, "--grid", 7.5, 10, 0.5,
            "--threads", 2, "--barrier-k", 1]
    res = run_cli([str(a) for a in args], fx.root.parent, main=barrier_main).check()
    out = res.cwd / "out"
    nxt = pd.read_csv(out / "barriers_next.csv")
    assert not (out / "next_round.mdp").exists()
    for label in fx.replicas:
        lines = (out / f"next_round_{label}.mdp").read_text().splitlines()
        assert lines[0].endswith(f"the rest as in {label}.mdp")
        expected = mdp_text(ROWS, barrier=lambda i, row: f"{nxt.next_barrier.iloc[i]:g}")
        assert lines[1:] == expected.replace("ref-t = 300.0", f"ref-t = 300.0 ; {label}").splitlines()
