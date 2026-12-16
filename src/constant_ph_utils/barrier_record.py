"""
The record of a barrier search across rounds, and the barrier of every site
in the next round.

A round is one set of replicas, all simulated with the same barriers and
judged by ``cph-barrier``. Its verdict for a site is one result. The
record keeps every result of every round and decides which of them are in
use; from those, every site has

- B_fail, the highest barrier of a FAIL in use, and
- B_pass, the lowest barrier of a PASS in use;

the right barrier lies above B_fail and at most at B_pass. The rules are those
of constantph-barrier-setup (METHOD.md §6, and ``cph_barrier/rules.py``, from
which this module is adapted), applied in round order:

- (c) a borderline FAIL in the first round after the site's barrier was
  raised, or after it was seeded, is set aside: the unassigned share is
  slightly overstated right after such a change;
- (d) a borderline FAIL right after a borderline FAIL at the same barrier (the
  earlier one not set aside by (c)) counts as one clear FAIL;
- (a) a clear result is in use, and sets aside every result in use that it
  contradicts (a FAIL at or above a PASS);
- (b) a borderline result that contradicts a result in use is set aside
  itself; otherwise it is in use.

Set-aside results never come back into use. Unlike constantph-barrier-setup,
a borderline FAIL moves to the lowest of its replicas' own predictions, not
to their average (still at least one grid step above B_fail); a clear FAIL,
or two borderline FAILs that count as one by (d), to the average. Confirmation-round results are
kept apart: their verdicts are final and they do not enter the search record.
Unlike constantph-barrier-setup, every round here has a result for every site
(``cph-barrier`` stops when a replica is too short), and the tool gives
no advice on seeding: the user declares which sites were seeded in a round.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import math
from dataclasses import dataclass, field, replace
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd

__all__ = ["PASS", "FAIL", "SEARCH", "CONFIRMATION", "IN_USE", "ASIDE_A", "ASIDE_B", "ASIDE_C",
           "MAX_SEARCH_ROUNDS", "BLIND_RAISE", "Result", "State", "Grid", "contradicts", "replay",
           "state_of", "next_barrier", "next_kind", "confirmation_barrier", "confirmation_verdict",
           "site_histories", "build_record", "next_barriers"]

PASS, FAIL = "PASS", "FAIL"
SEARCH, CONFIRMATION = "search", "confirmation"
IN_USE, ASIDE_A, ASIDE_B, ASIDE_C = "in use", "set aside (a)", "set aside (b)", "set aside (c)"

#: The most search rounds, round 1 included, before the confirmation round.
MAX_SEARCH_ROUNDS = 4
#: The fixed raise (kJ/mol) of a failing site whose data reach no higher than its barrier.
BLIND_RAISE = 5.0

_TOL = 1e-6


@dataclass
class Result:
    """
    One round of one site.

    Attributes:
        round: the round number (1, 2, ...).
        barrier: the barrier simulated (kJ/mol).
        verdict: PASS or FAIL.
        clear: whether the verdict is clear (else borderline).
        raised: the barrier is higher than in the site's previous round.
        seeded: the user declared the site seeded at the start of this round.
        kind: search or confirmation.
        predicted_up: after a FAIL, the lowest higher barrier predicted to pass
            (NaN: none on the grid).
        predicted_down: after a PASS, the lowest barrier from which every
            barrier up to this one is predicted to pass.
        reach: the data reach (kJ/mol).
        lowest_replica_up: after a FAIL, the lowest of the replicas' own
            upward predictions (NaN: none of them on the grid, or not known).
            A borderline FAIL moves there, not to ``predicted_up``.
        status: filled by ``replay``: in use, set aside (a/b/c), or confirmation.
        note: filled by ``replay``: why.
        counts_clear: filled by ``replay``: the result is clear, or a
            borderline FAIL that counts as clear by rule (d).
    """
    round: int
    barrier: float
    verdict: str
    clear: bool = True
    raised: bool = False
    seeded: bool = False
    kind: str = SEARCH
    predicted_up: float = math.nan
    predicted_down: float = math.nan
    reach: float = math.nan
    lowest_replica_up: float = math.nan
    status: str = ""
    note: str = ""
    counts_clear: bool = False


@dataclass
class State:
    """B_fail, B_pass and whether the search of a site has settled."""
    b_fail: float = math.nan
    b_pass: float = math.nan
    settled: bool = False
    settled_reason: str = ""
    never_passed: bool = False
    in_use: list = field(default_factory=list)


class Grid:
    """The barriers start, start + step, ..., stop, with index arithmetic (no float drift)."""

    def __init__(self, start: float, stop: float, step: float):
        self.start, self.stop, self.step = float(start), float(stop), float(step)
        self.n = int(round((self.stop - self.start) / self.step))

    def value(self, i: int) -> float:
        return round(self.start + i * self.step, 6)

    def on(self, b: float) -> bool:
        i = int(round((b - self.start) / self.step))
        return 0 <= i <= self.n and abs(self.value(i) - b) < _TOL

    def above(self, b: float) -> float:
        """The next grid value above b (may exceed stop)."""
        return self.value(math.floor((b - self.start) / self.step + 1e-9) + 1)

    def floor(self, b: float) -> float:
        """b rounded down to the grid."""
        return self.value(math.floor((b - self.start) / self.step + 1e-9))


def _same(x: float, y: float) -> bool:
    return abs(x - y) < _TOL


def contradicts(x: Result, y: Result) -> bool:
    """True if results x and y cannot both hold: a FAIL at or above a PASS."""
    if x.verdict == FAIL and y.verdict == PASS:
        return x.barrier >= y.barrier - _TOL
    if x.verdict == PASS and y.verdict == FAIL:
        return y.barrier >= x.barrier - _TOL
    return False


def replay(history: Sequence[Result], grid: Grid) -> Tuple[List[Result], State]:
    """
    Apply rules (a)-(d) to a site's history, in round order.

    Returns:
        A copy of the history with ``status`` and ``note`` filled in (the
        caller's list is not changed), and the State after the last round.
    """
    hist = sorted((replace(r, status="", note="", counts_clear=False) for r in history),
                  key=lambda r: r.round)
    in_use: List[Result] = []
    previous: Optional[Result] = None
    for x in hist:
        if x.kind == CONFIRMATION:
            x.status, x.note = CONFIRMATION, "confirmation round: final verdict, not part of the search record"
            continue
        clear = x.clear
        if x.verdict == FAIL and not clear and (x.raised or x.seeded):
            how = " and ".join(w for w, on in (("raised", x.raised), ("seeded", x.seeded)) if on)
            x.status = ASIDE_C
            x.note = f"borderline FAIL in the first round after the barrier was {how} (c)"
            previous = x
            continue
        if (x.verdict == FAIL and not clear and previous is not None and previous.verdict == FAIL
                and not previous.clear and previous.status != ASIDE_C
                and _same(previous.barrier, x.barrier)):
            clear = True
            x.note = f"counts, with round {previous.round}, as one clear FAIL (d)"
        x.counts_clear = clear
        against = [y for y in in_use if contradicts(x, y)]
        if clear:
            for y in against:
                in_use.remove(y)
                y.status, y.note = ASIDE_A, f"contradicted by the clear result of round {x.round} (a)"
            x.status = IN_USE
            in_use.append(x)
        elif against:
            x.status = ASIDE_B
            x.note = "borderline, contradicts " + ", ".join(f"round {y.round}" for y in against) + " (b)"
        else:
            x.status = IN_USE
            in_use.append(x)
        previous = x
    return hist, state_of(in_use, grid)


def state_of(in_use: Sequence[Result], grid: Grid) -> State:
    """B_fail, B_pass and the settled state from the results in use."""
    s = State(in_use=list(in_use))
    fails = [y.barrier for y in in_use if y.verdict == FAIL]
    passes = [y for y in in_use if y.verdict == PASS]
    if fails:
        s.b_fail = max(fails)
    if passes:
        s.b_pass = min(y.barrier for y in passes)
    if passes and s.b_pass <= grid.start + _TOL:
        s.settled, s.settled_reason = True, f"passes at {grid.start:g}, the lowest barrier"
    elif fails and passes and _same(s.b_pass, grid.above(s.b_fail)):
        s.settled, s.settled_reason = True, f"B_pass {s.b_pass:g} is one grid step above B_fail {s.b_fail:g}"
    elif any(_same(y.barrier, s.b_pass) and _same(y.predicted_down, y.barrier) for y in passes):
        s.settled = True
        s.settled_reason = (f"passed at {s.b_pass:g} and its downward prediction says "
                            f"{grid.floor(s.b_pass - grid.step):g} fails")
    if fails and s.b_fail >= grid.stop - _TOL:
        s.never_passed = True
    return s


def _cap(nb: float, lo: float, hi: float, parts: List[str], lo_why: str, hi_why: str) -> float:
    """Keep nb inside [lo, hi], naming the bound that moved it."""
    if nb < lo - _TOL:
        parts.append(f"raised to {lo:g}, {lo_why}")
        nb = lo
    if nb > hi + _TOL:
        parts.append(f"lowered to {hi:g}, {hi_why}")
        nb = hi
    return nb


def next_barrier(hist: Sequence[Result], state: State, grid: Grid, changes: Optional[str] = None,
                 blind_raise: float = 0.0) -> Tuple[float, str, str]:
    """
    The barrier of the next search round, a short rule code and one sentence
    naming the rule.

    Args:
        hist, state: as returned by ``replay``.
        grid: the barrier grid.
        changes: what else changes for the site next round ('' = nothing,
            e.g. 'GLUT 473 moves 7.5→11.5'); None = not known.
        blind_raise: the fixed raise of a FAIL whose data reach no higher than
            the barrier just run, when nothing else changes for it.

    A FAIL whose data reach no higher than the barrier just run cannot be
    predicted. It is raised by one grid step if something else changes for it
    (or that is not known), else by ``blind_raise``; never beyond its
    prediction, B_pass or the top of the grid.
    """
    x = [r for r in hist if r.kind != CONFIRMATION][-1]
    current = x.barrier
    lo = grid.above(state.b_fail) if not math.isnan(state.b_fail) else grid.start
    hi = state.b_pass if not math.isnan(state.b_pass) else grid.stop
    hi_why = "B_pass" if not math.isnan(state.b_pass) else "the highest barrier"
    if state.settled:
        return state.b_pass, "settled", f"settled ({state.settled_reason}): stays at B_pass {state.b_pass:g}"
    if state.never_passed:
        return grid.stop, "never_passed", f"fails at {grid.stop:g}, the highest barrier: stays there (never passed)"
    if x.status == ASIDE_B:
        nb = min(max(current, lo), hi)
        return nb, "stay_b", f"{x.verdict} borderline, set aside (b): stays at {nb:g}"
    if x.verdict == PASS:
        if math.isnan(x.predicted_down):
            nb = min(max(current, lo), hi)
            return nb, "no_prediction", f"PASS without a downward prediction: stays at {nb:g}"
        parts = [f"PASS: downward prediction {x.predicted_down:g}"]
        nb = _cap(x.predicted_down, lo, hi, parts, "the next grid value above B_fail", hi_why)
        return nb, "predicted_down", "; ".join(parts)
    # a FAIL, in use or set aside by (c)
    aside_c = x.status == ASIDE_C
    floor = max(lo, grid.above(current)) if aside_c else lo
    why = "above the barrier just run (c)" if aside_c and floor > lo else "the next grid value above B_fail"
    average = (f"upward prediction {x.predicted_up:g}" if not math.isnan(x.predicted_up)
               else f"no barrier of the grid predicted to pass (counts as {grid.stop:g})")
    lowest = not x.counts_clear and not math.isnan(x.lowest_replica_up)
    if lowest:
        # a borderline FAIL: the smallest raise that one replica says is enough
        up = x.lowest_replica_up
        mean = f"{x.predicted_up:g}" if not math.isnan(x.predicted_up) else "none on the grid"
        up_text = f"lowest replica prediction {up:g} (the replicas' average predicts {mean})"
    else:
        up = x.predicted_up if not math.isnan(x.predicted_up) else grid.stop
        up_text = average
    head = ("borderline FAIL set aside (c)" if aside_c
            else "borderline FAIL" if not x.counts_clear else "FAIL")
    if not math.isnan(state.b_pass) and up >= state.b_pass - _TOL:
        low_end = state.b_fail if not math.isnan(state.b_fail) else current
        nb = grid.floor((low_end + state.b_pass) / 2)
        parts = [f"{head}: {up_text}, at or above B_pass {state.b_pass:g}; midpoint of {low_end:g} "
                 f"and {state.b_pass:g}, rounded down, {nb:g}"]
        code = "midpoint"
    else:
        parts = [f"{head}: {up_text}"]
        nb, code = up, "lowest_replica" if lowest else "predicted_up"
        blind = not math.isnan(x.reach) and x.reach <= current + _TOL
        if blind and changes == "" and blind_raise > 0:
            jump = grid.floor(min(current + blind_raise, grid.stop))
            parts.append(f"its data reach no higher than {current:g} and nothing else changes for it "
                         f"next round: fixed raise of {blind_raise:g}"
                         + (" (the prediction is lower)" if up < jump - _TOL else ""))
            nb, code = min(jump, up), "blind_raise"
        elif blind and changes:
            parts.append(f"its data reach no higher than {current:g}; one grid step, because {changes}")
            nb, code = x.reach, "capped_reach"
        elif not math.isnan(x.reach) and x.reach < up - _TOL:
            parts.append(f"capped at the data reach {x.reach:g}")
            nb, code = x.reach, "capped_reach"
    before = nb
    nb = _cap(nb, floor, hi, parts, why, hi_why)
    if nb > before + _TOL:
        code = "min_raise"
    return nb, ("aside_c_" + code) if aside_c else code, "; ".join(parts)


def next_kind(states: Sequence[State], search_rounds: int, max_search_rounds: int) -> str:
    """'confirmation' once every site has settled or ``max_search_rounds`` search rounds have run, else 'search'."""
    if all(s.settled for s in states) or search_rounds >= max_search_rounds:
        return CONFIRMATION
    return SEARCH


def confirmation_barrier(state: State, proposal: float) -> Tuple[float, str, str]:
    """The confirmation round: B_pass for a site that passed somewhere, else its latest proposal."""
    if not math.isnan(state.b_pass):
        return (state.b_pass, "confirm_b_pass",
                f"confirmation: runs at B_pass {state.b_pass:g}, the lowest barrier seen to pass")
    return proposal, "confirm_latest", f"confirmation: never passed, runs at its latest proposal {proposal:g}"


def confirmation_verdict(verdict: str, clear: bool) -> str:
    """The final verdict of a confirmation-round result."""
    if verdict == PASS:
        return "confirmed" if clear else "confirmed (borderline)"
    return "not confirmed" if clear else "not confirmed (borderline)"


# ----------------------------------------------------------------------------
# The record of a run of rounds, from the barrier_check.csv of every round
# ----------------------------------------------------------------------------
_KEY = ["chain", "resname", "resid"]


def _key(row) -> tuple:
    return (str(row.chain), str(row.resname), int(row.resid))


def site_histories(checks: pd.DataFrame) -> Dict[tuple, List[Result]]:
    """
    The history of every site, keyed by (chain, resname, resid), from the
    rows of ``barrier_check.csv`` of every round (columns chain, resname,
    resid, round, round_kind, barrier, seeded, verdict, clear,
    predicted_barrier, reach, and predicted_barrier_<replica> of every
    replica). "Raised" is read from consecutive barriers.
    """
    out: Dict[tuple, List[Result]] = {}
    by_replica = [c for c in checks.columns if c.startswith("predicted_barrier_")]
    lowest = checks[by_replica].min(axis=1, skipna=True) if by_replica else pd.Series(math.nan, checks.index)
    checks = checks.assign(lowest_replica_up_=lowest)
    for row in checks.sort_values("round").itertuples(index=False):
        hist = out.setdefault(_key(row), [])
        raised = bool(hist) and row.barrier > hist[-1].barrier + _TOL
        fails = row.verdict == FAIL
        hist.append(Result(round=int(row.round), barrier=float(row.barrier), verdict=row.verdict,
                           clear=bool(row.clear), raised=raised, seeded=bool(row.seeded),
                           kind=row.round_kind,
                           predicted_up=float(row.predicted_barrier) if fails else math.nan,
                           predicted_down=math.nan if fails else float(row.predicted_barrier),
                           reach=float(row.reach),
                           lowest_replica_up=float(row.lowest_replica_up_) if fails else math.nan))
    return out


def _state_text(state: State) -> str:
    if state.settled:
        return f"settled: {state.settled_reason}"
    return "never passed" if state.never_passed else "open"


def _name(key: tuple) -> str:
    chain, resname, resid = key
    return (f"{chain}:" if chain else "") + f"{resname} {resid}"


def build_record(checks: pd.DataFrame, grid: Grid,
                 neighbours: Optional[Dict[tuple, List[tuple]]] = None
                 ) -> Tuple[pd.DataFrame, Dict[tuple, Tuple[List[Result], State]]]:
    """
    The record: one row per site and round, rebuilt from every round's
    results, never edited.

    Args:
        checks: the rows of ``barrier_check.csv`` of every round.
        grid: the barrier grid.
        neighbours: {site key: [neighbour keys]}, or None.

    Returns:
        The record table, and {site key: (replayed history, State)}.
    """
    histories = site_histories(checks)
    barrier_at = {(_key(r), int(r.round)): float(r.barrier) for r in checks.itertuples(index=False)}
    rows, sites = [], {}
    for key, hist in histories.items():
        replayed, state = replay(hist, grid)
        sites[key] = (replayed, state)
        for i, x in enumerate(replayed):
            after = replay(hist[:i + 1], grid)[1]
            row = dict(zip(_KEY, key), round=x.round, round_kind=x.kind, barrier=x.barrier,
                       raised=x.raised, seeded=x.seeded, verdict=x.verdict, clear=x.clear,
                       predicted_up=x.predicted_up, lowest_replica_up=x.lowest_replica_up,
                       predicted_down=x.predicted_down, reach=x.reach, status=x.status, note=x.note, b_fail_after=after.b_fail,
                       b_pass_after=after.b_pass, state_after=_state_text(after))
            if neighbours is not None:
                row["neighbour_barriers"] = "; ".join(
                    f"{_name(n)} {barrier_at[(n, x.round)]:g}" for n in neighbours.get(key, [])
                    if (n, x.round) in barrier_at)
            rows.append(row)
    return pd.DataFrame(rows), sites


def next_barriers(checks: pd.DataFrame, grid: Grid, neighbours: Optional[Dict[tuple, List[tuple]]] = None,
                  blind_raise: float = BLIND_RAISE, max_search_rounds: int = MAX_SEARCH_ROUNDS
                  ) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """
    The record, and what follows the last round.

    After a search round: every site's next barrier, with the rule in words.
    Neighbours (when given) decide whether a failing site whose data reach no
    higher than its barrier moves by one grid step (a neighbour moves) or by
    ``blind_raise`` (nothing else changes); without them, ``blind_raise``.
    After the confirmation round: every site's final verdict.

    Returns:
        The record (see ``build_record``); the table of next barriers, or of
        final verdicts after the confirmation round; and a summary dict with
        this round's number and kind, the kind of the next round ('search',
        'confirmation' or 'none' after the confirmation round), the search
        rounds run, and the counts of settled and open sites.
    """
    record, sites = build_record(checks, grid, neighbours)
    last = int(checks["round"].max())
    latest = checks[checks["round"] == last]
    kind_now = str(latest.round_kind.iloc[0])
    search_rounds = int(checks.loc[checks.round_kind == SEARCH, "round"].nunique())
    keys = [_key(r) for r in latest.itertuples(index=False)]
    states = [sites[k][1] for k in keys]
    summary = dict(round=last, round_kind=kind_now, search_rounds=search_rounds,
                   max_search_rounds=max_search_rounds,
                   settled=sum(s.settled for s in states), open=sum(not s.settled for s in states))
    if kind_now == CONFIRMATION:
        rows = []
        for key, row in zip(keys, latest.itertuples(index=False)):
            rows.append(dict(zip(_KEY, key), barrier=float(row.barrier), verdict=row.verdict,
                             clear=bool(row.clear), final=confirmation_verdict(row.verdict, bool(row.clear))))
        summary.update(next_kind="none", reason="the confirmation round is the last round")
        return record, pd.DataFrame(rows), summary

    kind = next_kind(states, search_rounds, max_search_rounds)
    if all(s.settled for s in states):
        reason = "every site has settled"
    elif kind == CONFIRMATION:
        reason = f"{search_rounds} search rounds have run (--max-search-rounds {max_search_rounds})"
    else:
        reason = f"{summary['open']} site(s) have not settled"
    summary.update(next_kind=kind, reason=reason)

    now = {k: float(r.barrier) for k, r in zip(keys, latest.itertuples(index=False))}
    known = neighbours is not None
    # pass 1: who moves (a site without data reach moves either way); pass 2: decide, knowing
    # whether a neighbour moves
    first = {k: next_barrier(*sites[k], grid, None, blind_raise)[0] for k in keys}
    moving = {k for k in keys if abs(first[k] - now[k]) > _TOL}
    rows = []
    for key in keys:
        hist, state = sites[key]
        changes = "" if not known else "; ".join(
            f"{_name(n)} moves {now[n]:g}→{first[n]:g}" for n in neighbours.get(key, []) if n in moving)
        nb, code, rule = next_barrier(hist, state, grid, changes, blind_raise)
        proposal = nb
        if kind == CONFIRMATION:
            nb, code, rule = confirmation_barrier(state, nb)
        x = hist[-1]
        rows.append(dict(zip(_KEY, key), barrier=x.barrier, verdict=x.verdict, clear=x.clear,
                         status=x.status, b_fail=state.b_fail, b_pass=state.b_pass,
                         state=_state_text(state), settled=state.settled, proposal=proposal,
                         next_barrier=nb, change=nb - x.barrier, rule_code=code, rule=rule))
    table = pd.DataFrame(rows)
    if known:
        next_at = dict(zip(keys, table.next_barrier))
        table["neighbours_changing"] = [
            "; ".join(f"{_name(n)} {now[n]:g}→{next_at[n]:g}" for n in neighbours.get(k, [])
                      if n in next_at and abs(next_at[n] - now[n]) > _TOL) for k in keys]
    return record, table, summary
