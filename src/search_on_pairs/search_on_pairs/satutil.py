"""A SAT call with a time limit that is honoured by every back-end.

Version 1 limits its SAT calls with `threading.Timer(seconds, solver.interrupt)`.  With python-sat 1.9 the
CaDiCaL back-ends (the default, `cadical195`) do not implement `interrupt()`: the timer thread raises
`NotImplementedError` and the call runs until it finishes, however long that takes.  `timed_solve` uses the
interrupt where it exists and conflict budgets otherwise (slices of growing size, the learnt clauses are kept
between slices), so a limit of s seconds is overrun by at most one slice.
"""
from __future__ import annotations

import threading
import time

import os

__all__ = ["timed_solve", "now", "DET"]

# Deterministic mode (environment QT_DETERMINISTIC=1): every SAT time limit of s seconds becomes a budget of
# s * QT_CONFLICTS_PER_SECOND conflicts, and the clock that the search loops read (`now`) advances by the conflicts
# actually used.  The same inputs then give the same sequence of solver calls and the same answers on any day.
DET = os.environ.get("QT_DETERMINISTIC") == "1"
RATE = float(os.environ.get("QT_CONFLICTS_PER_SECOND", "200"))
TRACE = os.environ.get("QT_SAT_TRACE") == "1"
_virtual = [0.0]
TOTAL = {"calls": 0, "conflicts": 0, "limit": 0}


def now():
    return _virtual[0] if DET else time.time()


def _conflicts(S):
    try:
        return int(S.accum_stats()["conflicts"])
    except Exception:
        return None

_interrupt_ok = {}


def _supports_interrupt(S):
    key = type(S.solver).__name__ if hasattr(S, "solver") else type(S).__name__
    if key not in _interrupt_ok:
        try:
            S.interrupt()
            S.clear_interrupt()
            _interrupt_ok[key] = True
        except NotImplementedError:
            _interrupt_ok[key] = False
        except Exception:
            _interrupt_ok[key] = False
    return _interrupt_ok[key]


def timed_solve(S, assumptions, seconds, *, first_budget=20_000, max_budget=2_000_000):
    """True / False (the solver's answer, a core is available after False) or None (time limit)."""
    seconds = max(1.0, float(seconds))
    if DET or TRACE:
        c0 = _conflicts(S); w0 = time.monotonic()
    if DET:
        budget = max(1000, int(seconds * RATE))
        S.conf_budget(budget)
        ok = S.solve_limited(assumptions=assumptions, expect_interrupt=False)
        c1 = _conflicts(S)
        used = (c1 - c0) if (c0 is not None and c1 is not None) else (budget if ok is None else 0)
        _virtual[0] += used / RATE + 0.01
        TOTAL["calls"] += 1; TOTAL["conflicts"] += used; TOTAL["limit"] += ok is None
        if TRACE:
            print(f"    sat: {ok}, {used} conflicts (budget {budget}), {time.monotonic() - w0:.1f} s", flush=True)
        return ok
    if TRACE:
        def _tr(ok):
            c1 = _conflicts(S)
            print(f"    sat: {ok}, {None if c0 is None or c1 is None else c1 - c0} conflicts, {time.monotonic() - w0:.1f} s (limit {seconds:.0f} s)", flush=True)
            return ok
    else:
        _tr = lambda ok: ok
    if _supports_interrupt(S):
        tm = threading.Timer(seconds, S.interrupt)
        tm.start()
        ok = S.solve_limited(assumptions=assumptions, expect_interrupt=True)
        tm.cancel()
        try:
            S.clear_interrupt()
        except NotImplementedError:
            pass
        return _tr(ok)
    t0 = time.monotonic()
    budget = first_budget
    while True:
        S.conf_budget(budget)
        ok = S.solve_limited(assumptions=assumptions, expect_interrupt=False)
        if ok is not None:
            return _tr(ok)
        if time.monotonic() - t0 >= seconds:
            return _tr(None)
        budget = min(max_budget, 2 * budget)
