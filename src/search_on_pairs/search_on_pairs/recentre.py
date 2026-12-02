"""Same-graph height re-centring (paper, Section 3.4, second paragraph on re-centring).

Version 2 adds `centre_graph`, which takes the graph instead of int64 heights, so that the height search can
re-centre from 128-bit heights.  As in version 1 the LP bounds the heights by [-1, 1] and maximizes the
smallest *normalized* difference (each difference divided by the Euclidean norm of its coefficient vector,
2 or sqrt 2), where the paper says "the smallest height difference".
"""
from __future__ import annotations

import time

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from .model import Geometry

__all__ = ["centre"]


def centre(G: Geometry, h, *, seconds=600.0, start_rows=250_000, add_rows=250_000, max_rounds=60, target_gap=16,
           log=None):
    """Return (new_heights or None, report) for integer heights h (int64)."""
    h0 = np.asarray(h, dtype=np.int64)
    win, min_gap, ties = G.winners(h0)
    # First rows ordered by the given height (fast when it works).  On some graphs reached by joint repairs the LP
    # built that way does not converge (T(3,5) at excess 66-54, 2026-11-22: no result in 9 minutes, and none in 8 hours
    # before the solver had a time limit) while a random first sample converges in six rounds; so fall back to it.
    from .satutil import DET
    if DET:
        hz, rep = centre_graph(G, win, hint=None, seconds=seconds, start_rows=start_rows, add_rows=add_rows, max_rounds=max_rounds,
                               target_gap=target_gap, log=log)
        rep["min_gap_before"] = int(min_gap) if min_gap is not None else None; rep["fallback"] = "random first rows (deterministic mode)"
        if hz is None: rep["time_limit_in_deterministic_mode"] = True
        return hz, rep
    hz, rep = centre_graph(G, win, hint=h0, seconds=0.4 * seconds, start_rows=start_rows, add_rows=add_rows, max_rounds=max_rounds,
                           target_gap=target_gap, log=log)
    if hz is None and rep.get("outcome") == "not_converged":
        hz, rep2 = centre_graph(G, win, hint=None, seconds=0.6 * seconds, start_rows=start_rows, add_rows=add_rows,
                                max_rounds=max_rounds, target_gap=target_gap, log=log)
        for k in ("min_gap_before", "p10_gap_before", "near_ties_before", "max_abs_before"):
            if rep.get(k) is not None: rep2[k] = rep[k]
        rep2["fallback"] = "random first rows"; rep2["lp_seconds"] = round(rep2.get("lp_seconds", 0) + rep.get("lp_seconds", 0), 1)
        rep = rep2
    return hz, rep


def centre_graph(G: Geometry, win, *, hint=None, seconds=600.0, start_rows=250_000, add_rows=250_000, max_rounds=60,
                 target_gap=16, log=None):
    """The same for a minimum height graph given by its selected rows `win` (one per fibre).  `hint` is any
    height vector realizing it (exact integers, or floats of heights too large for int64): it only orders the
    first rows of the row generation; without it the first rows are a random sample.  This is what the height
    search calls when it re-centres (Section 3.4), since its own heights may exceed 64 bits."""
    started = time.monotonic()
    say = log or (lambda *a, **k: None)
    win = np.asarray(win, dtype=np.int64)
    n = G.N
    comp = np.flatnonzero(np.arange(G.M) != win[G.fid])
    c, d = G.pa[comp], G.pb[comp]
    wa, wb = G.pa[win[G.fid[comp]]], G.pb[win[G.fid[comp]]]
    shared = (c == wa).astype(int) + (c == wb) + (d == wa) + (d == wb)
    norm = np.sqrt(np.where(shared == 0, 4.0, 2.0))

    def gaps(hh):
        return hh[c] + hh[d] - hh[wa] - hh[wb]

    report = {"rows": int(len(comp))}
    if hint is not None:
        exact = np.asarray(hint).dtype.kind in "iu"
        g0 = gaps(np.asarray(hint) if exact else np.asarray(hint, dtype=np.float64))
        if exact:
            report.update(min_gap_before=int(g0.min()), p10_gap_before=int(np.percentile(g0, 10)),
                          near_ties_before=int((g0 <= 10).sum()), max_abs_before=int(np.abs(np.asarray(hint)).max()))
            if g0.min() <= 0:
                raise ValueError("the input height is not strictly coherent")
        key = g0 / norm
    else:
        key = np.random.default_rng(1).random(len(comp))
    report.setdefault("min_gap_before", None); report.setdefault("near_ties_before", None); report.setdefault("max_abs_before", None)

    def build(rows):
        m = len(rows)
        data = np.concatenate([np.ones(m), np.ones(m), -np.ones(m), -np.ones(m), -norm[rows]])
        ri = np.tile(np.arange(m), 5)
        ci = np.concatenate([c[rows], d[rows], wa[rows], wb[rows], np.full(m, n)])
        A = sparse.csr_matrix((data, (ri, ci)), shape=(m, n + 1))
        A.sum_duplicates()
        return -A                                              # -(Δ·h) + norm·t ≤ 0  ⇔  Δ·h ≥ norm·t

    active = np.argsort(key)[:start_rows]
    bounds = [(-1, 1)] * n + [(0, None)]
    cobj = np.zeros(n + 1)
    cobj[n] = -1.0
    converged = False
    rounds = 0
    hf = None
    t = 0.0
    for rounds in range(1, max_rounds + 1):
        if time.monotonic() - started > seconds:
            break
        res = linprog(cobj, A_ub=build(active), b_ub=np.zeros(len(active)), bounds=bounds, method="highs-ipm",
                      options={"presolve": True, "time_limit": max(5.0, seconds - (time.monotonic() - started))})
        if res.status != 0:
            report.update(lp_status=int(res.status), lp_message=str(res.message))
            break
        hf = res.x[:n]
        t = float(res.x[n])
        gn = gaps(hf) / norm
        viol = np.flatnonzero(gn < t - 1e-7 * max(1.0, abs(t)))
        new = np.setdiff1d(viol, active)
        say(f"recentre round {rounds}: {len(active)} rows, margin {t:.3g}, violated {len(viol)} (new {len(new)})")
        if len(new) == 0:
            converged = True          # rows violated within the solver tolerance are already active
            break
        active = np.union1d(active, new[np.argsort(gn[new])[:add_rows]])
    report.update(rounds=rounds, active_rows=int(len(active)), lp_seconds=round(time.monotonic() - started, 1))
    if not converged or hf is None:
        report["outcome"] = "not_converged"
        return None, report
    gn = gaps(hf) / norm
    scale = float(target_gap) / (float(gn.min()) * np.sqrt(2.0))
    hz = np.rint(hf * scale).astype(np.int64)
    gz = gaps(hz)
    if gz.min() <= 0:
        report["outcome"] = "rounding_failed"
        return None, report
    win_z, _, ties_z = G.winners(hz, strict=False)
    if ties_z or not np.array_equal(win_z, win):
        report["outcome"] = "winner_mismatch"
        return None, report
    report.update(outcome="applied", lp_margin=t, min_gap_after=int(gz.min()), p10_gap_after=int(np.percentile(gz, 10)),
                  near_ties_after=int((gz <= 10).sum()), max_abs_after=int(np.abs(hz).max()))
    return hz, report
