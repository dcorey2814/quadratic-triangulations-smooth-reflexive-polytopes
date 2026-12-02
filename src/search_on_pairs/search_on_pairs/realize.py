"""Realise a winner graph by integer heights from scratch (regularity of a given triangulation's graph).

`gate` answers the same question near an anchor: its LP starts from all rows of the fibres that change,
which is the right thing for a few dozen changed fibres and hopeless for a graph that differs from the
baseline almost everywhere (a seed triangulation built combinatorially, say).  `realize` asks the question
cold.  Its LP is the phase-one feasibility problem

    min s   s.t.   Δ_r·(h0 + x) + s ≥ 1   for the active rows r,   s ≥ 0,   |x| ≤ B,

solved by HiGHS' interior point method (the active set is far too large for a cold simplex, and an interior
solution is what the exact rounding wants).  It starts from one row per fibre — the row most violated under
the baseline h0 — and grows by the worst violated row of every fibre after each solve (no cap), until no row
is violated (then the heights are rounded exactly and replayed) or the optimum s is positive (the active rows
are infeasible: the interior-point duals name the fibres involved; a vertex solve of the same LP gives an
exact Farkas certificate — the graph is not regular).

The baseline h0 is only the origin of the search (any generic height vector will do).  With `relax=True` an
infeasible system is not refuted: the fibres carrying the dual weight receive slack columns t_f ≥ 0 of cost 1
(Δ_r·(h0 + x) + s + t_{f(r)} ≥ 1 on their rows) and the LP continues, so that the result is a regular graph
agreeing with the target except on the *released* fibres (those whose winner changed) — a nearest regular
neighbour of a non-regular triangulation's graph.  Its degree-three counts (excess, possibly missing targets)
are recounted by the caller; a regular anchor with missing targets is what qtn's `--allow-missing` repair
mode is for.
"""
from __future__ import annotations

import os
import time

import numpy as np
from scipy import sparse

from .gate import _Rows, _exact_certificate
from .model import Geometry

__all__ = ["realize"]


class _FeasLP:
    """min s + Σ t_f  s.t.  Δ_r·x + s + t_{f(r)} ≥ 1 − gap0_r  (active rows), |x| ≤ B, s ≥ 0, t_f ≥ 0 for released fibres."""

    def __init__(self, R: _Rows, bound=1e7, threads=None):
        import highspy
        self.hp = highspy
        self.R = R
        self.n = R.G.N
        self.h = highspy.Highs()
        self.h.setOptionValue("output_flag", False)
        self.h.setOptionValue("threads", int(threads or min(8, os.cpu_count() or 1)))
        n = self.n
        inf = highspy.kHighsInf
        self.h.addVars(n + 1, np.r_[np.full(n, -bound), 0.0], np.r_[np.full(n, bound), inf])
        self.h.changeColsCost(n + 1, np.arange(n + 1, dtype=np.int32), np.r_[np.zeros(n), 1.0])
        self.rows = []                      # model row -> comparison row
        self.model_rows_of_fibre = {}       # fibre -> [model rows]
        self.slack_col_of_fibre = {}        # fibre -> model column of its slack

    def add_rows(self, rr):
        rr = np.asarray(rr, dtype=np.int64)
        if len(rr) == 0:
            return
        A = self.R.matrix(rr).tocsr()
        m = len(rr)
        blocks = [A, sparse.csr_matrix(np.ones((m, 1)))]
        ncol_extra = len(self.slack_col_of_fibre)
        if ncol_extra:
            fib = self.R.G.fid[rr]
            cols = np.array([self.slack_col_of_fibre.get(int(f), -1) for f in fib.tolist()])
            has = cols >= 0
            S = sparse.csr_matrix((np.ones(int(has.sum())), (np.flatnonzero(has), cols[has] - (self.n + 1))), shape=(m, ncol_extra))
            blocks.append(S)
        A_full = sparse.hstack(blocks, format="csr")
        lower = (1 - self.R.gap0[rr]).astype(float)
        upper = np.full(m, self.hp.kHighsInf)
        base = len(self.rows)
        self.h.addRows(m, lower, upper, A_full.nnz, A_full.indptr.astype(np.int32), A_full.indices.astype(np.int32), A_full.data)
        for i, r in enumerate(rr.tolist()):
            self.rows.append(int(r))
            self.model_rows_of_fibre.setdefault(int(self.R.G.fid[r]), []).append(base + i)

    def release(self, fibres):
        """add a slack column t_f (cost 1) to every row of the given fibres"""
        for f in fibres:
            f = int(f)
            if f in self.slack_col_of_fibre:
                continue
            mr = np.array(self.model_rows_of_fibre.get(f, []), dtype=np.int32)
            col = self.h.getNumCol()
            self.h.addCol(1.0, 0.0, self.hp.kHighsInf, len(mr), mr, np.ones(len(mr)))
            self.slack_col_of_fibre[f] = col

    def solve(self, seconds, crossover=False, log=None):
        """(x, s, t_by_fibre, duals, status) with status 'optimal' | 'unknown'."""
        hp = self.hp
        self.h.setOptionValue("solver", "ipm")
        self.h.setOptionValue("run_crossover", "on" if crossover else "off")
        # HiGHS' time limit is measured on the instance's cumulative run time
        self.h.setOptionValue("time_limit", float(self.h.getRunTime()) + max(1.0, float(seconds)))
        self.h.run()
        status = self.h.getModelStatus()
        if status != hp.HighsModelStatus.kOptimal:
            if log:
                log(f"  LP status {status} (ipm, crossover {'on' if crossover else 'off'})")
            if crossover:
                return None, None, None, None, "unknown"
            return self.solve(seconds, crossover=True, log=log)
        sol = self.h.getSolution()
        col = np.asarray(sol.col_value)
        n = self.n
        t = {f: float(col[c]) for f, c in self.slack_col_of_fibre.items()}
        return col[:n], float(col[n]), t, np.abs(np.asarray(sol.row_dual)), "optimal"


def realize(G: Geometry, h0, rows_target, *, seconds=3600.0, max_rounds=200, scale_tries=(4, 8, 16, 64, 256),
            relax=False, release_fraction=1e-3, max_released=5000, threads=None, log=None):
    """Returns a dict with `classification` (STRICT_CANDIDATE / EXACT_GLOBAL_INFEASIBLE / INCONCLUSIVE), `heights`
    and `min_gap` on success, `obstruction` on refutation, `released` (fibres whose winner differs from the target)
    with relax=True, and the iteration log."""
    started = time.monotonic()
    say = log or (lambda *a, **k: None)
    h0 = np.asarray(h0, dtype=np.int64)
    rows_target = np.asarray(rows_target, dtype=np.int64).copy()
    if G.square_failures(rows_target):
        raise ValueError("the proposal does not keep every square as a winner")
    R = _Rows(G, rows_target, h0)
    remaining = lambda: seconds - (time.monotonic() - started)

    def violated_all(x, t=None):
        """worst violated row of every fibre (no cap); rows of released fibres get their slack"""
        g = R.gaps(x)
        if t:
            tf = np.zeros(G.NF)
            for f, v in t.items():
                tf[f] = v
            g = g + tf[G.fid]
        g[R.is_winner] = np.inf
        bad = np.flatnonzero(g < 1.0 - 1e-6)
        if len(bad) == 0:
            return bad, float(g.min())
        f = G.fid[bad]
        order = np.lexsort((g[bad], f))
        bad = bad[order]
        f = f[order]
        first = np.r_[True, f[1:] != f[:-1]]
        return bad[first], float(g.min())

    v0, _ = violated_all(np.zeros(G.N))
    lp = _FeasLP(R, threads=threads)
    lp.add_rows(np.sort(v0))
    active = set(int(r) for r in v0.tolist())
    say(f"realize: {len(active)} initial rows (one per violated fibre under the baseline)")
    iterations = []
    classification = "INCONCLUSIVE"
    result = {"classification": classification, "released": []}
    rnd = 0
    while rnd < max_rounds:
        if remaining() <= 0:
            result.update(reason="time_limit")
            break
        x, s, t, y, status = lp.solve(remaining(), log=say)
        entry = {"round": rnd, "rows": len(active), "seconds": round(time.monotonic() - started, 1), "status": status}
        rnd += 1
        if status != "optimal":
            iterations.append(entry)
            result.update(reason="lp_unknown")
            break
        tsum = sum(t.values())
        entry.update(slack=s, released=len(t), released_slack=tsum)
        iterations.append(entry)
        say(f"round {rnd}: {len(active)} rows, s = {s:.3g}" + (f", {len(t)} released fibres (slack {tsum:.1f})" if t else "") + f", {round(time.monotonic() - started, 1)} s")
        if s > 1e-6:
            # the active rows are infeasible on their own
            ymax = y.max()
            rr = np.array(lp.rows, dtype=np.int64)
            sup = np.flatnonzero(y > release_fraction * ymax)
            fibres = sorted({int(G.fid[r]) for r in rr[sup].tolist()})
            if not relax or len(lp.slack_col_of_fibre) + len(fibres) > max_released:
                # exact certificate from a vertex solve
                xv, sv, tv, yv, stv = lp.solve(remaining(), crossover=True, log=say)
                cert = None
                if stv == "optimal" and sv > 1e-7:
                    support = np.flatnonzero(yv > 1e-9)
                    support = support[np.argsort(-yv[support])]
                    cert = _exact_certificate(G, R, rr[support], yv[support])
                classification = "EXACT_GLOBAL_INFEASIBLE" if cert else "INCONCLUSIVE"
                result.update(classification=classification, obstruction=cert, obstruction_rows=len(cert) if cert else None,
                              phase_one_slack=s, numerical_support_fibres=fibres)
                if not cert:
                    result.update(reason="certificate_not_exact" if not relax else "too_many_released")
                break
            lp.release(fibres)
            say(f"  infeasible: {len(fibres)} fibres carry the dual weight; released ({len(lp.slack_col_of_fibre)} in all)")
            continue
        worst, gmin = violated_all(x, t)
        if len(worst):
            if len(worst) <= 300:
                # the tail: a few fibres keep exposing one more row per solve — take all their rows at once
                new = []
                for g in np.unique(G.fid[worst]).tolist():
                    new.extend(int(r) for r in G.fibre_rows(g).tolist() if not R.is_winner[r] and int(r) not in active)
            else:
                new = [int(r) for r in worst.tolist() if int(r) not in active]
            if not new:
                result.update(reason="numerical_stall", min_gap_float=gmin)
                break
            lp.add_rows(np.array(new, dtype=np.int64))
            active.update(new)
            say(f"  separated {len(new)} rows of {len(worst)} fibres (worst gap {gmin:.3f})")
            continue
        # no violated row: round exactly; the fibres whose winner changes must be released ones
        released_set = set(lp.slack_col_of_fibre)
        done = False
        for scale in scale_tries:
            hz = scale * h0 + np.rint(scale * x).astype(np.int64)
            if np.abs(hz).max() >= 2 ** 61:
                continue
            rows_z, min_gap, ties = G.winners(hz, strict=False)
            if ties or (min_gap is not None and min_gap < 1):
                continue
            mism = np.flatnonzero(rows_z != rows_target)
            if all(int(g) in released_set for g in mism.tolist()):
                classification = "STRICT_CANDIDATE"
                result.update(classification=classification, heights=[int(v) for v in hz.tolist()],
                              min_gap=int(min_gap) if min_gap is not None else None, scale=scale,
                              released=[int(g) for g in mism.tolist()], released_candidates=len(released_set))
                done = True
                break
        if done:
            break
        hz = 4 * h0 + np.rint(4 * x).astype(np.int64)
        rows_z, _, _ = G.winners(hz, strict=False)
        bad_f = [g for g in np.flatnonzero(rows_z != rows_target).tolist() if g not in released_set]
        if not bad_f:
            result.update(reason="rounding_failed")
            break
        new = []
        for g in bad_f[:5000]:
            new.extend(int(r) for r in G.fibre_rows(g) if not R.is_winner[r] and int(r) not in active)
        lp.add_rows(np.array(new, dtype=np.int64))
        active.update(new)
        say(f"  rounding broke {len(bad_f)} fibres; {len(new)} rows added")
    else:
        result.update(reason="round_limit")
    result.update(rounds=len(iterations), active_rows=int(len(active)), iterations=iterations,
                  seconds=round(time.monotonic() - started, 1))
    return result
