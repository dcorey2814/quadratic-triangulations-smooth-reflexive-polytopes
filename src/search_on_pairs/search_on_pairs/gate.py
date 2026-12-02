"""The exact regularity gate (paper: the linear system (3.2) and the dependences (3.5); step Q5 of `pairs` (step P2 of Algorithm 3.11)).

Version 2.  Difference from the September 2026 program qtflag (not included): a proposal that selects a pair crossing an imposed
hyperplane is refused before any linear programme (`CROSSES_IMPOSED_HYPERPLANE`): it cannot be the graph of a
triangulation refining the imposed subdivision, whatever its heights.  The third outcome `INCONCLUSIVE`
remains; the pair search records how often it occurs (Algorithm 3.11 asks for an exact decision).


Question: given a proposed winner graph (one row per fibre, the squares forced), is there an integer
height vector whose winners are exactly these rows, with every comparison strict?  The answer is one
of

* `STRICT_CANDIDATE`   — yes; `heights` is an exact integer height vector, replayed in full
                          (every fibre's winner recomputed, minimum margin ≥ 1);
* `EXACT_GLOBAL_INFEASIBLE` — no; `obstruction` is an exact positive dependence
                          Σ λ_r Δ_r = 0 (λ_r positive integers) among comparison vectors
                          Δ_r = e_c + e_d − e_a − e_b of rows r = {c, d} against their fibre winners
                          {a, b}: any heights making all these winners strict would satisfy
                          0 = Σ λ_r Δ_r·h ≥ Σ λ_r > 0.  The certificate names only the winners it
                          uses, so it refutes the same winner pattern in every other graph (a no-good
                          clause for the block SAT);
* `INCONCLUSIVE`       — the LP ran out of time or rounds, or the numerical certificate could not be
                          made exact.

Method (the gate of the discovery, without its campaign scaffolding): comparisons are generated lazily.
The LP works on height changes x with h = h0 + x (h0 an exact baseline, normally the anchor):
phase one minimises a single slack s subject to Δ_r·x + s ≥ 1 − gap0_r for the active rows; rows
violated by the solution (the worst per fibre, from an exact scan of all fibres) are added until none
is.  Phase-one optimum 0 → an L1-smallest change is solved on the same rows and rounded exactly
(h = scale·h0 + round(scale·x), scale ≥ 4, so rounding costs at most 2 of a margin ≥ scale);
optimum > 0 → the dual weights give the support of a Farkas certificate, which is then recovered
exactly in rational arithmetic (kernel of the integer matrix of comparison vectors on the support).
"""
from __future__ import annotations

import time
from fractions import Fraction

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from .model import Geometry

__all__ = ["gate", "exact_replay", "verify_obstruction", "reduce_heights"]


def reduce_heights(G: Geometry, h, *, limit=2 ** 40):
    """Divide a large exact height vector by D = min_gap // 4 (rounded to nearest), which keeps every
    winner and leaves margins ≥ 3; repeated until max |h| < limit.  Returns (h, rows, min_gap)."""
    h = np.asarray(h, dtype=np.int64)
    rows, min_gap, ties = G.winners(h)
    while np.abs(h).max() >= limit:
        if min_gap is None or min_gap < 8:
            break
        D = int(min_gap) // 4
        hr = np.floor_divide(2 * h + D, 2 * D).astype(np.int64)
        rows_r, gap_r, ties_r = G.winners(hr, strict=False)
        if ties_r or not np.array_equal(rows_r, rows):
            break
        h, min_gap = hr, gap_r
    return h, rows, min_gap


# ---------------------------------------------------------------------------
# exact replay of a height vector against a target graph
# ---------------------------------------------------------------------------
def exact_replay(G: Geometry, h, rows_target):
    """(ok, min_gap, mismatched_fibres) for integer heights h against the target rows."""
    rows, min_gap, ties = G.winners(np.asarray(h, dtype=np.int64), strict=False)
    mism = np.flatnonzero(rows != rows_target)
    return (len(mism) == 0 and ties == 0 and (min_gap is None or min_gap >= 1)), min_gap, mism


# ---------------------------------------------------------------------------
# comparison rows
# ---------------------------------------------------------------------------
class _Rows:
    """Comparison vectors of the non-winner rows against the winner of their fibre."""

    def __init__(self, G: Geometry, rows_target, h0):
        self.G = G
        self.win = rows_target
        self.win_of_row = rows_target[G.fid]                 # winner row of each row's fibre
        self.is_winner = np.arange(G.M) == self.win_of_row
        H0 = G.pair_sums(h0)
        self.gap0 = H0 - H0[self.win_of_row]                 # exact int64 (the baseline is small)
        self.c = G.pa
        self.d = G.pb
        self.wa = G.pa[self.win_of_row]
        self.wb = G.pb[self.win_of_row]

    def matrix(self, rr):
        """Sparse (len(rr) x N) matrix with Δ_r = e_c + e_d − e_wa − e_wb on row r."""
        m = len(rr)
        data = np.concatenate([np.ones(m), np.ones(m), -np.ones(m), -np.ones(m)])
        ri = np.tile(np.arange(m), 4)
        ci = np.concatenate([self.c[rr], self.d[rr], self.wa[rr], self.wb[rr]])
        A = sparse.csr_matrix((data, (ri, ci)), shape=(m, self.G.N))
        A.sum_duplicates()
        A.eliminate_zeros()
        return A

    def gaps(self, x):
        """Δ_r·(h0 + x) for all rows (float)."""
        h = x
        return self.gap0 + (h[self.c] + h[self.d] - h[self.wa] - h[self.wb])

    def violated(self, x, *, margin=1.0, tol=1e-6, cap=2000):
        """Non-winner rows with Δ_r·(h0+x) < margin − tol: the worst per fibre, at most `cap`."""
        g = self.gaps(x)
        g[self.is_winner] = np.inf
        bad = np.flatnonzero(g < margin - tol)
        if len(bad) == 0:
            return bad, float(g.min())
        # worst per fibre
        f = self.G.fid[bad]
        order = np.lexsort((g[bad], f))
        bad = bad[order]
        f = f[order]
        first = np.r_[True, f[1:] != f[:-1]]
        worst = bad[first]
        if len(worst) > cap:
            worst = worst[np.argpartition(g[worst], cap)[:cap]]
        return worst, float(g.min())


# ---------------------------------------------------------------------------
# exact Farkas certificates
# ---------------------------------------------------------------------------
def _kernel_positive_vector(columns):
    """Given integer column vectors (as dicts point -> coefficient), return positive integers λ with
    Σ λ_i col_i = 0 and support on all columns, or None.  Exact rational Gaussian elimination."""
    k = len(columns)
    points = sorted({p for col in columns for p in col})
    idx = {p: i for i, p in enumerate(points)}
    # matrix rows = points, cols = comparison vectors
    A = [[Fraction(0)] * k for _ in points]
    for j, col in enumerate(columns):
        for p, v in col.items():
            A[idx[p]][j] = Fraction(v)
    # row reduce
    pivots = []
    r = 0
    for cidx in range(k):
        piv = next((i for i in range(r, len(A)) if A[i][cidx] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][cidx]
        A[r] = [v / pv for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][cidx] != 0:
                fac = A[i][cidx]
                A[i] = [a - fac * b for a, b in zip(A[i], A[r])]
        pivots.append(cidx)
        r += 1
        if r == len(A):
            break
    free = [j for j in range(k) if j not in pivots]
    if not free:
        return None
    basis = []
    for fj in free:
        v = [Fraction(0)] * k
        v[fj] = Fraction(1)
        for i, pj in enumerate(pivots):
            v[pj] = -A[i][fj]
        basis.append(v)
    # one-dimensional kernel: the generator must be of one sign
    if len(basis) == 1:
        v = basis[0]
        if all(x >= 0 for x in v) or all(x <= 0 for x in v):
            if any(x < 0 for x in v):
                v = [-x for x in v]
            return v
        return None
    # several dimensions: find a positive combination by a small LP in floats, then verify exactly
    B = np.array([[float(x) for x in v] for v in basis]).T       # k x dim
    dim = len(basis)
    # maximise t s.t. B μ ≥ t·1, Σ|μ| ≤ 1  (variables μ free, t); linprog: minimise -t
    c = np.r_[np.zeros(dim), -1.0]
    A_ub = np.hstack([-B, np.ones((k, 1))])
    b_ub = np.zeros(k)
    bounds = [(-1, 1)] * dim + [(0, 1)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.status != 0 or -res.fun <= 1e-9:
        return None
    mu = [Fraction(float(m)).limit_denominator(10 ** 6) for m in res.x[:dim]]
    v = [sum(mu[i] * basis[i][j] for i in range(dim)) for j in range(k)]
    if all(x > 0 for x in v):
        return v
    return None


def _integerize(v):
    den = 1
    for x in v:
        den = den * x.denominator // np.gcd(den, x.denominator)
    ints = [int(x * den) for x in v]
    g = 0
    for x in ints:
        g = np.gcd(g, abs(x))
    return [x // int(g) for x in ints] if g else ints


def verify_obstruction(G: Geometry, obstruction):
    """Exact check of a certificate: Σ λ_r (e_c + e_d − e_a − e_b) = 0 with all λ_r > 0 integers."""
    acc = {}
    for item in obstruction:
        lam = int(item["multiplier"])
        if lam <= 0:
            return False
        (a, b), (c, d) = item["winner"], item["alternative"]
        for p, s in ((c, 1), (d, 1), (a, -1), (b, -1)):
            acc[p] = acc.get(p, 0) + lam * s
    return all(v == 0 for v in acc.values()) and len(obstruction) > 0


def _exact_certificate(G: Geometry, R: _Rows, support_rows, weights):
    """Try to turn an LP dual support into an exact positive dependence; prune to a minimal core."""
    rows = [int(r) for r in support_rows]
    def column(r):
        col = {}
        for p, s in ((int(R.c[r]), 1), (int(R.d[r]), 1), (int(R.wa[r]), -1), (int(R.wb[r]), -1)):
            col[p] = col.get(p, 0) + s
        return {p: v for p, v in col.items() if v != 0}
    cols = [column(r) for r in rows]
    lam = _kernel_positive_vector(cols)
    if lam is None:
        # drop the lightest rows one at a time (numerical noise in the support)
        order = np.argsort(weights)
        for drop in order[: min(8, len(order) - 1)]:
            keep = [i for i in range(len(rows)) if i != drop]
            lam_k = _kernel_positive_vector([cols[i] for i in keep])
            if lam_k is not None:
                rows = [rows[i] for i in keep]
                lam = lam_k
                break
    if lam is None:
        return None
    lam = _integerize(lam)
    cert = [{"row": int(r), "fibre": int(G.fid[r]), "multiplier": int(l),
             "winner": [int(R.wa[r]), int(R.wb[r])], "alternative": [int(R.c[r]), int(R.d[r])]}
            for r, l in zip(rows, lam) if l > 0]
    return cert if verify_obstruction(G, cert) else None


# ---------------------------------------------------------------------------
# the gate
# ---------------------------------------------------------------------------
class _LP:
    """Incremental HiGHS model  min Σ(x⁺ + x⁻) + penalty·s  s.t.  Δ_r·(x⁺ − x⁻) + s ≥ 1 − gap0_r  (rows added lazily)."""

    def __init__(self, R: _Rows, penalty: float, *, solver=None, crossover=True):
        import highspy
        self.hp = highspy
        self.R = R
        self.n = R.G.N
        n = self.n
        self.h = highspy.Highs()
        self.h.setOptionValue("output_flag", False)
        self.h.setOptionValue("threads", 1)
        if solver:
            self.h.setOptionValue("solver", solver)             # "ipm" for large cold models (no warm start needed)
            if not crossover:
                self.h.setOptionValue("run_crossover", "off")
        inf = highspy.kHighsInf
        self.h.addVars(2 * n + 1, np.zeros(2 * n + 1), np.full(2 * n + 1, inf))
        self.h.changeColsCost(2 * n + 1, np.arange(2 * n + 1, dtype=np.int32), np.r_[np.ones(2 * n), penalty])
        self.rows = []

    def set_penalty(self, penalty):
        self.h.changeColCost(2 * self.n, float(penalty))

    def add_rows(self, rr):
        rr = np.asarray(rr, dtype=np.int64)
        if len(rr) == 0:
            return
        A = self.R.matrix(rr).tocsr()
        n = self.n
        # columns of x⁺ − x⁻ and s
        A_full = sparse.hstack([A, -A, np.ones((len(rr), 1))], format="csr")
        lower = (1 - self.R.gap0[rr]).astype(float)
        upper = np.full(len(rr), self.hp.kHighsInf)
        self.h.addRows(len(rr), lower, upper, A_full.nnz, A_full.indptr.astype(np.int32), A_full.indices.astype(np.int32), A_full.data)
        self.rows.extend(int(r) for r in rr.tolist())

    def solve(self, seconds):
        self.h.setOptionValue("time_limit", float(self.h.getRunTime()) + max(1.0, float(seconds)))   # cumulative in HiGHS
        self.h.run()
        status = self.h.getModelStatus()
        if status != self.hp.HighsModelStatus.kOptimal:
            return None
        sol = np.asarray(self.h.getSolution().col_value)
        n = self.n
        return sol[:n] - sol[n:2 * n], float(sol[2 * n])


def _phase_one(R: _Rows, rr, seconds, solver=None):
    """min s, x free, over the rows rr; returns (slack, duals) or None.  solver="ipm" (interior point with crossover,
    so that the duals are those of a vertex) for large cold row sets."""
    import highspy
    n = R.G.N
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    if solver:
        h.setOptionValue("solver", solver)
    inf = highspy.kHighsInf
    h.addVars(n + 1, np.r_[np.full(n, -inf), 0.0], np.full(n + 1, inf))
    h.changeColsCost(n + 1, np.arange(n + 1, dtype=np.int32), np.r_[np.zeros(n), 1.0])
    A = R.matrix(rr).tocsr()
    A_full = sparse.hstack([A, np.ones((len(rr), 1))], format="csr")
    h.addRows(len(rr), (1 - R.gap0[rr]).astype(float), np.full(len(rr), inf), A_full.nnz,
              A_full.indptr.astype(np.int32), A_full.indices.astype(np.int32), A_full.data)
    h.setOptionValue("time_limit", max(1.0, float(seconds)))
    h.run()
    if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
        return None
    sol = h.getSolution()
    return float(sol.col_value[n]), np.abs(np.asarray(sol.row_dual))


def gate(G: Geometry, h0, rows_target, *, seconds=900.0, pool=(), max_rounds=400, scale_tries=(4, 8, 16, 64, 256),
         penalty=1e6, separation_cap=4000, log=None):
    """Gate a proposed winner graph against the baseline heights h0 (exact int64, preferably small).

    Returns a dict with `classification` and, depending on it, `heights` (list of ints), `min_gap`,
    `obstruction` (list of {fibre, winner, alternative, multiplier}), `rounds`, `rows`, `seconds`.

    The LP  min Σ|x| + penalty·s  s.t. Δ_r·x + s ≥ 1 − gap0_r  is kept in HiGHS and grows by the rows the
    current solution violates (the worst per fibre, from an exact scan of all fibres), so every round
    is a warm-started dual simplex; the L1 term keeps the heights near h0.  A positive slack means the
    active rows are infeasible on their own; the phase-one LP (min s, x free) on those rows gives the
    dual weights of a Farkas certificate, which is then made exact in rational arithmetic.
    """
    started = time.monotonic()
    say = log or (lambda *a, **k: None)
    h0 = np.asarray(h0, dtype=np.int64)
    if np.abs(h0).max() >= 2 ** 40:
        h0, _, _ = reduce_heights(G, h0)
    rows_target = np.asarray(rows_target, dtype=np.int64)
    if G.square_failures(rows_target):
        raise ValueError("the proposal does not keep every square as a winner")
    if G.wall_crossings(rows_target):
        return {"classification": "CROSSES_IMPOSED_HYPERPLANE", "crossing_pairs": G.wall_crossings(rows_target),
                "rounds": 0, "rows": 0, "seconds": 0.0, "iterations": []}
    R = _Rows(G, rows_target, h0)
    base_rows, _, _ = G.winners(h0, strict=False)
    changed = np.flatnonzero(base_rows != rows_target)
    initial = set(int(r) for r in pool)
    for g in changed.tolist():
        initial.update(int(r) for r in G.fibre_rows(g) if not R.is_winner[r])
    v0, _ = R.violated(np.zeros(G.N), cap=separation_cap)
    initial.update(int(r) for r in v0)
    n = G.N
    lp = _LP(R, penalty)
    lp.add_rows(sorted(initial))
    active = set(initial)
    iterations = []
    classification = "INCONCLUSIVE"
    result = {"classification": classification, "changed_fibres": int(len(changed))}
    remaining = lambda: seconds - (time.monotonic() - started)
    for rnd in range(max_rounds):
        if remaining() <= 0:
            result.update(reason="time_limit")
            break
        out = lp.solve(remaining())
        entry = {"round": rnd, "rows": len(active), "seconds": round(time.monotonic() - started, 1)}
        if out is None:
            entry["status"] = str(lp.h.getModelStatus())
            iterations.append(entry)
            result.update(reason="lp_" + str(lp.h.getModelStatus()))
            break
        x, s_star = out
        entry.update(slack=s_star, l1=float(np.abs(x).sum()))
        iterations.append(entry)
        say(f"gate round {rnd}: {len(active)} rows, slack {s_star:.3g}, |x|_1 {np.abs(x).sum():.1f}")
        if s_star > 1e-7:
            rr = np.array(sorted(active), dtype=np.int64)
            p1 = _phase_one(R, rr, remaining())
            if p1 is None:
                result.update(reason="phase_one_failed")
                break
            s1, y = p1
            if s1 <= 1e-7:
                penalty *= 100.0
                lp.set_penalty(penalty)
                say(f"  slack from the penalty only; penalty -> {penalty:g}")
                if penalty > 1e14:
                    result.update(reason="penalty_exhausted")
                    break
                continue
            support = np.flatnonzero(y > 1e-9)
            support = support[np.argsort(-y[support])]
            cert = _exact_certificate(G, R, rr[support], y[support])
            if cert is None:
                result.update(reason="certificate_not_exact", numerical_support=int(len(support)))
                break
            classification = "EXACT_GLOBAL_INFEASIBLE"
            result.update(classification=classification, obstruction=cert, obstruction_rows=len(cert),
                          numerical_support=int(len(support)), phase_one_slack=s1)
            break
        worst, gmin = R.violated(x, cap=separation_cap)
        if len(worst):
            new = [int(r) for r in worst if int(r) not in active]
            if not new:
                result.update(reason="numerical_stall", min_gap_float=gmin)
                break
            lp.add_rows(new)
            active.update(new)
            say(f"  separated {len(new)} rows (worst gap {gmin:.3f})")
            continue
        for scale in scale_tries:
            hz = scale * h0 + np.rint(scale * x).astype(np.int64)
            if np.abs(hz).max() >= 2 ** 61:
                continue
            ok, min_gap, mism = exact_replay(G, hz, rows_target)
            if ok:
                classification = "STRICT_CANDIDATE"
                result.update(classification=classification, heights=[int(v) for v in hz.tolist()],
                              min_gap=int(min_gap) if min_gap is not None else None, scale=scale)
                break
        if classification == "STRICT_CANDIDATE":
            break
        hz = 4 * h0 + np.rint(4 * x).astype(np.int64)
        rows_z, _, _ = G.winners(hz, strict=False)
        bad_f = np.flatnonzero(rows_z != rows_target)
        if len(bad_f) == 0:
            result.update(reason="rounding_failed")
            break
        new = []
        for g in bad_f.tolist()[:2000]:
            new.extend(int(r) for r in G.fibre_rows(g) if not R.is_winner[r] and int(r) not in active)
        lp.add_rows(new)
        active.update(new)
        say(f"  rounding broke {len(bad_f)} fibres; {len(new)} rows added")
    else:
        result.update(reason="round_limit")
    result.update(rounds=len(iterations), rows=int(len(active)), iterations=iterations,
                  seconds=round(time.monotonic() - started, 1))
    return result
