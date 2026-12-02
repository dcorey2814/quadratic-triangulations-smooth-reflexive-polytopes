#!/usr/bin/env python3
"""Berggren's framing triangulation of the transportation polytope T(3,n), as the edge graph of the triangulation.

    python3 transportation/berggren.py 4 --out transportation/t34/framing_graph.regenerated.json
    python3 transportation/berggren.py 5 --out berggren_t35.json

T(3,n) is the polytope of nonnegative 3 x n integer matrices with row sums n and column sums 3.  It is the flow
polytope of the complete bipartite graph K_{3,n} with netflow n at every row and -3 at every column, and
Berggren's construction (J. Berggren, Framing triangulations for arbitrary integer flow polytopes,
arXiv:2605.24328) gives a unimodular triangulation of it from a framing: every row r receives n unit inflow
leaves (slots k = 0, ..., n-1), the out-edges of every row are ordered (the column order), and the 3n inflow
leaves carry a total order, the source priority.

* The layering of a table x is the unique noncrossing assignment of columns to slots: in row r the slots
  0, ..., n-1 receive the columns of the r-th row of x in the row's column order, column c repeated x_rc times.
* {x, y} is an edge of the triangulation iff (a) in every row the two non-decreasing sequences of column ranks
  interleave, and (b) the smaller layering L (at the leaf of highest priority where they differ) is the least
  layering built from the routes of L and M = the other one: for every leaf where L goes down to M there is no
  directed path back through the column transfers of strictly lower priority.

The edge graph of a unimodular triangulation has exactly one edge in every quadratic fibre that does not contain
a square, and none in the others; this is checked.  The points of the output are those of the polytope in the
coordinates of the corresponding problem file (transportation/t34/T34.problem.json, polyDB's coordinates, for
n = 4; the 3 x 5 tables of transportation/t35/make_problem.py for n = 5), with zero-based edges.

Priorities: for n = 4 the source order that gives the starting graph of the T(3,4) search (8,208 edges, cubic
excess 88); for n = 5 the priority recorded on 2026-08-28 (193,260 edges, 2,505,069 triangles, cubic excess
11,949).  Other priorities give other unimodular triangulations.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# lowest priority first; leaf n*r + k is slot k of row r
RECORDED_PRIORITY = {
    4: [7, 11, 0, 1, 8, 4, 6, 10, 3, 9, 2, 5],
    5: [3, 9, 13, 10, 0, 6, 14, 4, 8, 7, 11, 5, 2, 12, 1],
}


# T(3,4): the columns of `t34_tables` (ordered by polyDB's facet numbering) in the order of the recorded graph
T34_COLUMN_ORDER = [3, 0, 1, 2]


def layerings(tables, n, column_orders):
    """S[x, n r + k] = rank, in row r's column order, of the column at slot k of the layering of table x."""
    N = len(tables)
    S = np.zeros((N, 3 * n), dtype=np.int8)
    for r in range(3):
        cr = tables[:, r, :][:, np.asarray(column_orders[r])]
        seq = np.repeat(np.tile(np.arange(n), N), cr.ravel()).reshape(N, n)
        S[:, n * r:n * r + n] = seq
    return S


def framing_edges(tables, priority, column_orders=None, chunk=1_000_000):
    """Edges (i, j), i < j, of Berggren's framing triangulation of the tables (an (N, 3, n) array)."""
    N, _, n = tables.shape
    if column_orders is None:
        column_orders = [list(range(n)) for _ in range(3)]
    order = [int(s) for s in priority]
    assert sorted(order) == list(range(3 * n))
    S = layerings(tables, n, column_orders)
    col_of_rank = np.array([np.asarray(column_orders[r]) for r in range(3)])
    row_of_leaf = np.arange(3 * n) // n
    I, J = np.triu_indices(N, k=1)
    out = []
    for s0 in range(0, len(I), chunk):
        A, B = I[s0:s0 + chunk], J[s0:s0 + chunk]
        SA, SB = S[A], S[B]
        ok = np.ones(len(A), dtype=bool)
        for r in range(3):
            a, b = SA[:, n * r:n * r + n], SB[:, n * r:n * r + n]
            ok &= (a[:, :-1] <= b[:, 1:]).all(axis=1) & (b[:, :-1] <= a[:, 1:]).all(axis=1)
        idx = np.flatnonzero(ok)
        if not len(idx):
            continue
        SA, SB = SA[idx], SB[idx]
        P = len(idx)
        diff = SA != SB
        sigma = np.zeros(P, dtype=np.int8)
        for s in order:
            d = diff[:, s]
            sigma[d] = np.where(SA[d, s] < SB[d, s], 1, -1).astype(np.int8)
        reach = np.zeros((P, n, n), dtype=bool)
        fail = np.zeros(P, dtype=bool)
        ar = np.arange(P)
        for s in order:
            d = diff[:, s]
            if not d.any():
                continue
            r = row_of_leaf[s]
            ra, rb = SA[:, s].astype(np.int64), SB[:, s].astype(np.int64)
            rl, rm = np.where(sigma > 0, ra, rb), np.where(sigma > 0, rb, ra)
            u, v = col_of_rank[r][rl], col_of_rank[r][rm]
            fail |= d & (rm < rl) & reach[ar, v, u]
            sel = np.flatnonzero(d)
            us, vs, an = u[sel], v[sel], np.arange(len(sel))
            Rs = reach[sel]
            to_u = Rs[an, :, us]
            to_u[an, us] = True
            from_v = Rs[an, vs, :]
            from_v[an, vs] = True
            reach[sel] = Rs | (to_u[:, :, None] & from_v[:, None, :])
        good = idx[~fail]
        out.append(np.stack([A[good], B[good]], axis=1))
    return np.concatenate(out) if out else np.zeros((0, 2), dtype=np.int64)


def check_one_edge_per_fibre(points, edges):
    """Exactly one edge in every quadratic fibre without a square, none in the fibres with a square."""
    P = np.asarray(points, dtype=np.int64)
    lo = P.min(axis=0)
    span = (P.max(axis=0) - lo) * 2 + 1
    radix = np.cumprod(np.concatenate([[1], span[:-1]])).astype(np.int64)
    key = (P - lo) @ radix
    I, J = np.triu_indices(len(P), k=1)
    allk = key[I] + key[J]
    squares = set((2 * key).tolist())
    fibres = set(allk.tolist()) - squares
    ek = (key[edges[:, 0]] + key[edges[:, 1]]).tolist()
    if len(ek) != len(set(ek)) or set(ek) != fibres:
        raise AssertionError("not the edge graph of a unimodular triangulation")


def t34_tables(points, facets):
    """Tables of the points of T(3,4) in polyDB's coordinates: the facet slacks arranged by rows and columns."""
    import itertools
    F = np.asarray(facets)
    X = np.asarray(points)
    slack = F[:, 0][None, :] + X @ F[:, 1:].T
    rows = [c for c in itertools.combinations(range(12), 4) if np.all(slack[:, list(c)].sum(1) == 4)]
    cols = [c for c in itertools.combinations(range(12), 3) if np.all(slack[:, list(c)].sum(1) == 3)]
    assert len(rows) == 3 and len(cols) == 4
    T = np.zeros((len(X), 3, 4), dtype=np.int64)
    for r, rs in enumerate(rows):
        for c, cs in enumerate(cols):
            (f,) = set(rs) & set(cs)
            T[:, r, c] = slack[:, f]
    return T


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("n", type=int, choices=[4, 5])
    ap.add_argument("--out", required=True)
    ap.add_argument("--priority", default=None, help="comma-separated leaves n*r+k, lowest priority first")
    a = ap.parse_args(argv)
    if a.n == 4:
        prob = json.loads((HERE / "t34" / "T34.problem.json").read_text())
        points = prob["points"]
        tables = t34_tables(points, prob["facets"])[:, :, T34_COLUMN_ORDER]
    else:
        sys.path.insert(0, str(HERE / "t35"))
        import make_problem
        points = make_problem.tables()
        tables = np.asarray(points, dtype=np.int64).reshape(len(points), 3, 5)
    pri = [int(x) for x in a.priority.split(",")] if a.priority else RECORDED_PRIORITY[a.n]
    edges = framing_edges(tables, pri)
    check_one_edge_per_fibre(points, edges)
    payload = json.dumps({"construction": "Berggren framing triangulation of T(3,%d)" % a.n,
                          "priority_lowest_first": pri, "points": points, "edges": edges.tolist()})
    if a.out.endswith(".gz"):
        import gzip
        with gzip.open(a.out, "wt") as f:
            f.write(payload)
    else:
        Path(a.out).write_text(payload)
    print("T(3,%d): %d points, %d edges (one in every quadratic fibre without a square)" % (a.n, len(points), len(edges)))


if __name__ == "__main__":
    main()
