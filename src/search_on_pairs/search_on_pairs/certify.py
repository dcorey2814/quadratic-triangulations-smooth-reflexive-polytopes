"""Step Q6 of `pairs` (step P4 of Algorithm 3.11): the exact check of Proposition 3.6 for a height vector.

From integer heights h the minimum height graph G_h is recomputed, and then, in exact integer arithmetic:

  (a) (3.1) holds and no selected pair crosses an imposed hyperplane;
  (b) every maximal clique of G_h (all of them, by Bron-Kerbosch) has d + 1 vertices and spans a unimodular
      simplex (an integer inverse of its homogeneous matrix is exhibited and multiplied back);
  (c) there are Vol(P) maximal cliques and every lattice point is a vertex.  Vol(P) is the problem file's
      `normalized_volume` if present, else it is computed here from the convex hull;
  (d) the lower-facet inequalities (3.3): h(a) - l_s(a) >= 1 for every maximal clique s and every point a not
      in s, with l_s the affine function agreeing with h on s.

Version 1 had no such step (its endgame left the geometric check to qtn/check.py, which enumerates the
(d+1)-cliques only and reads flagness off the cubic count).  The heights must fit 60 bits (the pair search
keeps them small); the arithmetic is int64 with explicit overflow guards.
"""
from __future__ import annotations

import sys
import time

import numpy as np

from .model import Geometry

__all__ = ["certify", "normalized_volume", "maximal_cliques"]


def _det_int(M):
    M = [[int(x) for x in row] for row in M]
    n = len(M)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if sw is None:
                return 0
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def normalized_volume(points):
    """Vol(P) in units of a unimodular simplex: a Delaunay triangulation of the vertices of P by qhull, with
    exact integer determinants, cross-checked against qhull's floating-point volume.  (Coning the hull's
    triangulated boundary from a vertex, as an earlier version did, can overcount when qhull's triangulations
    of non-simplicial facets overlap: 4425 instead of 4317 for the projection of F.6D.0803.)  Problem files
    written by the Julia package carry `normalized_volume`, computed exactly, and then this is not used."""
    from math import factorial
    from scipy.spatial import ConvexHull, Delaunay
    P = np.asarray(points, dtype=np.int64)
    hull = ConvexHull(P.astype(float))
    V = P[hull.vertices]
    tri = Delaunay(V.astype(float), qhull_options="Qt Qbb Qc Qz Q12")
    vol = sum(abs(_det_int([[1] + V[i].tolist() for i in s])) for s in tri.simplices.tolist())
    approx = hull.volume * factorial(P.shape[1])
    if abs(vol - approx) > 1e-6 * max(1.0, approx):
        raise ValueError(f"normalized volume: exact sum {vol} disagrees with qhull's {approx:.3f}; "
                         "put normalized_volume in the problem file")
    return vol


def maximal_cliques(n, edges):
    """All maximal cliques of the graph on 0..n-1 (Bron-Kerbosch with pivoting on Python-int bitsets)."""
    adj = [0] * n
    for a, b in np.asarray(edges, dtype=np.int64).tolist():
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    out = []
    sys.setrecursionlimit(10000)

    def bk(R, Pm, X):
        if not Pm:
            if not X:
                out.append(R)
            return
        best, bu = -1, 0
        cand = Pm | X
        while cand:
            u = cand.bit_length() - 1
            cand ^= 1 << u
            c = bin(Pm & adj[u]).count("1")          # int.bit_count needs Python 3.10
            if c > best:
                best, bu = c, u
        ext = Pm & ~adj[bu]
        while ext:
            v = ext.bit_length() - 1
            ext ^= 1 << v
            bk(R + (v,), Pm & adj[v], X & adj[v])
            Pm ^= 1 << v
            X |= 1 << v

    bk((), (1 << n) - 1, 0)
    return out


def certify(G: Geometry, h, *, with_simplices=False, log=None):
    """Returns a dict with `status` ("CERTIFIED" or "FAILED"), the counts, and with_simplices the list of maximal
    simplices (0-based point indices)."""
    say = log or (lambda *a, **k: None)
    T0 = time.time()
    h = np.asarray(h, dtype=np.int64)
    N, d = G.N, G.d
    rep = {"schema": "search_on_pairs.certificate.v1", "problem": G.name, "problem_sha256": G.problem_sha256, "points": int(N), "dimension": int(d),
           "proposition": "3.6"}
    if np.abs(h).max() >= 2 ** 60:
        rep.update(status="FAILED", reason="heights exceed 60 bits; recentre first")
        return rep
    rows, min_gap, ties = G.winners(h, strict=False)
    rep["degree_two"] = {"ties": int(ties), "min_gap": min_gap, "square_failures": G.square_failures(rows),
                         "pairs_crossing_an_imposed_hyperplane": G.wall_crossings(rows)}
    if ties or not G.admissible(rows):
        rep.update(status="FAILED", reason="not an admissible minimum height graph")
        return rep
    E = G.edges_from_rows(rows)
    cl = maximal_cliques(N, E)
    sizes = {}
    for c in cl:
        sizes[len(c)] = sizes.get(len(c), 0) + 1
    vol = G.normalized_volume if G.normalized_volume is not None else normalized_volume(G.points)
    rep["maximal_cliques"] = {"count": len(cl), "by_size": {str(k): v for k, v in sorted(sizes.items())}}
    rep["normalized_volume"] = int(vol)
    say(f"certify: {len(cl)} maximal cliques, sizes {sizes}, Vol(P) {vol}")
    if set(sizes) != {d + 1}:
        rep.update(status="FAILED", reason="a maximal clique does not have d + 1 vertices")
        return rep
    if len(cl) != vol:
        rep.update(status="FAILED", reason="the number of maximal cliques is not Vol(P)")
        return rep
    C = np.array(cl, dtype=np.int64)
    used = np.zeros(N, dtype=bool)
    used[C.ravel()] = True
    X = np.concatenate([np.ones((N, 1), dtype=np.int64), G.points], axis=1)
    D1 = d + 1
    eye = np.eye(D1, dtype=np.int64)
    hmax = int(np.abs(h).max())
    xmax = int(np.abs(X).max())
    bad_uni = bad_lower = 0
    minslack = None
    chunk = max(1, 4_000_000 // N)
    for s in range(0, len(C), chunk):
        cs = C[s:s + chunk]
        M = X[cs]
        with np.errstate(all="ignore"):
            Mf = np.linalg.inv(M.astype(np.float64))
        ok = np.isfinite(Mf).all(axis=(1, 2))
        Minv = np.zeros_like(M)
        Minv[ok] = np.rint(Mf[ok]).astype(np.int64)
        uni = ok & (np.einsum("mij,mjk->mik", M, Minv) == eye).all(axis=(1, 2))
        bad_uni += int((~uni).sum())
        if not uni.any():
            continue
        cs, Minv = cs[uni], Minv[uni]
        pmax = D1 * int(np.abs(Minv).max()) * hmax
        if pmax >= 2 ** 62 or D1 * xmax * pmax >= 2 ** 62:
            rep.update(status="FAILED", reason="int64 overflow guard: heights too large for the exact check; recentre first")
            return rep
        plane = np.einsum("mij,mj->mi", Minv, h[cs])
        gap = h[None, :] - plane @ X.T
        inside = np.zeros(gap.shape, dtype=bool)
        np.put_along_axis(inside, cs, True, axis=1)
        if (gap[inside] != 0).any():
            bad_lower += int(((gap != 0) & inside).any(axis=1).sum())
            continue
        g = np.where(inside, np.iinfo(np.int64).max, gap)
        mins = g.min(axis=1)
        bad_lower += int((mins < 1).sum())
        minslack = int(mins.min()) if minslack is None else min(minslack, int(mins.min()))
    rep["simplices"] = {"not_unimodular": bad_uni, "not_strict_lower_facet": bad_lower, "minimum_slack": minslack,
                        "all_points_used": bool(used.all())}
    okay = bad_uni == 0 and bad_lower == 0 and used.all()
    rep["status"] = "CERTIFIED" if okay else "FAILED"
    if not okay:
        rep["reason"] = "a maximal clique is not a unimodular strict lower facet, or a point is unused"
    rep["refines_imposed_subdivision"] = bool(okay)
    rep["heights"] = [int(x) for x in h.tolist()]
    rep["seconds"] = round(time.time() - T0, 2)
    if with_simplices and okay:
        rep["maximal_simplices"] = [list(map(int, c)) for c in cl]
    return rep
