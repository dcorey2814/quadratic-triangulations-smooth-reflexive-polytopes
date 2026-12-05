"""The direct certificate criterion (paper, Proposition 3.6) for integer heights on the lattice points of a
lattice polytope, with optional hyperplanes that the triangulation must refine.

Input: the lattice points A of P in lexicographic order, integer heights h, the facets of P, hyperplanes W.
Checked, in exact integer arithmetic:

  1. in every nonempty quadratic fibre the monomial of least height is unique, and over 2a it is the square;
     the edges of the minimum height graph G_h are the nonsquare minimizers;
  2. no edge of G_h crosses a hyperplane of W (endpoints strictly on opposite sides);
  3. every maximal clique of G_h has n + 1 vertices and spans a unimodular simplex;
  4. (3.3): h(a) - l_s(a) >= 1 for every maximal clique s and every a in A not in s, where l_s is the affine
     function equal to h on s;
  5. the number of maximal cliques equals the normalized volume of P.

By Proposition 3.6 the clique complex of G_h is then a quadratic triangulation of P, and by 2 it refines the
subdivision cut out by W.  NumPy int64 is used only where a bound computed beforehand shows that no
intermediate value can exceed 2^62; otherwise Python integers are used.
"""
from __future__ import annotations

import numpy as np

LIMIT = 2 ** 62


class Failure(Exception):
    pass


def _winner_graph(A, h):
    """The edges of G_h as an (m, 2) array of indices i < j; Failure on a tie or a lost square."""
    n, d = A.shape
    lo = A.min(axis=0)
    span = (A.max(axis=0) - lo) * 2 + 1
    if float(np.prod(span.astype(float))) >= 2 ** 62:
        raise Failure("fibre keys do not fit 64 bits")
    radix = np.cumprod(np.concatenate([[1], span[:-1]])).astype(np.int64)
    Ah = (A - lo) @ radix          # key of a point; key(a) + key(b) = key of the fibre over a + b
    I, J = np.triu_indices(n)      # all pairs i <= j, squares included
    keys = Ah[I] + Ah[J]
    hs = h[I] + h[J]
    order = np.lexsort((hs, keys))
    keys, hs, I, J = keys[order], hs[order], I[order], J[order]
    first = np.ones(len(keys), dtype=bool)
    first[1:] = keys[1:] != keys[:-1]
    starts = np.flatnonzero(first)
    # a tie: the second entry of a fibre has the same height as the first
    second = starts + 1
    has2 = second < len(keys)
    has2[has2] &= ~first[second[has2]]
    ties = np.flatnonzero(has2)
    if len(ties) and np.any(hs[second[ties]] == hs[starts[ties]]):
        raise Failure("a quadratic fibre has two monomials of least height")
    wi, wj = I[starts], J[starts]
    # every square 2a must be the winner of its fibre
    sq = np.zeros(n, dtype=bool)
    sq[wi[wi == wj]] = True
    if not sq.all():
        raise Failure("a square is not the monomial of least height in its fibre")
    off = wi != wj
    return np.stack([wi[off], wj[off]], axis=1)


def _cliques(n, edges, size):
    """Generate the maximal cliques of the graph (Bron-Kerbosch with pivoting over a degeneracy order),
    as tuples of vertex indices; Failure as soon as one has a size other than `size`."""
    nbr = [0] * n
    deg = [0] * n
    for i, j in edges.tolist():
        nbr[i] |= 1 << j
        nbr[j] |= 1 << i
    for i in range(n):
        deg[i] = bin(nbr[i]).count("1")
    order = sorted(range(n), key=lambda v: deg[v])
    pos = {v: k for k, v in enumerate(order)}
    later = [0] * n
    for v in range(n):
        m = 0
        for u in _iter_bits(nbr[v]):
            if pos[u] > pos[v]:
                m |= 1 << u
        later[v] = m

    def expand(R, P, X):
        if not P:
            if not X:
                if len(R) != size:
                    raise Failure("a maximal clique of G_h has %d vertices, not %d" % (len(R), size))
                yield tuple(R)
            return
        PX = P | X
        best, u = -1, None
        for w in _iter_bits(PX):
            c = bin(P & nbr[w]).count("1")
            if c > best:
                best, u = c, w
        cand = P & ~nbr[u]
        for v in _iter_bits(cand):
            bit = 1 << v
            R.append(v)
            yield from expand(R, P & nbr[v], X & nbr[v])
            R.pop()
            P &= ~bit
            X |= bit

    for v in order:
        P = later[v]
        X = nbr[v] & ~P
        yield from expand([v], P, X)


def _iter_bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def _check_batch(S, A1, h, hmax):
    """Unimodularity and (3.3) for a batch of simplices S (B, n+1); A1 = [1 | A]."""
    B, k = S.shape
    M = A1[S]                                         # (B, k, k): rows [1, a] of the vertices
    try:
        Minv = np.rint(np.linalg.inv(M.astype(float))).astype(np.int64)
    except np.linalg.LinAlgError:                     # a clique of affinely dependent points
        raise Failure("a maximal clique does not span a unimodular simplex")
    eye = np.broadcast_to(np.eye(k, dtype=np.int64), (B, k, k))
    if not np.array_equal(np.einsum("bij,bjk->bik", M, Minv), eye):
        raise Failure("a maximal clique does not span a unimodular simplex")
    # the affine function l_s(x) = c . (1, x) with c = M^-1 h_s; bounds before int64 arithmetic
    mi = int(np.abs(Minv).max())
    amax = int(np.abs(A1).max())
    if k * mi * hmax * k * amax * 2 + hmax >= LIMIT:
        return _check_batch_exact(S, A1, h, Minv)
    c = np.einsum("bij,bj->bi", Minv, h[S])           # (B, k)
    L = A1 @ c.T                                      # (npts, B)
    slack = h[:, None] - L
    slack[S.T, np.arange(B)[None, :]] = np.iinfo(np.int64).max   # the vertices of s (slack 0) are exempt
    m = int(slack.min())
    if m < 1:
        raise Failure("(3.3) fails: a lattice point lies on or below the lifted hyperplane of a maximal clique")
    return m


def _check_batch_exact(S, A1, h, Minv):
    hh = [int(x) for x in h]
    A = A1.tolist()
    best = None
    for b in range(S.shape[0]):
        s = S[b].tolist()
        Mi = Minv[b].tolist()
        c = [sum(Mi[i][j] * hh[s[j]] for j in range(len(s))) for i in range(len(s))]
        ss = set(s)
        for p, row in enumerate(A):
            if p in ss:
                continue
            sl = hh[p] - sum(x * y for x, y in zip(c, row))
            if sl < 1:
                raise Failure("(3.3) fails: a lattice point lies on or below the lifted hyperplane of a maximal clique")
            best = sl if best is None else min(best, sl)
    return best


def check(A, heights, walls, volume, batch=None):
    """Run the criterion; returns a dict of statistics or raises Failure."""
    A = np.asarray(A, dtype=np.int64)
    n_pts, d = A.shape
    if len(heights) != n_pts:
        raise Failure("%d heights for %d lattice points" % (len(heights), n_pts))
    hmax = max(abs(int(x)) for x in heights)
    if 4 * hmax >= LIMIT:
        raise Failure("heights too large for this checker (|h| >= 2^60)")
    h = np.array([int(x) for x in heights], dtype=np.int64)
    edges = _winner_graph(A, h)
    for w in walls:
        s = np.sign(int(w[0]) + A @ np.array([int(x) for x in w[1:]], dtype=np.int64))
        if np.any(s[edges[:, 0]] * s[edges[:, 1]] < 0):
            raise Failure("an edge of G_h crosses an imposed hyperplane")
    A1 = np.concatenate([np.ones((n_pts, 1), dtype=np.int64), A], axis=1)
    k = d + 1
    if batch is None:
        batch = max(1, min(4096, 20_000_000 // max(n_pts, 1)))
    count, min_slack, buf = 0, None, []
    for clique in _cliques(n_pts, edges, k):
        buf.append(clique)
        if len(buf) == batch:
            m = _check_batch(np.array(buf, dtype=np.int64), A1, h, hmax)
            min_slack = m if min_slack is None else min(min_slack, m)
            count += len(buf)
            buf = []
            if count > volume:
                raise Failure("more maximal cliques than Vol(P) = %d" % volume)
    if buf:
        m = _check_batch(np.array(buf, dtype=np.int64), A1, h, hmax)
        min_slack = m if min_slack is None else min(min_slack, m)
        count += len(buf)
    if count != volume:
        raise Failure("%d maximal cliques, Vol(P) = %d" % (count, volume))
    return {"lattice_points": n_pts, "edges": int(len(edges)), "simplices": count, "min_slack": min_slack}
