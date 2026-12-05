"""Exact polyhedral computations on inequality systems, in integer and rational arithmetic.

A system is a list of rows (b, a_1, ..., a_d) meaning b + a.x >= 0.  Nothing here uses floating point
except `lattice_points`, which uses NumPy only to test integer points against integer rows.
"""
from __future__ import annotations

from fractions import Fraction
from math import gcd

import numpy as np


# ---------------------------------------------------------------------------------------------
# integer linear algebra

def lcm(a, b):
    return a // gcd(a, b) * b


def primitive(v):
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    return [x // g for x in v] if g > 1 else list(v)


def integral_row(row):
    """A row with rational entries scaled by a positive integer to an integral row."""
    den = 1
    for x in row:
        den = lcm(den, Fraction(x).denominator)
    return [int(Fraction(x) * den) for x in row]


def det(m):
    """Determinant of a square integer matrix (Bareiss, exact)."""
    a = [list(map(int, r)) for r in m]
    n = len(a)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            p = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if p is None:
                return 0
            a[k], a[p] = a[p], a[k]
            sign = -sign
        akk = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            row_i, row_k = a[i], a[k]
            for j in range(k + 1, n):
                row_i[j] = (row_i[j] * akk - aik * row_k[j]) // prev
        prev = akk
    return sign * a[n - 1][n - 1]


def rank(rows):
    """Rank of an integer (or rational) matrix, exactly."""
    a = [[Fraction(x) for x in r] for r in rows]
    if not a:
        return 0
    rk, cols = 0, len(a[0])
    for c in range(cols):
        p = next((r for r in range(rk, len(a)) if a[r][c] != 0), None)
        if p is None:
            continue
        a[rk], a[p] = a[p], a[rk]
        piv = a[rk]
        for r in range(rk + 1, len(a)):
            if a[r][c] != 0:
                f = a[r][c] / piv[c]
                a[r] = [x - f * y for x, y in zip(a[r], piv)]
        rk += 1
        if rk == len(a):
            break
    return rk


def solve(m, b):
    """The unique solution of the square system m x = b in rationals, or None if m is singular."""
    n = len(m)
    a = [[Fraction(x) for x in r] + [Fraction(y)] for r, y in zip(m, b)]
    for c in range(n):
        p = next((r for r in range(c, n) if a[r][c] != 0), None)
        if p is None:
            return None
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [x / piv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [r[n] for r in a]


def unimodular_inverse(m):
    """The integer inverse of a square integer matrix with determinant +-1; ValueError otherwise."""
    if abs(det(m)) != 1:
        raise ValueError("matrix is not unimodular")
    n = len(m)
    cols = [solve(m, [int(i == j) for i in range(n)]) for j in range(n)]
    return [[int(cols[j][i]) for j in range(n)] for i in range(n)]


def value(row, x):
    return row[0] + sum(a * y for a, y in zip(row[1:], x))


def affine_dimension(points):
    if not points:
        return -1
    p0 = points[0]
    return rank([[a - b for a, b in zip(p, p0)] for p in points[1:]]) if len(points) > 1 else 0


# ---------------------------------------------------------------------------------------------
# canonical inequality systems: {primitive integer normal: strongest constant}

def canon(rows):
    """Scale every row so that its normal is a primitive integer vector and keep, for each normal, the
    strongest (smallest) constant.  Rows with zero normal must have a nonnegative constant and are dropped."""
    out = {}
    for r in rows:
        b = Fraction(r[0])
        a = [Fraction(x) for x in r[1:]]
        den = 1
        for x in a:
            den = lcm(den, x.denominator)
        ai = [int(x * den) for x in a]
        g = 0
        for x in ai:
            g = gcd(g, abs(x))
        if g == 0:
            if b < 0:
                raise ValueError("an inequality with zero normal and negative constant")
            continue
        key = tuple(x // g for x in ai)
        c = b * den / g
        if key not in out or c < out[key]:
            out[key] = c
    return out


def rows_of(c):
    """A canonical system as rows [b, a...] (b a Fraction), sorted by normal."""
    return [[c[k]] + list(k) for k in sorted(c)]


def change_coordinates(c, M):
    """New coordinates y = M x for a unimodular M: the row b + a.x becomes b + (a M^-1).y."""
    Minv = unimodular_inverse(M)
    d = len(M)
    out = []
    for r in rows_of(c):
        a = r[1:]
        out.append([r[0]] + [sum(a[k] * Minv[k][j] for k in range(d)) for j in range(d)])
    return canon(out)


# ---------------------------------------------------------------------------------------------
# vertices: the double description method on the homogenized cone

def _bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def vertices(rows):
    """All vertices of the bounded polyhedron {x : b + a.x >= 0} as tuples of Fractions.

    Double description on the cone {(t, x) : t >= 0, b t + a.x >= 0} with the combinatorial adjacency
    test; exact integer arithmetic throughout.  Returns [] for an empty polyhedron; raises ValueError for
    an unbounded one or one that is not full-dimensional's cone is not pointed (not expected here)."""
    if not rows:
        raise ValueError("no inequalities")
    d = len(rows[0]) - 1
    H = [[1] + [0] * d] + [integral_row(r) for r in rows]
    m = len(H)
    # an initial basis of d+1 independent rows
    basis, work = [], []
    for i, h in enumerate(H):
        if rank(work + [h]) > len(work):
            work.append(h)
            basis.append(i)
            if len(basis) == d + 1:
                break
    if len(basis) < d + 1:
        raise ValueError("the cone is not pointed (polyhedron unbounded or not full-dimensional)")
    B = [H[i] for i in basis]
    rays, zsets = [], []
    for j in range(d + 1):
        col = solve(B, [int(k == j) for k in range(d + 1)])
        r = primitive(integral_row(col))
        rays.append(r)
        zsets.append(sum(1 << basis[k] for k in range(d + 1) if k != j))
    processed = 0
    for i in basis:
        processed |= 1 << i
    need = d - 1          # an adjacent pair is tight on a set of rank d - 1, in particular of size >= d - 1
    for i in range(m):
        if processed >> i & 1:
            continue
        h = H[i]
        vals = [sum(x * y for x, y in zip(h, r)) for r in rays]
        pos = [k for k, v in enumerate(vals) if v > 0]
        neg = [k for k, v in enumerate(vals) if v < 0]
        zero = [k for k, v in enumerate(vals) if v == 0]
        new_rays, new_z = [], []
        if pos and neg:
            for p in pos:
                zp = zsets[p]
                for q in neg:
                    z = zp & zsets[q]
                    if bin(z).count("1") < need:          # int.bit_count needs Python 3.10
                        continue
                    if any((zsets[k] & z) == z for k in range(len(rays)) if k != p and k != q):
                        continue
                    vp, vq = vals[p], -vals[q]
                    r = primitive([vp * a + vq * b for a, b in zip(rays[q], rays[p])])
                    new_rays.append(r)
                    new_z.append(z | (1 << i))
        keep = pos + zero
        rays = [rays[k] for k in keep] + new_rays
        zsets = [zsets[k] | ((1 << i) if vals[k] == 0 else 0) for k in keep] + new_z
        processed |= 1 << i
        if not rays:
            return []
    out = set()
    for r in rays:
        if r[0] <= 0:
            if any(r[1:]):
                raise ValueError("the polyhedron is unbounded")
            continue
        out.add(tuple(Fraction(x, r[0]) for x in r[1:]))
    return sorted(out)


def is_integral_point(v):
    return all(Fraction(x).denominator == 1 for x in v)


# ---------------------------------------------------------------------------------------------
# lattice points and volume

def lattice_points(rows, verts=None):
    """All lattice points of the polytope {b + a.x >= 0}, sorted lexicographically, as a NumPy array."""
    d = len(rows[0]) - 1
    V = verts if verts is not None else vertices(rows)
    lo = [int(np.floor(min(Fraction(v[i]) for v in V))) for i in range(d)]
    hi = [int(np.ceil(max(Fraction(v[i]) for v in V))) for i in range(d)]
    R = np.array([integral_row(r) for r in rows], dtype=object)
    if max(abs(int(x)) for x in R.flat) < 2 ** 40 and max(max(abs(l), abs(h)) for l, h in zip(lo, hi)) < 2 ** 15:
        R = R.astype(np.int64)
    b, A = R[:, 0], R[:, 1:]
    sizes = [h - l + 1 for l, h in zip(lo, hi)]
    # enumerate the box in lexicographic order, the last coordinate fastest, in chunks of whole prefixes
    inner = int(np.prod(sizes[1:])) if d > 1 else 1
    if inner > 50_000_000:
        raise ValueError("bounding box too large for enumeration")
    grids = np.indices(sizes[1:]).reshape(d - 1, -1).T + np.array(lo[1:]) if d > 1 else np.zeros((1, 0), dtype=np.int64)
    out = []
    for x1 in range(lo[0], hi[0] + 1):
        pts = np.concatenate([np.full((grids.shape[0], 1), x1, dtype=np.int64), grids.astype(np.int64)], axis=1)
        ok = np.all(pts @ A.T + b >= 0, axis=1)
        if ok.any():
            out.append(pts[ok])
    P = np.concatenate(out) if out else np.zeros((0, d), dtype=np.int64)
    return P


def normalized_volume(rows, verts=None):
    """Vol(P) in units of a unimodular simplex: the |det| sum over a pulling triangulation of the vertices,
    computed from the vertex-facet incidences (exact)."""
    V = [tuple(v) for v in (verts if verts is not None else vertices(rows))]
    d = len(rows[0]) - 1
    tight = [frozenset(k for k, v in enumerate(V) if value(r, v) == 0) for r in rows]
    # make the vertices integral for determinants: lattice polytopes only
    if not all(is_integral_point(v) for v in V):
        raise ValueError("volume of a non-lattice polytope")
    Vi = [[int(x) for x in v] for v in V]
    memo = {}

    def facets_of(face, k):
        """The (k-1)-dimensional faces of a k-dimensional face (a frozenset of vertex indices)."""
        out = set()
        for t in tight:
            g = face & t
            if len(g) < k or g == face or g in out:
                continue
            pts = [Vi[i] for i in sorted(g)]
            if affine_dimension(pts) == k - 1:
                out.add(g)
        return out

    def pull(face, k):
        key = face
        if key in memo:
            return memo[key]
        if k == 0:
            res = [[min(face)]]
        else:
            apex = min(face)
            res = []
            for g in facets_of(face, k):
                if apex in g:
                    continue
                for s in pull(g, k - 1):
                    res.append(s + [apex])
        memo[key] = res
        return res

    total = 0
    for s in pull(frozenset(range(len(V))), d):
        total += abs(det([[1] + Vi[i] for i in s]))
    return total
