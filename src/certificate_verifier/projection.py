"""Replay of a projection certificate (paper, Section 2.2; HPPS Theorem 2.10 = Theorem 2.1).

The document gives a unimodular matrix U (MATRIX, default the identity) and a sequence of coordinates to delete
(SEQUENCE, numbered in the current coordinates).  Starting from the facets of P in the coordinates y = U x and no
hyperplanes, each deletion of y_k

  * checks the hypothesis of Proposition 2.2: the coefficient of y_k in every facet and every hyperplane of the
    current subdivided polytope is 0, 1 or -1 (these contain the facet normals of every maximal cell);
  * checks that the current subdivision is a lattice subdivision (every vertex of every cell cut out by the
    hyperplanes is a lattice point) -- for the polytope itself at the first step, for the arrangement afterwards;
  * computes the facets of the image (Fourier-Motzkin candidates that are facet-defining on the projected
    vertices) and the pushed-forward hyperplanes (HPPS's four families, as in src/projection/Projection.jl).

The terminal polytope T, with its hyperplanes, must then carry a quadratic triangulation refining them; its
lattice points (lexicographic) are the points HEIGHTS refers to, and `criterion.check` verifies Proposition 3.6.
By Theorem 2.1, applied once per deletion from the last to the first, P has a quadratic triangulation.
"""
from __future__ import annotations

import itertools
from fractions import Fraction

from . import polytope as pt


def _delete(row, k):
    return row[:k] + row[k + 1:]


def _eliminate(first, second, k):
    s = [x - y for x, y in zip(first, second)] if first[k] == second[k] else [x + y for x, y in zip(first, second)]
    return _delete(s, k)


def _crosses(row, points):
    vals = [pt.value(row, p) for p in points]
    return any(v > 0 for v in vals) and any(v < 0 for v in vals)


def hyperplane_key(row):
    """A hyperplane as a primitive integer row whose first nonzero entry is positive."""
    ri = pt.primitive(pt.integral_row(row))
    first = next(x for x in ri if x != 0)
    return tuple(ri if first > 0 else [-x for x in ri])


def push_forward(F, W, k, V, PV):
    """The pushed-forward hyperplanes of the deletion of coordinate k (HPPS's four families):
    (a) a hyperplane not involving y_k; (b) two hyperplanes involving y_k, eliminated against each other, when
    the second cuts both halves of P made by the first; (c) a hyperplane eliminated against a facet involving
    y_k on which it separates vertices; (d) two facets involving y_k sharing a codimension-two face; each kept
    when it cuts the interior of the image."""
    d = len(F[0]) - 1
    cands = [_delete(w, k) for w in W if w[k] == 0]
    nonorth = [w for w in W if w[k] != 0]
    half = {}
    for j, w in enumerate(nonorth):
        for sign in (1, -1):
            half[(j, sign)] = pt.vertices(F + [[sign * x for x in w]])
    for j, first in enumerate(nonorth):
        for second in nonorth:
            if _crosses(second, half[(j, 1)]) and _crosses(second, half[(j, -1)]):
                cands.append(_eliminate(first, second, k))
        for f in F:
            if f[k] != 0 and _crosses(first, [v for v in V if pt.value(f, v) == 0]):
                cands.append(_eliminate(first, f, k))
    nf = [f for f in F if f[k] != 0]
    for a, b in itertools.combinations(nf, 2):
        common = [v for v in V if pt.value(a, v) == 0 and pt.value(b, v) == 0]
        if common and pt.affine_dimension(common) == d - 2:
            cands.append(_eliminate(a, b, k))
    return sorted({hyperplane_key(c) for c in cands if any(x != 0 for x in c[1:]) and _crosses(c, PV)})


def arrangement_is_lattice(F, W):
    """True when every vertex of every cell cut out of {F >= 0} by the hyperplanes W is a lattice point."""
    cells = [(F, pt.vertices(F))]
    for w in W:
        nxt = []
        for rows, V in cells:
            if _crosses(w, V):
                for sign in (1, -1):
                    r2 = rows + [[sign * x for x in w]]
                    nxt.append((r2, pt.vertices(r2)))
            else:
                nxt.append((rows, V))
        cells = nxt
    return all(pt.is_integral_point(v) for _, V in cells for v in V)


class Failure(Exception):
    pass


def replay(facets, U, sequence):
    """Replay the projection sequence; returns (terminal facets as integer rows, terminal hyperplanes, steps)."""
    d = len(facets[0]) - 1
    if U is not None:
        if len(U) != d or abs(pt.det(U)) != 1:
            raise Failure("MATRIX is not a unimodular %d x %d matrix" % (d, d))
        cur = pt.change_coordinates(pt.canon(facets), U)
    else:
        cur = pt.canon(facets)
    walls = []
    steps = []
    for step, k in enumerate(sequence):
        F = [pt.integral_row(r) for r in pt.rows_of(cur)]
        dim = len(F[0]) - 1
        if not 1 <= k <= dim:
            raise Failure("step %d: no coordinate %d in dimension %d" % (step + 1, k, dim))
        bad = [r for r in pt.rows_of(cur) + walls if abs(r[k]) > 1]   # primitive normals
        if bad:
            raise Failure("step %d: Proposition 2.2 fails, a facet or hyperplane has coefficient %d in y_%d"
                          % (step + 1, bad[0][k], k))
        V = pt.vertices(F)
        if step == 0:
            if not all(pt.is_integral_point(v) for v in V):
                raise Failure("the polytope has a nonlattice vertex")
        elif walls and not arrangement_is_lattice(F, walls):
            raise Failure("step %d: the subdivision has a nonlattice vertex" % (step + 1))
        PV = [list(t) for t in sorted({tuple(_delete(list(v), k - 1)) for v in V})]
        pos = [r for r in F if r[k] == 1]
        neg = [r for r in F if r[k] == -1]
        cands = [_delete(r, k) for r in F if r[k] == 0] + [_delete([x + y for x, y in zip(p, q)], k)
                                                           for p in pos for q in neg]
        facet_rows = [r for r in cands if any(x != 0 for x in r[1:]) and
                      pt.affine_dimension([v for v in PV if pt.value(r, v) == 0]) == dim - 2]
        new_walls = push_forward(F, walls, k, V, PV)
        steps.append({"deleted": k, "dimension": dim - 1, "hyperplanes": len(new_walls),
                      "facets": [pt.integral_row(r) for r in pt.rows_of(pt.canon(facet_rows))],
                      "walls": [list(w) for w in new_walls]})
        cur, walls = pt.canon(facet_rows), [list(w) for w in new_walls]
    T = [pt.integral_row(r) for r in pt.rows_of(cur)]
    return T, walls, steps
