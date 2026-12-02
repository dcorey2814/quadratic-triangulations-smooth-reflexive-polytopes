"""Replay of a structural certificate (paper, Section 2.1): the steps of a proof tree in preorder.

Every node is an inequality system, taken up to scaling (`polytope.canon`).  Each method checks the hypotheses
of its theorem on the node and computes the children; the leaves are polytopes with known quadratic
triangulations.  A node is *smooth reflexive* when it is the root, or when its parent is and all its constants
are 1 (this is what a `known_smooth_reflexive_base` leaf requires; smoothness and integrality pass to the bases
of chimneys, products and simplex fibres).

  unit_chimney c            exactly two facets involve x_c, with coefficients +1 and -1 and integral constants;
                            the child is the Fourier-Motzkin elimination of x_c (HPPS Theorem 2.8)
  unit_chimney_direction M  M unimodular; then unit_chimney in y_1 for y = M x
  interval_product M        M unimodular; in y = M x exactly two facets involve y_1, with opposite normals,
                            coefficients +-1 in y_1 and constants 1: -1 <= y_1 + a.y' <= 1; P = Q x [-1, 1]
                            (HPPS Proposition 2.11)
  cartesian_product blocks  the blocks partition the coordinates and every facet involves exactly one block;
                            P is the product of the factors (HPPS Proposition 2.11)
  simplex_fiber F           2 <= |F| <= d - 1; for c in F exactly two facets involve x_c: x_c <= b_c (normal -e_c)
                            and one exceptional facet, the same for all c in F, with coefficient +1 on F; integral
                            constants; P is an iterated unit chimney over the base given by the remaining facets,
                            and the inequality left by eliminating F is strictly positive on that base (checked by
                            an exact dual certificate or the base's vertices)
  type_a M                  constants integral, M unimodular, (M a, -sum M a) a root of A_d for every facet normal a
                            (HPPS Theorem 3.3)
  known_smooth_reflexive_base   smooth reflexive node of dimension < dim P with all constants 1 (induction)
  quadratic_polygon         dimension 2, lattice vertices, a unimodular triangle or at least four boundary lattice
                            points (HPPS Proposition 2.25)
  integral_interval         dimension 1 with integral endpoints
"""
from __future__ import annotations

from fractions import Fraction
from math import gcd

from . import polytope as pt


class Failure(Exception):
    pass


def _dim(c):
    return len(next(iter(c)))


def _unit(c):
    return all(b == 1 for b in c.values())


def _unit_chimney(c, k):
    rows = pt.rows_of(c)
    sup = [r for r in rows if r[k] != 0]
    if sorted(r[k] for r in sup) != [-1, 1]:
        raise Failure("x_%d is not a unit chimney coordinate" % k)
    if any(Fraction(r[0]).denominator != 1 for r in sup):
        raise Failure("unit chimney with a nonintegral constant")
    child = [r[:k] + r[k + 1:] for r in rows if r[k] == 0]
    s = [x + y for x, y in zip(sup[0], sup[1])]
    child.append(s[:k] + s[k + 1:])
    return pt.canon(child)


def _strictly_positive_on(side_rows, g, n):
    """True when g + n.y > 0 on the polytope {side_rows >= 0}: an exact dual certificate from a linear programme
    (n = sum lam_i a_i, lam >= 0, g - sum lam_i b_i > 0), else the polytope's vertices."""
    if not any(n):
        return g > 0
    try:
        import numpy as np
        from scipy.optimize import linprog
        A = np.array([[float(x) for x in r[1:]] for r in side_rows])
        b = np.array([float(r[0]) for r in side_rows])
        # dual: maximize -sum lam_i b_i  s.t. A^T lam = n, lam >= 0   (then g + n.y >= g - sum lam_i b_i)
        res = linprog(b, A_eq=A.T, b_eq=np.array([float(x) for x in n]), bounds=(0, None), method="highs")
        if res.status == 0:
            support = [i for i, v in enumerate(res.x) if v > 1e-9]
            # exact: solve the support's equations for lam (least squares system with exact rationals)
            lam = _exact_nonnegative_combination([side_rows[i][1:] for i in support], n)
            if lam is not None:
                bound = g - sum(l * Fraction(side_rows[i][0]) for l, i in zip(lam, support))
                if bound > 0:
                    return True
    except Exception:
        pass
    V = pt.vertices(side_rows)
    return all(g + sum(Fraction(a) * x for a, x in zip(n, v)) > 0 for v in V)


def _exact_nonnegative_combination(vectors, target):
    """lam >= 0 with sum lam_i vectors_i = target exactly, using a maximal independent subset, or None."""
    idx, work = [], []
    for i, v in enumerate(vectors):
        if pt.rank(work + [v]) > len(work):
            work.append(v)
            idx.append(i)
    if not work:
        return None
    d = len(target)
    # solve work^T lam = target on the coordinates where work^T has full row rank
    cols = []
    for j in range(d):
        trial = cols + [j]
        if pt.rank([[work[i][c] for c in trial] for i in range(len(work))]) > len(cols):
            cols = trial
        if len(cols) == len(work):
            break
    M = [[work[i][c] for i in range(len(work))] for c in cols]
    lam = pt.solve(M, [target[c] for c in cols])
    if lam is None or any(l < 0 for l in lam):
        return None
    if any(sum(l * w[j] for l, w in zip(lam, work)) != target[j] for j in range(d)):
        return None
    full = [Fraction(0)] * len(vectors)
    for l, i in zip(lam, idx):
        full[i] = l
    return full


def _simplex_fiber(c, F):
    d = _dim(c)
    F = sorted(set(F))
    if not 2 <= len(F) <= d - 1 or any(not 1 <= k <= d for k in F):
        raise Failure("simplex fiber coordinates %s out of range" % F)
    rows = pt.rows_of(c)
    exceptional = None
    distinguished = []
    for k in F:
        sup = [i for i, r in enumerate(rows) if r[k] != 0]
        neg = [i for i in sup if list(rows[i][1:]) == [(-1 if j == k else 0) for j in range(1, d + 1)]]
        pos = [i for i in sup if rows[i][k] == 1 and i not in neg]
        if len(sup) != 2 or len(neg) != 1 or len(pos) != 1:
            raise Failure("x_%d is not a simplex fiber coordinate" % k)
        if exceptional is None:
            exceptional = pos[0]
        elif exceptional != pos[0]:
            raise Failure("the fiber coordinates have different exceptional facets")
        distinguished.append(neg[0])
    special = distinguished + [exceptional]
    if any(Fraction(rows[i][0]).denominator != 1 for i in special):
        raise Failure("simplex fiber with a nonintegral constant")
    keep = [j for j in range(1, d + 1) if j not in F]
    side = [[r[0]] + [r[j] for j in keep] for i, r in enumerate(rows) if i not in special]
    g = sum(Fraction(rows[i][0]) for i in special)
    n = [rows[exceptional][j] for j in keep]
    if not side:
        raise Failure("simplex fiber with no base facets")
    if not _strictly_positive_on(side, g, n):
        raise Failure("the simplex-gap inequality is not strictly positive on the base")
    return pt.canon(side)


def _type_a(c, M):
    d = _dim(c)
    if any(Fraction(b).denominator != 1 for b in c.values()):
        raise Failure("type A with a nonintegral constant")
    if len(M) != d or abs(pt.det(M)) != 1:
        raise Failure("type A map is not unimodular")
    for a in c:
        v = [sum(M[r][k] * a[k] for k in range(d)) for r in range(d)]
        nz = sorted(x for x in v + [-sum(v)] if x != 0)
        if nz != [-1, 1]:
            raise Failure("type A map sends the normal %s to %s, not a root of A_d" % (a, v))


def _polygon(c):
    rows = pt.rows_of(c)
    V = pt.vertices(rows)
    if len(V) < 3 or not all(pt.is_integral_point(v) for v in V):
        raise Failure("polygon without lattice vertices")
    # order the vertices around the polygon
    cx = sum(Fraction(v[0]) for v in V) / len(V)
    cy = sum(Fraction(v[1]) for v in V) / len(V)
    import math
    Vs = sorted(V, key=lambda v: math.atan2(float(v[1] - cy), float(v[0] - cx)))
    Vi = [(int(v[0]), int(v[1])) for v in Vs]
    m = len(Vi)
    area = abs(sum(Vi[i][0] * Vi[(i + 1) % m][1] - Vi[i][1] * Vi[(i + 1) % m][0] for i in range(m)))
    boundary = sum(gcd(abs(Vi[(i + 1) % m][0] - Vi[i][0]), abs(Vi[(i + 1) % m][1] - Vi[i][1])) for i in range(m))
    if not (area == 1 or boundary >= 4):
        raise Failure("polygon with fewer than four boundary lattice points")


def _interval(c):
    lower, upper = None, None
    for a, b in c.items():
        if a[0] > 0:
            v = Fraction(-b, a[0])
            lower = v if lower is None else max(lower, v)
        else:
            v = Fraction(b, -a[0])
            upper = v if upper is None else min(upper, v)
    if lower is None or upper is None or lower > upper or lower.denominator != 1 or upper.denominator != 1:
        raise Failure("not a lattice interval")


def replay(facets, dimension, steps, trace=None):
    """Replay the steps; returns a dict of method counts or raises Failure.  If `trace` is a list, one record per
    node (method, depth, dimension, facets as integer rows) is appended to it."""
    pos = [0]
    counts = {}

    def visit(c, smooth_reflexive, depth=0):
        if pos[0] >= len(steps):
            raise Failure("the methods imply more nodes than the document has")
        s = steps[pos[0]]
        pos[0] += 1
        m = s.get("METHOD")
        counts[m] = counts.get(m, 0) + 1
        d = _dim(c)
        if trace is not None:
            trace.append({"step": pos[0] - 1, "method": m, "depth": depth, "dimension": d,
                          "facets": [[str(r[0])] + list(r[1:]) for r in pt.rows_of(c)],
                          "smooth_reflexive": smooth_reflexive and _unit(c),
                          "parameters": {k: v for k, v in s.items() if k != "METHOD"}})

        def child(cc):
            visit(cc, smooth_reflexive and _unit(cc), depth + 1)

        if m == "unit_chimney":
            k = s["COORDINATE"]
            if not 1 <= k <= d:
                raise Failure("no coordinate %d" % k)
            child(_unit_chimney(c, k))
        elif m == "unit_chimney_direction":
            child(_unit_chimney(pt.change_coordinates(c, s["MATRIX"]), 1))
        elif m == "interval_product":
            rows = pt.rows_of(pt.change_coordinates(c, s["MATRIX"]))
            pair = [r for r in rows if r[1] != 0]
            if (len(pair) != 2 or sorted(r[1] for r in pair) != [-1, 1] or any(r[0] != 1 for r in pair)
                    or any(x + y != 0 for x, y in zip(pair[0][1:], pair[1][1:]))):
                raise Failure("not a product with [-1, 1] in the first coordinate")
            child(pt.canon([[r[0]] + r[2:] for r in rows if r[1] == 0]))
        elif m == "cartesian_product":
            blocks = s["COORDINATE_BLOCKS"]
            if sorted(k for b in blocks for k in b) != list(range(1, d + 1)) or len(blocks) < 2:
                raise Failure("the blocks do not partition the coordinates")
            rows = pt.rows_of(c)
            for r in rows:
                if sum(1 for b in blocks if any(r[k] != 0 for k in b)) != 1:
                    raise Failure("a facet involves two blocks")
            for b in blocks:
                child(pt.canon([[r[0]] + [r[k] for k in b] for r in rows if any(r[k] != 0 for k in b)]))
        elif m == "simplex_fiber":
            child(_simplex_fiber(c, s["FIBER_COORDINATES"]))
        elif m == "type_a":
            _type_a(c, s["MAP"])
        elif m == "known_smooth_reflexive_base":
            if not smooth_reflexive or not _unit(c) or d >= dimension:
                raise Failure("known base that is not a smooth reflexive polytope of smaller dimension")
        elif m == "quadratic_polygon":
            if d != 2:
                raise Failure("polygon of dimension %d" % d)
            _polygon(c)
        elif m == "integral_interval":
            if d != 1:
                raise Failure("interval of dimension %d" % d)
            _interval(c)
        else:
            raise Failure("unknown method %r" % m)

    root = pt.canon(facets)
    if _dim(root) != dimension:
        raise Failure("FACETS have dimension %d, DIM is %d" % (_dim(root), dimension))
    visit(root, True)
    if pos[0] != len(steps):
        raise Failure("the methods imply %d nodes, the document has %d" % (pos[0], len(steps)))
    return counts
