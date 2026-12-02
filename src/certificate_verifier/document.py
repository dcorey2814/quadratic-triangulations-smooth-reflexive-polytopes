"""Verification of one certificate document (one polytope), whatever its type."""
from __future__ import annotations

import time

from . import criterion, polytope as pt, projection, structural


def verify_document(doc):
    """Returns a verdict dict: id, passed, type, message, seconds, and statistics."""
    t0 = time.time()
    out = {"id": doc.get("_id"), "type": doc.get("QT_TYPE"), "passed": False}
    try:
        facets = [[int(x) for x in r] for r in doc["FACETS"]]
        d = doc["DIM"]
        kind = doc["QT_TYPE"]
        if any(len(r) != d + 1 for r in facets):
            raise ValueError("FACETS rows do not have DIM + 1 entries")
        if kind == "structural":
            counts = structural.replay(facets, d, doc["STRUCTURAL"])
            out["methods"] = counts
            out["message"] = "structural tree replayed: " + ", ".join("%s %d" % kv for kv in sorted(counts.items()))
        elif kind == "projection":
            P = doc["PROJECTION"]
            T, walls, steps = projection.replay(facets, P.get("MATRIX"), P["SEQUENCE"])
            stats = _terminal(T, walls, P["HEIGHTS"], P["N_LATTICE_POINTS"], P["NORMALIZED_VOLUME"])
            out.update(stats, terminal_dimension=len(T[0]) - 1, hyperplanes=len(walls), steps=len(steps))
            out["message"] = ("%d projections to dimension %d with %d hyperplanes; terminal: %d lattice points, "
                              "%d unimodular simplices, least slack %d" % (len(steps), len(T[0]) - 1, len(walls),
                              stats["lattice_points"], stats["simplices"], stats["min_slack"]))
        elif kind == "exceptional":
            D = doc["DIRECT"]
            stats = _terminal([r for r in facets], [], D["HEIGHTS"], D["N_LATTICE_POINTS"], D["NORMALIZED_VOLUME"])
            out.update(stats)
            out["message"] = ("direct: %d lattice points, %d unimodular simplices, least slack %d"
                              % (stats["lattice_points"], stats["simplices"], stats["min_slack"]))
        else:
            raise ValueError("unknown QT_TYPE %r" % kind)
        out["passed"] = True
    except (structural.Failure, projection.Failure, criterion.Failure, ValueError, KeyError, TypeError) as e:
        out["message"] = "%s: %s" % (type(e).__name__, e)
    out["seconds"] = round(time.time() - t0, 3)
    return out


def _terminal(rows, walls, heights, n_points, volume):
    V = pt.vertices(rows)
    if not all(pt.is_integral_point(v) for v in V):
        raise criterion.Failure("the polytope carrying the heights is not a lattice polytope")
    A = pt.lattice_points(rows, V)
    if len(A) != n_points:
        raise criterion.Failure("%d lattice points, N_LATTICE_POINTS is %d" % (len(A), n_points))
    vol = pt.normalized_volume(rows, V)
    if vol != volume:
        raise criterion.Failure("normalized volume %d, NORMALIZED_VOLUME is %d" % (vol, volume))
    return criterion.check(A, heights, walls, vol)
