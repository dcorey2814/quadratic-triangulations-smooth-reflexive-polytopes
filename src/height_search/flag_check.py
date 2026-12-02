#!/usr/bin/env python3
"""Flagness of the terminal triangulation in a regular_unimodular_hpps_v1 certificate.

    python3 src/height_search/flag_check.py <certificate.json.gz> [...]

A simplicial complex is flag when every clique of its 1-skeleton is a face.
For each size s = 3, 4, ..., every s-clique extends an (s-1)-clique, and all
(s-1)-cliques are faces once size s-1 has passed, so it is enough to extend
every (s-1)-face by each common neighbour of its vertices and look the result
up among the s-faces.  The first size with a clique that is not a face gives
minimal non-faces (reported with a sample); if none up to d+2 exists, the
complex is flag.  Exact, integer-only, Python 3.6+ standard library.

The rest is checked by check.py and, once the chain is converted to a projection
certificate (src/projection/Convert.jl), by the package's replay (`verify`):
exact HPPS chain with integral arrangements, complete terminal point set,
unimodular simplices, strict regular lower hull, wall compatibility.  Regular +
unimodular + flag + wall-compatible terminal = quadratic triangulation of the
terminal refining its walls, which lifts along the chain (Theorem 2.1).
"""

import gzip
import itertools
import json
import sys
from collections import defaultdict


def check(path):
    with gzip.open(path, "rt") as handle:
        certificate = json.load(handle)
    simplices = [tuple(sorted(s)) for s in certificate["maximal_simplices"]]
    k = len(simplices[0])
    faces = dict((size, set()) for size in range(1, k + 1))
    for simplex in simplices:
        for size in range(1, k + 1):
            faces[size].update(itertools.combinations(simplex, size))
    neighbours = defaultdict(set)
    for a, b in faces[2]:
        neighbours[a].add(b)
        neighbours[b].add(a)
    report = {"certificate": path, "polydb_id": certificate.get("polydb_id"),
              "dimension": k - 1, "points": len(certificate["points"]),
              "maximal_simplices": len(simplices), "walls": len(certificate.get("wall_rows") or []),
              "clique_counts": {}, "minimal_nonfaces": 0, "sample": []}
    for size in range(3, k + 2):
        cliques = 0
        missing = []
        for face in faces[size - 1]:
            for v in set.intersection(*(neighbours[u] for u in face)):
                if v > face[-1]:
                    cliques += 1
                    candidate = face + (v,)
                    if size > k or candidate not in faces[size]:
                        missing.append(candidate)
        report["clique_counts"][str(size)] = cliques
        if missing:
            report["minimal_nonfaces"] = len(missing)
            report["minimal_nonface_size"] = size
            report["sample"] = [list(m) for m in missing[:10]]
            break
    report["flag"] = report["minimal_nonfaces"] == 0
    return report


if __name__ == "__main__":
    status = 0
    for path in sys.argv[1:]:
        result = check(path)
        print(json.dumps(result, sort_keys=True))
        status |= 0 if result["flag"] else 1
    sys.exit(status)
