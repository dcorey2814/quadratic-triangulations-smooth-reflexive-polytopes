#!/usr/bin/env python3
"""The projection of the flow polytope R = F.6D.0803 (paper, Section 4.2 and Table 1).

    python3 discovery/R/r_projection.py [--out discovery/R]

Reads the facets of R from its certificate (certificates/dim6/projection/shard-0000.jsonl.gz) and

  1. lists the directions satisfying Proposition 2.2 up to sign: the nonzero lattice points of R ∩ (-R),
     i.e. the w with |a.w| <= 1 for every facet normal a (87);
  2. for each direction w: a unimodular U with U w = e_1, the projection along y_1, its facets and pushed-forward
     hyperplanes (src/certificate_verifier/projection.py), and the test of Section 2.2 that every vertex of the
     subdivision cut out by the hyperplanes is a lattice point (9 pass, each with 2 hyperplanes);
  3. writes directions.json and, for w = e5, F.6D.0803.projection.problem.json, the problem file of the height
     search: 232 lattice points, 12 facets, 2 hyperplanes, normalized volume 4317.

Then (README.md):
  python3 src/height_search/default_start.py PROBLEM --out start.json                   # Lemma 3.7, excess 106
  python3 src/height_search/height_search.py --problem PROBLEM --anchor start.json --output run \\
      --seed 1 --then-repair --auto-regions --stall-region 120 --formal-every 0          # Algorithm 3.8
"""
import argparse
import gzip
import json
import sys
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from certificate_verifier import polytope as pt, projection  # noqa: E402


def unimodular_to_e1(v):
    """A unimodular integer matrix U with U v = e_1 for a primitive vector v (extended Euclid on the entries)."""
    def gcdx(a, b):
        if b == 0:
            return (abs(a), 1 if a >= 0 else -1, 0)
        g, s, t = gcdx(b, a % b)
        return (g, t, s - (a // b) * t)
    v = list(v)
    n = len(v)
    M = [[int(i == j) for j in range(n)] for i in range(n)]
    piv = next(i for i, x in enumerate(v) if x)
    if piv:
        M[0], M[piv] = M[piv], M[0]
        v[0], v[piv] = v[piv], v[0]
    for i in range(1, n):
        if v[i] == 0:
            continue
        a, b = v[0], v[i]
        g, s, t = gcdx(a, b)
        r0, ri = M[0][:], M[i][:]
        M[0] = [s * x + t * y for x, y in zip(r0, ri)]
        M[i] = [(-b // g) * x + (a // g) * y for x, y in zip(r0, ri)]
        v[0], v[i] = g, 0
    if v[0] == -1:
        M[0] = [-x for x in M[0]]
    return M


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args()
    out = Path(a.out)
    doc = next(json.loads(l) for l in gzip.open(ROOT / "certificates" / "dim6" / "projection" / "shard-0000.jsonl.gz", "rt")
               if json.loads(l)["_id"] == "F.6D.0803")
    F0 = [[int(x) for x in r] for r in doc["FACETS"]]
    d = len(F0[0]) - 1
    box = [[1] + r[1:] for r in F0] + [[1] + [-x for x in r[1:]] for r in F0]
    dirs = set()
    for p in pt.lattice_points(box).tolist():
        if not any(p):
            continue
        g = 0
        for x in p:
            g = gcd(g, abs(x))
        if g != 1:
            continue
        f = next(x for x in p if x)
        dirs.add(tuple(p if f > 0 else [-x for x in p]))
    res = []
    for w in sorted(dirs):
        U = unimodular_to_e1(w)
        try:
            T, walls, _ = projection.replay(F0, U, [1])
            ok = projection.arrangement_is_lattice(T, walls)
        except projection.Failure:
            T, walls, ok = None, None, False
        res.append({"direction": list(w), "matrix": U, "facets": T, "hyperplanes": walls, "passes": ok})
    print("directions up to sign:", len(res), " passing:", sum(r["passes"] for r in res))
    for r in res:
        if r["passes"]:
            print(" ", r["direction"], "hyperplanes", len(r["hyperplanes"]))
    (out / "directions.json").write_text(json.dumps(res))
    r = next(x for x in res if x["direction"] == [0, 0, 0, 0, 1, 0])
    V = pt.vertices(r["facets"])
    A = pt.lattice_points(r["facets"], V)
    prob = {"name": "F.6D.0803", "dimension": d - 1, "points": A.tolist(), "facets": r["facets"],
            "walls": r["hyperplanes"], "normalized_volume": pt.normalized_volume(r["facets"], V),
            "source_identifier": "F.6D.0803", "source_facets": F0, "chain": [r["matrix"]],
            "convention": "each chain map acts on the current state (y = map * x); the first coordinate is deleted afterwards",
            "direction": r["direction"]}
    (out / "F.6D.0803.projection.problem.json").write_text(json.dumps(prob))
    print("wrote the problem file: %d lattice points, %d hyperplanes, normalized volume %d"
          % (len(A), len(r["hyperplanes"]), prob["normalized_volume"]))


if __name__ == "__main__":
    main()
