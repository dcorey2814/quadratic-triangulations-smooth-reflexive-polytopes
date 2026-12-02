#!/usr/bin/env python3
"""Export a search_on_pairs/height_search score-0 candidate of F.8D.196523 as a materialized triangulation in tables, which the
Julia package reads (`t35_direct_certificate`): the 3x5 tables, the off-diagonal edges (zero-based),
the exact integer heights and the expected normalized volume.

    python3 transportation/t35/export_certificate.py PROBLEM.json CANDIDATE.json.gz OUT.json [--search NOTE]
"""
import argparse
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path


def read(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("problem"); ap.add_argument("candidate"); ap.add_argument("out")
    ap.add_argument("--search", default="", help="one line on how the candidate was found")
    ap.add_argument("--chain", default="", help="the stage chain (e.g. 'anchor -> qtn -> flag -> endgame')")
    args = ap.parse_args()
    pr = read(args.problem)
    cand = read(args.candidate)
    heights = cand.get("regular_height_vector") or cand.get("heights")
    edges = cand.get("selected_edges_by_offdiagonal_fiber") or cand.get("edges")
    if heights is None or edges is None:
        sys.exit("the candidate needs heights and edges")
    if len(heights) != len(pr["points"]):
        sys.exit("height count differs from the point count")
    d3 = cand.get("degree_three") or {}
    if d3 and (d3.get("excess") or d3.get("missing")):
        sys.exit(f"not a score-0 candidate: {d3}")
    payload = {
        "polydb_id": pr.get("polydb_id", "F.8D.196523"),
        "description": "Regular unimodular flag (quadratic) triangulation of the smooth Fano 8-polytope F.8D.196523 = T((5,5,5),(3,3,3,3,3)), given by its edge graph (the triangulation is the clique complex) and an exact integer height vector that induces it.",
        "indexing": "point i = the i-th 3x5 nonnegative integer table with row sums 5 and column sums 3, in lexicographic order of the row-major 15-tuple, zero based",
        "affine_lattice_coordinates": "free entries a11..a14, a21..a24 (15-tuple positions 0,1,2,3,5,6,7,8) give a lattice isomorphism of aff(P) with Z^8",
        "points": pr["points"],
        "edges": [[int(a), int(b)] for a, b in edges],
        "edge_encoding": "one selected pair per off-diagonal degree-two fiber (193,260); the 3,391 squares are forced",
        "expected_normalized_volume": int(pr.get("normalized_volume", 5128095)),
        "regular_height_vector": [int(x) for x in heights],
        "maximal_simplices": "not stored (5,128,095 nine-cliques); the checkers recompute them as the maximal cliques of `edges`",
        "search": {"method": args.search or cand.get("provenance", ""), "chain": args.chain,
                   "date": time.strftime("%Y-%m-%d"), "source_candidate": Path(args.candidate).name,
                   "source_candidate_sha256": hashlib.sha256(Path(args.candidate).read_bytes()).hexdigest()},
        "degree_three_audit": d3,
        "scope": "To be checked from scratch: src/height_search/check.py (criterion) and the Julia package's verify_direct (criterion with the maximal cliques enumerated).",
    }
    Path(args.out).write_text(json.dumps(payload))
    print("wrote", args.out, "sha256", hashlib.sha256(Path(args.out).read_bytes()).hexdigest()[:16])


if __name__ == "__main__":
    main()
