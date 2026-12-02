#!/usr/bin/env python3
"""Region tools for the generic engine.
  python3 tools.py report  <problem.json> <candidate>      score, missing/illegal, and the defect count of every candidate region
  python3 tools.py regions <problem.json>                  list the candidate regions (facets, chimney tops, wall slices) with their sizes
  python3 tools.py freeze  <problem.json> <LABEL:LO-HI> <out.json>   JSON list of the points of a region (for --freeze-file)
  python3 tools.py distance <problem.json> <cand A> <cand B> ...     pairwise fibre distances between winner graphs
A candidate is any file with `regular_height_vector` (the qtn schema) or `heights` (the RUT schema `regular_unimodular_hpps_v1`).
"""
import sys, json, numpy as np, qtn, problem, search

def main():
    cmd = sys.argv[1]; PROB = search.setup(sys.argv[2])
    eng = qtn.Engine()
    if cmd == "regions":
        print(f"{PROB.name}: N={qtn.N} D={qtn.D} NF={qtn.NF} NT={qtn.NT} walls={len(PROB.walls)}")
        print(f"{'region':12s} {'mask':16s} {'targets':>8s} {'moves':16s} {'points':>7s}")
        for name, mask, region in PROB.candidate_regions():
            nt = eng.set_fmasks(PROB.rows(mask)); nv = len(PROB.region_vertices(region))
            print(f"{name:12s} {PROB.range_str(mask):16s} {nt:8d} {PROB.range_str(region):16s} {nv:7d}")
        return
    if cmd == "freeze":
        vs = PROB.region_vertices(PROB.parse_range(sys.argv[3])); json.dump(vs, open(sys.argv[4], "w"))
        print(len(vs), "points written to", sys.argv[4]); return
    if cmd == "distance":
        ws = []
        for p in sys.argv[3:]:
            eng.set_heights(search.load_heights(p)); st = eng.load(); ws.append((p, eng.winners().copy(), int(eng.excess), st))
        for i, (pa, wa, sa, sta) in enumerate(ws):
            print(f"[{i}] {pa}  score {sa} status {sta}")
        for i in range(len(ws)):
            print(" ".join(f"{int((ws[i][1] != ws[j][1]).sum()):7d}" for j in range(len(ws))))
        return
    if cmd == "report":
        eng.set_heights(search.load_heights(sys.argv[3])); st = eng.load()
        print(f"{PROB.name}: load status {st}  excess {eng.excess}  missing {eng.missing - eng.illegal}  illegal winners {eng.illegal}  edges {eng.edges}  height bits {eng.height_bits}")
        d = eng.defects()
        rows = PROB.defect_table(d)
        V = PROB.target_values([cs[0] for cs in d]) if d else None
        interior = int(((V[:, [k for k, (_, kind, _) in enumerate(PROB.funcs) if kind == 'facet']] > 0).all(axis=1)).sum()) if d else 0
        print(f"{len(d)} defect targets; interior (on no facet): {interior}")
        print(f"{'region':12s} {'defects':>8s}   mask")
        for name, cnt, mask, region in sorted(rows, key=lambda r: -r[1]):
            if cnt: print(f"{name:12s} {cnt:8d}   {PROB.range_str(mask)}")
        return
    raise SystemExit(__doc__)

if __name__ == "__main__":
    main()
