"""Command line: python3 -m search_on_pairs <command> ...

Commands that carry out the algorithms of the paper (Sections 3.4-3.6):

  pairs      PROBLEM START [--aux F] --out DIR      Algorithm 3.11 (search on pairs) from the heights of START;
                                                    --aux is an auxiliary graph G' (default: one is built from G_h
                                                    by `auxiliary` and moved by Algorithm 3.9)
  nearby     PROBLEM F START --out F2               Algorithm 3.9: move the auxiliary graph F towards G_h
  auxiliary  PROBLEM START --out F                  an auxiliary graph (3-consistent, compatible with the
                                                    hyperplanes) made from G_h by SAT
  certify    PROBLEM CANDIDATE [--out CERT]         the checks of Proposition 3.6 for the heights of CANDIDATE

Commands for single steps:

  recount   PROBLEM GRAPH_OR_CANDIDATE            degree-two/three statistics of a graph or a height vector
  blocks    PROBLEM ANCHOR FLAG [--out LEDGER]    duplicates, disagreement fibres and the components of B(G', G_h)
  splice    PROBLEM ANCHOR FLAG BLOCKS --out X    adopt the named components (e.g. ABCE) of G' on G_h (Lemma 3.10)
  gate      PROBLEM ANCHOR GRAPH --out CAND       exact realizability test of GRAPH, from the anchor's heights:
                                                  a height satisfying (3.2) or a dependence (3.5)
  realize   PROBLEM GRAPH --out CAND [--relax]    integer heights for a graph from scratch; --relax releases the
                                                  fibres of every dependence and returns a realizable graph
                                                  agreeing with GRAPH elsewhere
  recentre  PROBLEM ANCHOR --out CAND             recentering (Section 3.4): heights in the same cone maximizing
                                                  the least difference in (3.2)
  blocksat  PROBLEM ANCHOR [--flag F] --out X     one SAT proposal of changes in a few quadratic fibres that lower
                                                  the cubic excess (the further SAT search of Section 4.4); not gated
  flagfind  PROBLEM ANCHOR --out FLAG             `auxiliary` followed by Algorithm 3.9

PROBLEM is a problem file of src/height_search; ANCHOR / START a candidate with exact heights; FLAG / GRAPH
files carry `selected_edges_by_offdiagonal_fiber` (or `edges`).  Outputs are candidates (json.gz) in the format
of src/height_search.  The "schema" strings written ("qtflag.graph.v1", "qtflag.candidate.v1") are format
names kept from the first version of this package so that recorded files stay readable.
"""
from __future__ import annotations

import argparse
import json
import sys
import time

import numpy as np

from .blocks import block_ledger, coupling_blocks, splice
from .blocksat import block_sat
from .nearby import nearby_search
from .gate import gate
from .certify import certify
from .pairs import search_on_pairs
from .model import Geometry, read_json, write_json
from .realize import realize
from .recentre import centre
from .repair import flag_find


def _log(message):
    print(time.strftime("%H:%M:%S"), message, flush=True)


def _graph_out(G, rows, path, provenance):
    write_json(path, {"schema": "qtflag.graph.v1", "problem": G.name, "problem_sha256": G.problem_sha256,
                      "selected_edges_by_offdiagonal_fiber": G.edges_from_rows(rows).tolist(),
                      "degree_three": G.d3(rows), "provenance": provenance})


def main(argv=None):
    ap = argparse.ArgumentParser(prog="search_on_pairs", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("recount"); p.add_argument("problem"); p.add_argument("graph")
    p = sub.add_parser("blocks"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("flag"); p.add_argument("--out")
    p = sub.add_parser("splice"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("flag"); p.add_argument("blocks"); p.add_argument("--out", required=True)
    p = sub.add_parser("gate"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("graph"); p.add_argument("--out", required=True); p.add_argument("--seconds", type=float, default=900)
    p = sub.add_parser("realize"); p.add_argument("problem"); p.add_argument("graph"); p.add_argument("--out", required=True); p.add_argument("--seconds", type=float, default=3600)
    p.add_argument("--relax", action="store_true"); p.add_argument("--baseline", default=None, help="candidate whose heights shape the L1 objective (default: the Euclidean quadratic)")
    p = sub.add_parser("recentre"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("--out", required=True); p.add_argument("--seconds", type=float, default=900); p.add_argument("--target-gap", type=int, default=16)
    p = sub.add_parser("blocksat"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("--flag"); p.add_argument("--out", required=True)
    p.add_argument("--block", default="all"); p.add_argument("--dups", default=None, help="'all' or comma-separated indices")
    p.add_argument("--topk", type=int, default=12); p.add_argument("--lcap", type=float, default=300.0); p.add_argument("--ring", type=int, default=0)
    p.add_argument("--touch", action="store_true"); p.add_argument("--no-flag-rows", action="store_true"); p.add_argument("--allow-partial", action="store_true")
    p.add_argument("--min-fix", type=int, default=0); p.add_argument("--max-fix", type=int, default=0); p.add_argument("--certificates", default=None)
    p.add_argument("--seconds", type=float, default=300)
    p = sub.add_parser("flagfind"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("--out", required=True)
    p.add_argument("--topk", type=int, default=6); p.add_argument("--ring", type=int, default=0); p.add_argument("--both", action="store_true", help="release only fibres with both endpoints near the duplicates (default: either)")
    p.add_argument("--rounds", type=int, default=6); p.add_argument("--seconds", type=float, default=600); p.add_argument("--no-box", action="store_true")
    p = sub.add_parser("pairs"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("--aux", "--flag", dest="flag"); p.add_argument("--out", required=True)
    p.add_argument("--seconds", type=float, default=3600); p.add_argument("--gate-seconds", type=float, default=300); p.add_argument("--certificates", default=None)
    p.add_argument("--union-cap", type=int, default=64, help="most unions of components tested per iteration")
    p.add_argument("--sat-seconds", type=float, default=60, help="budget of each stage of a joint repair")
    p.add_argument("--aux-max-excess", type=int, default=80, help="no auxiliary graph is built from G_h above this excess")
    p.add_argument("--aux-seconds", type=float, default=120, help="time limit of one SAT round of the search for an auxiliary graph (T(3,5) at excess 80 needed about 1,300 s)")
    p.add_argument("--nearby-seconds", type=float, default=120, help="time limit of one call of Algorithm 3.9")
    p.add_argument("--no-certify", action="store_true", help="at zero excess, stop without step Q6 (the caller checks Proposition 3.6, e.g. with the Julia verify_direct)")
    p.add_argument("--repair-retries", type=int, default=0, help="after a refuted joint repair, run the same search again with the new dependence, this many times")
    p.add_argument("--max-vars", type=int, default=12000, help="largest joint-repair SAT instance, in variable pairs")
    p.add_argument("--max-triangles", type=int, default=300000, help="largest joint-repair SAT instance, in variable triangles")
    p.add_argument("--recentre-seconds", type=float, default=300, help="time limit of one recentering (two fifths for the LP started from the current height, the rest for the fallback)")
    p.add_argument("--no-recentre", action="store_true", help="Algorithm 3.11 without the re-centring of Section 3.4 between steps")
    p.add_argument("--max-released", type=int, default=4000, help="a SAT instance releasing more fibres than this is skipped (memory)")
    p = sub.add_parser("nearby"); p.add_argument("problem"); p.add_argument("seed"); p.add_argument("anchor"); p.add_argument("--out", required=True)
    p.add_argument("--topk", type=int, default=4); p.add_argument("--ring-topk", type=int, default=0); p.add_argument("--levels", type=int, default=1)
    p.add_argument("--no-ring", action="store_true"); p.add_argument("--seconds", type=float, default=600)
    p = sub.add_parser("auxiliary"); p.add_argument("problem"); p.add_argument("anchor"); p.add_argument("--out", required=True)
    p.add_argument("--topk", type=int, default=6); p.add_argument("--rounds", type=int, default=6); p.add_argument("--seconds", type=float, default=600)
    p = sub.add_parser("certify"); p.add_argument("problem"); p.add_argument("candidate"); p.add_argument("--out", default=None)
    args = ap.parse_args(argv)

    G = Geometry(args.problem)
    if args.command == "recount":
        rows = G.read_graph(args.graph)
        out = {"problem": G.name, "degree_three": G.d3(rows), "square_failures": G.square_failures(rows), "wall_crossings": G.wall_crossings(rows)}
        try:
            h = G.read_heights(args.graph)
            r2, mg, ties = G.winners(h, strict=False)
            out["degree_two"] = {"min_gap": mg, "ties": ties, "heights_match_edges": bool(np.array_equal(r2, rows)), "max_abs_height": int(np.abs(h).max())}
        except ValueError:
            pass
        print(json.dumps(out, indent=1))
        return 0
    if args.command == "blocks":
        rA = G.read_graph(args.anchor); rF = G.read_graph(args.flag)
        ledger = block_ledger(G, rA, rF, label_R=args.anchor, label_F=args.flag)
        for b in ledger["blocks"]:
            print(f"block {b['name']}: {b['size']} fibres, dups {b['dups']}")
        print(f"anchor excess {ledger['anchor_excess']}, delta {len(ledger['delta_fibres'])} fibres")
        if args.out:
            write_json(args.out, ledger, indent=1)
        return 0
    if args.command == "splice":
        rA = G.read_graph(args.anchor); rF = G.read_graph(args.flag)
        blocks = coupling_blocks(G, rA, rF)
        sel = [f for b in blocks if b["name"] in args.blocks for f in b["fibres"]]
        X = splice(G, rA, rF, sel)
        st = G.d3(X)
        _graph_out(G, X, args.out, f"splice of blocks {args.blocks} of {args.flag} onto {args.anchor}")
        print(json.dumps({"changes": len(sel), "degree_three": st}))
        return 0
    if args.command == "gate":
        h = G.read_heights(args.anchor); X = G.read_graph(args.graph)
        res = gate(G, h, X, seconds=args.seconds, log=_log)
        print(json.dumps({k: v for k, v in res.items() if k not in ("heights", "iterations")}, indent=1))
        if res["classification"] == "STRICT_CANDIDATE":
            hz = np.array(res["heights"], dtype=np.int64); rows, _, _ = G.winners(hz)
            write_json(args.out, G.candidate(hz, rows, provenance=f"search_on_pairs gate of {args.graph} against {args.anchor}"))
            print("wrote", args.out)
        elif res["classification"] == "EXACT_GLOBAL_INFEASIBLE":
            write_json(str(args.out).replace(".candidate.json.gz", "") + ".obstruction.json", res["obstruction"], indent=1)
        return 0 if res["classification"] != "INCONCLUSIVE" else 2
    if args.command == "realize":
        X = G.read_graph(args.graph)
        h0 = G.read_heights(args.baseline) if args.baseline else (G.points * G.points).sum(axis=1).astype(np.int64)
        res = realize(G, h0, X, seconds=args.seconds, relax=args.relax, log=_log)
        print(json.dumps({k: v for k, v in res.items() if k not in ("heights", "iterations", "rows")}, indent=1))
        if res["classification"] == "STRICT_CANDIDATE":
            hz = np.array(res["heights"], dtype=np.int64); rows, _, _ = G.winners(hz)
            write_json(args.out, G.candidate(hz, rows, provenance=f"search_on_pairs realize of {args.graph}" + (f" ({len(res['released'])} fibres released)" if res["released"] else ""),
                                             extra={"released_fibres": res["released"]}))
            print(json.dumps({"degree_three": G.d3(rows), "released": len(res["released"])}))
            print("wrote", args.out)
        elif res["classification"] == "EXACT_GLOBAL_INFEASIBLE":
            write_json(str(args.out).replace(".candidate.json.gz", "") + ".obstruction.json", res["obstruction"], indent=1)
        return 0 if res["classification"] == "STRICT_CANDIDATE" else 2
    if args.command == "recentre":
        h = G.read_heights(args.anchor)
        hz, rep = centre(G, h, seconds=args.seconds, target_gap=args.target_gap, log=_log)
        print(json.dumps(rep, indent=1))
        if hz is None:
            return 2
        rows, _, _ = G.winners(hz)
        write_json(args.out, G.candidate(hz, rows, provenance=f"search_on_pairs recentre of {args.anchor}"))
        return 0
    if args.command == "blocksat":
        h = G.read_heights(args.anchor); rA, _, _ = G.winners(h)
        rF = G.read_graph(args.flag) if args.flag else None
        certs = read_json(args.certificates) if args.certificates else []
        dups = None if args.dups is None else ("all" if args.dups == "all" else [int(x) for x in args.dups.split(",")])
        res = block_sat(G, h, rA, rows_F=rF, block=args.block, dups=dups, topk=args.topk, lcap=args.lcap, ring=args.ring,
                        touch=args.touch, no_flag_rows=args.no_flag_rows, allow_partial=args.allow_partial, min_fix=args.min_fix,
                        max_fix=args.max_fix, certificates=certs, base_seconds=args.seconds, scan_seconds=args.seconds / 2,
                        lns_seconds=args.seconds / 4, log=_log)
        print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1, default=str))
        if res.get("rows") is not None:
            _graph_out(G, res["rows"], args.out, f"search_on_pairs blocksat proposal from {args.anchor} ({len(res['changes'])} changes); not gated")
            print("wrote", args.out)
            return 0
        return 2
    if args.command == "flagfind":
        h = G.read_heights(args.anchor); rA, _, _ = G.winners(h)
        res = flag_find(G, h, rA, topk=args.topk, ring=args.ring, touch=not args.both, rounds=args.rounds, round_seconds=args.seconds, log=_log)
        if res.get("rows") is None:
            print(json.dumps({k: v for k, v in res.items() if k != "rows"}, default=str))
            return 2
        rows = res["rows"]
        dist = len(res["changes"])
        if not args.no_box:
            for levels in (1, 2):
                boxed = nearby_search(G, rows, rA, h, topk=4, levels=levels, budget=args.seconds, log=_log)
                if boxed["d3"]["excess"] == 0 and boxed["d3"]["missing"] == 0 and boxed["hamming_to_ref"] < dist:
                    rows, dist = boxed["rows"], boxed["hamming_to_ref"]
        _graph_out(G, rows, args.out, f"search_on_pairs flagfind from {args.anchor}: core-guided exact-cover repair (topk {args.topk}), boxed; distance {dist}")
        print(json.dumps({"distance": dist, "d3": G.d3(rows)}))
        print("wrote", args.out)
        return 0
    if args.command == "certify":
        h = G.read_heights(args.candidate)
        cert = certify(G, h, with_simplices=bool(args.out), log=_log)
        print(json.dumps({k: v for k, v in cert.items() if k not in ("maximal_simplices", "heights")}, indent=1))
        if args.out and cert["status"] == "CERTIFIED":
            write_json(args.out, cert)
        return 0 if cert["status"] == "CERTIFIED" else 2
    if args.command == "auxiliary":
        h = G.read_heights(args.anchor); rA, _, _ = G.winners(h)
        res = flag_find(G, h, rA, topk=args.topk, touch=True, rounds=args.rounds, round_seconds=args.seconds, log=_log)
        if res.get("rows") is None:
            print(json.dumps({k: v for k, v in res.items() if k != "rows"}, default=str))
            return 2
        _graph_out(G, res["rows"], args.out, f"search_on_pairs auxiliary graph from {args.anchor}; distance {len(res['changes'])}")
        print(json.dumps({"distance": len(res["changes"]), "d3": G.d3(res["rows"])}))
        return 0
    if args.command == "nearby":
        h = G.read_heights(args.anchor); rA, _, _ = G.winners(h)
        seed = G.read_graph(args.seed)
        res = nearby_search(G, seed, rA, h, topk=args.topk, ring_topk=args.ring_topk, levels=args.levels, use_ring=not args.no_ring, budget=args.seconds, log=_log)
        print(json.dumps({k: v for k, v in res.items() if k not in ("rows", "history")}, default=str))
        _graph_out(G, res["rows"], args.out, f"search_on_pairs nearby (Algorithm 3.9) of {args.seed} towards {args.anchor}; distance {res['hamming_to_ref']}")
        print("wrote", args.out)
        return 0
    if args.command == "pairs":
        h = G.read_heights(args.anchor)
        rF = G.read_graph(args.flag) if args.flag else None
        certs = read_json(args.certificates) if args.certificates else None
        summary = search_on_pairs(G, h, aux_rows=rF, out_dir=args.out, seconds=args.seconds, gate_seconds=args.gate_seconds,
                              union_cap=args.union_cap, sat_seconds=args.sat_seconds, aux_max_excess=args.aux_max_excess,
                              aux_seconds=args.aux_seconds, nearby_seconds=args.nearby_seconds, recentre_seconds=args.recentre_seconds,
                              certify_final=not args.no_certify, repair_retries=args.repair_retries, max_vars=args.max_vars, max_triangles=args.max_triangles,
                              max_released=args.max_released, recentre_heights=not args.no_recentre, log=_log, certificates=certs)
        print(json.dumps({k: summary[k] for k in ("status", "start_excess", "excess", "steps", "seconds")}))
        return 0 if summary["status"] == "certified" else 2
    return 1


if __name__ == "__main__":
    sys.exit(main())
