#!/usr/bin/env python3
"""Check a recorded route state by state, and tabulate it.   verify_route.py DIR   (DIR holds ROUTE.json and route/)

For every state: the file's SHA-256; the integer height selects exactly one pair in every degree-two fibre (no ties,
squares selected); the cubic excess of its minimum height graph is the recorded one and no cubic fibre is empty.
Between successive states: the degree-two fibres whose selections differ and the cubic fibres whose standard monomials
differ.  Writes ROUTE.md and ROUTE.verified.json.  The final state's Proposition 3.6 check is the Julia verify_direct."""
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "search_on_pairs"))
from search_on_pairs.model import Geometry

def main():
    d = Path(sys.argv[1]).resolve(); R = json.loads((d / "ROUTE.json").read_text())
    prob = Path(sys.argv[2]) if len(sys.argv) > 2 else d / "problem.json"
    G = Geometry(str(prob)); free = ~G.square_forced
    out = []; prev = None; ok_all = True
    for e in R:
        f = d / e["file"]; t = time.time()
        sha = hashlib.sha256(f.read_bytes()).hexdigest()
        h = G.read_heights(str(f)); rows, min_gap, ties = G.winners(h, strict=False)
        s = G.d3(rows)
        ok = (sha == e["sha256"]) and ties == 0 and G.admissible(rows) and s["missing"] == 0 and s["excess"] == e["excess"] and G.square_failures(rows) == 0
        rec = dict(index=e["index"], excess=e["excess"], ok=bool(ok), sha256_ok=sha == e["sha256"], ties=int(ties), min_gap=int(min_gap) if min_gap is not None else None,
                   excess_recounted=int(s["excess"]), missing=int(s["missing"]), duplicated_cubic_fibres=int(s["duplicate_targets"]), max_abs_height=int(np.abs(h).max()))
        if prev is not None:
            rec["fibres_changed"] = int(((rows != prev) & free).sum()); rec["cubic_fibres_changed"], rec["standard_monomials_changed"] = G.cubic_difference(prev, rows)
        prev = rows; out.append(rec); ok_all &= bool(ok)
        print(f"{e['index']:3d}  excess {e['excess']:6d}  {'ok' if ok else 'FAILED'}  " + (f"{rec.get('fibres_changed')} fibres, {rec.get('cubic_fibres_changed')} cubic fibres changed" if 'fibres_changed' in rec else "") + f"  ({time.time() - t:.0f} s)", flush=True)
    (d / "ROUTE.verified.json").write_text(json.dumps(dict(all_ok=ok_all, states=out), indent=1))
    L = ["# The recorded route from Berggren's triangulation to a quadratic triangulation of T(3,5) (2026-11-20 to 22)", "",
         f"{len(R)} states, each with an exact integer height; every one rechecked by `transportation/t35/verify_route.py`: " + ("**all pass**." if ok_all else "**FAILURES, see ROUTE.verified.json**."),
         "The searches that produced them were limited by wall-clock time and cannot be regenerated exactly; this ledger is the record.", "",
         "| # | excess | duplicated cubic fibres | fibres changed | cubic fibres changed | how it was reached | file |", "|---:|---:|---:|---:|---:|---|---|"]
    for e, r in zip(R, out):
        L.append(f"| {e['index']} | {e['excess']:,} | {r['duplicated_cubic_fibres']:,} | {r.get('fibres_changed', ''):,} | {r.get('cubic_fibres_changed', ''):,} | {e['method']} | `{e['file']}` |" if 'fibres_changed' in r else
                 f"| {e['index']} | {e['excess']:,} | {r['duplicated_cubic_fibres']:,} | | | {e['method']}: {e.get('note') or ''} | `{e['file']}` |")
    L += ["", "*Fibres changed*: degree-two fibres whose selected pair differs from the previous state. *Cubic fibres changed*: cubic fibres whose sets of standard monomials differ.", "",
          "Legs and commands:", ""]
    seen = set()
    for e in R:
        if e["leg"] in seen: continue
        seen.add(e["leg"]); L.append(f"- leg {e['leg']}: {e['method'].split(', round')[0].split(' round ')[0]} — `{e.get('command')}`")
    (d / "ROUTE.md").write_text("\n".join(L) + "\n")
    print("ALL OK" if ok_all else "FAILURES")

if __name__ == "__main__":
    main()
