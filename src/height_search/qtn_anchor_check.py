#!/usr/bin/env python3
"""Score the anchors of one exported state with the qtn engine (run with the qtn Python: NumPy, 3.10+).

    python3 src/height_search/qtn_anchor_check.py --qtn qtn --problem P.terminal.json --anchors DIR [--move-invalid]

For each DIR/*.anchor.json: engine load status (0 = no ties and every doubled point won by its square),
missing targets (0 = every lattice point of 3P carried: a unimodular triangulation refining the walls),
illegal (wall-crossing) winners, and the score qtn descends from (the cubic duplicate excess = empty
triangles).  qtn's run_node.py silently drops invalid anchors and fails if none is left, so the bridge
moves them to DIR/invalid/ first.  Prints one JSON object.
"""
import argparse
import json
import os
import shutil
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qtn", required=True, help="the qtn directory (search.py, qtn.py, libqtn.so or $QTN_LIB)")
    ap.add_argument("--problem", required=True)
    ap.add_argument("--anchors", required=True)
    ap.add_argument("--move-invalid", action="store_true")
    args = ap.parse_args()
    sys.path.insert(0, str(Path(args.qtn).resolve()))
    import qtn
    import search
    search.setup(args.problem)
    eng = qtn.Engine()
    rows = []
    for path in sorted(Path(args.anchors).glob("*.anchor.json")):
        row = {"anchor": path.name}
        try:
            heights = search.load_heights(path)
            if len(heights) != qtn.N:
                raise ValueError("%d heights for %d points" % (len(heights), qtn.N))
            eng.set_heights(heights)
            status = eng.load()
            row.update({"status": int(status), "missing": int(eng.missing), "illegal": int(eng.illegal),
                        "score": int(eng.excess)})
            row["valid"] = status == 0 and eng.missing == 0 and eng.illegal == 0
        except Exception as problem:            # a malformed file is simply not an anchor
            row.update({"valid": False, "error": "%s: %s" % (type(problem).__name__, problem)})
        if not row["valid"] and args.move_invalid:
            (path.parent / "invalid").mkdir(exist_ok=True)
            shutil.move(str(path), str(path.parent / "invalid" / path.name))
        rows.append(row)
    valid = [r for r in rows if r["valid"]]
    print(json.dumps({"problem": os.path.basename(args.problem), "N": int(qtn.N), "D": int(qtn.D),
                      "fibres": int(qtn.NF), "targets": int(qtn.NT), "anchors": len(rows), "valid": len(valid),
                      "best_score": min((r["score"] for r in valid), default=None), "rows": rows}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
