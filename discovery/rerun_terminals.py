#!/usr/bin/env python3
"""Rerun the terminal searches of the projection certificates (paper, Sections 3.3-3.4 and Table 2).

    python3 discovery/rerun_terminals.py --ids F.7D.010348 F.8D.151696 --out runs/terminals
    python3 discovery/rerun_terminals.py --dims 8 --sample 200 --out runs/terminals --jobs 8
    python3 discovery/rerun_terminals.py --dims 9 --shard 3/40 --out runs/terminals

For every projection certificate selected, the projections recorded in the certificate (MATRIX, SEQUENCE) are
replayed exactly (src/certificate_verifier/projection.py), giving the terminal polytope T, its subdivision
hyperplanes, its lattice points and its volume.  Then, as in the paper:

  1. the default starting height of Lemma 3.7 (src/height_search/default_start.py); if its minimum height graph
     already passes Proposition 3.6, the case is settled by "the default starting height";
  2. otherwise the height search, Algorithm 3.8 (src/height_search/height_search.py, k = 12), from that height,
     for up to --seconds seconds, with seeds 1, 2, ...;
  3. if that does not reach cubic excess 0, the same from random quadratic heights of the form (3.4)
     (src/height_search/make_anchor.py).

The engine works with 128-bit heights; every height function found is replaced by small integer heights with the
same minimum height graph (src/height_search/compact.py) and checked by Proposition 3.6 (src/certificate_verifier/criterion.py) before the
case counts as settled.  The heights found need not equal the recorded ones.  The cases that Table 2 lists as
settled by "one regular triangulation" were found with OSCAR in the Julia pipeline (discovery/discover.jl); here
they are settled by one of the steps above.  Results: OUT/results.jsonl (one line per case: method, moves,
seconds) and, per case, OUT/<id>/ with the problem file and the heights found.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from certificate_verifier import criterion, polytope as pt, projection  # noqa: E402

HS = ROOT / "src" / "height_search"
PY = sys.executable


def terminal_problem(doc):
    P = doc["PROJECTION"]
    facets = [[int(x) for x in r] for r in doc["FACETS"]]
    T, walls, steps = projection.replay(facets, P.get("MATRIX"), P["SEQUENCE"])
    V = pt.vertices(T)
    A = pt.lattice_points(T, V)
    vol = pt.normalized_volume(T, V)
    return {"name": doc["_id"], "dimension": len(T[0]) - 1, "points": A.tolist(), "facets": T, "walls": walls,
            "normalized_volume": vol}


def heights_pass(prob, h):
    try:
        criterion.check(prob["points"], h, prob["walls"], prob["normalized_volume"])
        return True
    except criterion.Failure:
        return False


def read_heights(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        return [int(x) for x in json.load(f)["regular_height_vector"]]


def run_search(prob_path, anchor, out, seed, seconds):
    cmd = [PY, str(HS / "height_search.py"), "--problem", str(prob_path), "--anchor", str(anchor), "--output", str(out),
           "--seed", str(seed), "--seconds", str(seconds), "--then-repair", "--auto-regions", "--stall-region", "120",
           "--formal-every", "0"]
    subprocess.run(cmd, cwd=str(out.parent), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=seconds + 120)
    summ = json.loads((out / "SUMMARY.json").read_text()) if (out / "SUMMARY.json").exists() else {}
    best = sorted(out.glob("BEST_SCORE0_*.candidate.json.gz"))
    return summ, (best[0] if best else None)


def rerun(doc, outroot, seconds, seeds, randoms):
    t0 = time.time()
    rid = doc["_id"]
    res = {"id": rid}
    try:
        prob = terminal_problem(doc)
        res.update(terminal_dimension=prob["dimension"], lattice_points=len(prob["points"]), hyperplanes=len(prob["walls"]))
        d = Path(outroot) / rid
        d.mkdir(parents=True, exist_ok=True)
        pp = d / "problem.json"
        pp.write_text(json.dumps(prob, default=int))
        start = d / "default_start.json"
        r = subprocess.run([PY, str(HS / "default_start.py"), str(pp), "--out", str(start)], capture_output=True, text=True)
        if r.returncode == 0 and start.exists():
            h0 = read_heights(start)
            if heights_pass(prob, h0):
                res.update(method="default starting height", moves=0, seconds=round(time.time() - t0, 2), passed=True)
                return res
            anchors = [("height search from the default starting height", start, s) for s in range(1, seeds + 1)]
        else:
            anchors = []
        for k in range(randoms):
            ad = d / ("random%d" % (k + 1))
            subprocess.run([PY, str(HS / "make_anchor.py"), "--problem", str(pp), "--output", str(ad), "--count", "1",
                            "--seed", str(k + 1)], cwd=str(d), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            cands = sorted(ad.glob("*.json*"))
            if cands:
                anchors.append(("height search from a random quadratic height", cands[0], 1))
        for label, anchor, seed in anchors:
            out = d / ("search_%s_seed%d" % (Path(anchor).stem.split(".")[0], seed))
            summ, best = run_search(pp, Path(anchor).resolve(), out, seed, seconds)
            if best is None:
                continue
            small = out / "heights.candidate.json.gz"       # small integer heights with the same graph
            subprocess.run([PY, str(HS / "compact.py"), "--problem", str(pp), "--input", str(best), "--output", str(small)],
                           cwd=str(out), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if small.exists() and heights_pass(prob, read_heights(small)):
                res.update(method=label, moves=summ.get("moves"), seed=seed, seconds=round(time.time() - t0, 2), passed=True)
                return res
        res.update(method=None, passed=False, seconds=round(time.time() - t0, 2))
    except Exception as e:  # report and continue with the next case
        res.update(method=None, passed=False, error="%s: %s" % (type(e).__name__, e), seconds=round(time.time() - t0, 2))
    return res


def _job(args):
    return rerun(*args)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--certificates", default=str(ROOT / "certificates"))
    ap.add_argument("--dims", type=int, nargs="*", default=[7, 8, 9])
    ap.add_argument("--ids", nargs="*", default=None)
    ap.add_argument("--sample", type=int, default=0, help="this many random cases per shard file")
    ap.add_argument("--shard", default=None, help="k/n: every n-th shard file, starting with the k-th")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--seconds", type=float, default=120, help="time limit of one height search")
    ap.add_argument("--seeds", type=int, default=3, help="height searches from the default starting height")
    ap.add_argument("--randoms", type=int, default=3, help="height searches from random quadratic heights")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if not (HS / "libqtn.so").exists():
        raise SystemExit("build the engine first:  cc -O3 -march=native -std=gnu11 -fPIC -shared "
                         "-o src/height_search/libqtn.so src/height_search/qtncore.c")
    root = Path(a.certificates)
    ids = set(a.ids) if a.ids else None
    dims = sorted({int(i.split(".")[1][0]) for i in ids}) if ids else a.dims
    files = []
    for d in dims:
        files += sorted((root / ("dim%d" % d) / "projection").glob("shard-*.jsonl.gz"))
    if a.shard:
        k, n = map(int, a.shard.split("/"))
        files = files[k - 1::n]
    rng = random.Random(a.seed)
    docs = []
    for f in files:
        lines = gzip.open(f, "rt").read().splitlines()
        if ids is not None:
            lines = [l for l in lines if json.loads(l)["_id"] in ids]
        if a.sample and len(lines) > a.sample:
            lines = rng.sample(lines, a.sample)
        docs += [json.loads(l) for l in lines]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    tally = {}
    with Pool(a.jobs) as pool, (out / "results.jsonl").open("a") as rf:
        for r in pool.imap_unordered(_job, [(doc, str(out), a.seconds, a.seeds, a.randoms) for doc in docs]):
            rf.write(json.dumps(r) + "\n")
            rf.flush()
            key = r.get("method") or "not settled"
            tally[key] = tally.get(key, 0) + 1
            print("%-22s %s" % (r["id"], json.dumps({k: v for k, v in r.items() if k != "id"})), flush=True)
    print(json.dumps(tally, indent=1))
    return 0 if "not settled" not in tally else 1


if __name__ == "__main__":
    sys.exit(main())
