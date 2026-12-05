#!/usr/bin/env python3
"""Rerun the terminal searches of the projection certificates (paper, Sections 3.3-3.4 and Table 2).

    python3 discovery/rerun_terminals.py --out runs/terminals --jobs 8                 # every projection certificate
    python3 discovery/rerun_terminals.py --dims 4 5 6 7 --out runs/terminals --jobs 8  # 6,765 cases, minutes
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
     (src/height_search/make_anchor.py), made one at a time.

The engine works with 128-bit heights; every height function found is replaced by small integer heights with the
same minimum height graph (src/height_search/compact.py) and checked by Proposition 3.6
(src/certificate_verifier/criterion.py) before the case counts as settled.  The heights found need not equal the
recorded ones.  The cases that Table 2 lists as settled by "one regular triangulation" were found with OSCAR in the
Julia pipeline (discovery/discover.jl); here they are settled by one of the steps above.

Results: OUT/results.jsonl, one line per case (method, cubic excess of the default starting height, moves, seconds);
a run that is started again skips the cases already there.  OUT/summary.json counts them by dimension and method.
A case settled by step 1 leaves no other file; a case that needs a search gets OUT/<id>/ with the problem file, the
starting heights and the search's own records.  `--summary` only rewrites OUT/summary.json from OUT/results.jsonl.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import math
import os
import random
import statistics
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HS = ROOT / "src" / "height_search"
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HS))
from certificate_verifier import criterion, polytope as pt, projection  # noqa: E402

PY = sys.executable
DEFAULT = "default starting height"
SEARCH = "height search from the default starting height"
RANDOM = "height search from a random quadratic height"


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


def _tail(text, n=300):
    text = (text or "").strip()
    return text[-n:] if text else ""


def run_search(prob_path, anchor, out, seed, seconds, rays_only=False):
    """one height search; returns (its summary, the cubic excess it started from, the excess-0 heights or None, stderr)"""
    cmd = [PY, str(HS / "height_search.py"), "--problem", str(prob_path), "--anchor", str(anchor), "--output", str(out),
           "--seed", str(seed), "--seconds", str(seconds), "--then-repair", "--auto-regions", "--stall-region", "120",
           "--formal-every", "0"] + (["--no-escalation"] if rays_only else [])
    r = subprocess.run(cmd, cwd=str(out.parent), stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                       timeout=seconds + 120)
    summ = json.loads((out / "SUMMARY.json").read_text()) if (out / "SUMMARY.json").exists() else {}
    start = None
    if (out / "events.jsonl").exists():
        for line in (out / "events.jsonl").open():
            e = json.loads(line)
            if e.get("event") == "loaded":
                start = e.get("score")
                break
    best = sorted(out.glob("BEST_SCORE0_*.candidate.json.gz"))
    return summ, start, (best[0] if best else None), ("" if r.returncode == 0 else _tail(r.stderr))


def rerun(doc, outroot, seconds, seeds, randoms, rays_only=False):
    import default_start                      # src/height_search; needs SciPy (and highspy when fibres are tied)
    t0 = time.time()
    rid = doc["_id"]
    res = {"id": rid, "dim": doc["DIM"]}
    notes = []
    try:
        prob = terminal_problem(doc)
        res.update(terminal_dimension=prob["dimension"], lattice_points=len(prob["points"]), hyperplanes=len(prob["walls"]))
        # 1. the default starting height, in this process
        start_payload = None
        try:
            start = default_start.seed36(prob["points"], prob["walls"])
        except ImportError:
            raise
        except Exception as e:                # the tie-breaking programme or its replay failed
            start = None
            notes.append("default starting height: %s: %s" % (type(e).__name__, e))
        if start is None and not notes:
            notes.append("default starting height: a fibre has only pairs crossing a hyperplane")
        if start is not None:
            h0, E, info = start
            h0 = [int(v) for v in h0.tolist()]
            res["tied_fibres"] = info["tied_fibres"]
            if heights_pass(prob, h0):
                res.update(method=DEFAULT, start_excess=0, moves=0, seconds=round(time.time() - t0, 2), passed=True)
                return res
            start_payload = {"schema": "default_start.v1", "problem": rid, "kind": "default starting height (Lemma 3.7)",
                             "regular_height_vector": h0, "selected_edges_by_offdiagonal_fiber": E.tolist(), "start": info}
        # 2., 3. the height search needs files
        d = Path(outroot) / rid
        d.mkdir(parents=True, exist_ok=True)
        pp = d / "problem.json"
        pp.write_text(json.dumps(prob, default=int))

        def anchors():
            if start_payload is not None:
                sp = d / "default_start.json"
                sp.write_text(json.dumps(start_payload, separators=(",", ":")))
                for s in range(1, seeds + 1):
                    yield SEARCH, sp, s
            for k in range(randoms):
                ad = d / ("random%d" % (k + 1))
                r = subprocess.run([PY, str(HS / "make_anchor.py"), "--problem", str(pp), "--output", str(ad), "--count", "1",
                                    "--seed", str(k + 1)], cwd=str(d), stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
                cands = sorted(ad.glob("*.json*"))
                if cands:
                    yield RANDOM, cands[0], 1
                elif r.returncode != 0:
                    notes.append("make_anchor: " + _tail(r.stderr))

        tried = 0
        for label, anchor, seed in anchors():
            tried += 1
            out = d / ("search_%s_seed%d" % (Path(anchor).stem.split(".")[0], seed))
            summ, start_excess, best, err = run_search(pp, Path(anchor).resolve(), out, seed, seconds, rays_only)
            if label == SEARCH and start_excess is not None:
                res.setdefault("start_excess", start_excess)
            if err:
                notes.append("height_search: " + err)
            if best is None:
                continue
            small = out / "heights.candidate.json.gz"       # small integer heights with the same graph
            r = subprocess.run([PY, str(HS / "compact.py"), "--problem", str(pp), "--input", str(best), "--output", str(small)],
                               cwd=str(out), stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
            if small.exists() and heights_pass(prob, read_heights(small)):
                res.update(method=label, moves=summ.get("moves"), seed=seed, searches=tried, rays=summ.get("rays"),
                           chambers=summ.get("chambers"), search_seconds=summ.get("seconds"),
                           lp_recenterings=summ.get("lp_recentres"), seconds=round(time.time() - t0, 2), passed=True)
                if label == RANDOM:
                    res["random_start_excess"] = start_excess
                return res
            notes.append("compact: " + (_tail(r.stderr) or "the small heights do not pass Proposition 3.6"))
        res.update(method=None, passed=False, searches=tried, seconds=round(time.time() - t0, 2))
    except ImportError as e:
        res.update(method=None, passed=False, error="%s (pip install numpy scipy highspy)" % e, seconds=round(time.time() - t0, 2))
    except Exception as e:  # report and continue with the next case
        res.update(method=None, passed=False, error="%s: %s" % (type(e).__name__, e), seconds=round(time.time() - t0, 2))
    if notes and not res.get("passed"):
        res["notes"] = notes[:6]
    return res


def _line_id(line):
    """the _id of a document line without parsing the whole document"""
    i = line.find('"_id"')
    j = line.find('"', line.find(":", i) + 1)
    return line[j + 1:line.find('"', j + 1)]


def _job(args):
    line, rest = args[0], args[1:]
    return rerun(json.loads(line), *rest)


def _quantiles(values):
    v = sorted(values)
    if not v:
        return None
    q = lambda p: v[min(len(v) - 1, int(p * len(v)))]
    return {"min": v[0], "median": statistics.median(v), "p90": q(0.9), "p99": q(0.99), "max": v[-1]}


def summarize(results):
    """counts and distributions of a list of result lines, by dimension"""
    out = collections.OrderedDict()
    for d in sorted({r.get("dim") or int(r["id"].split(".")[1][0]) for r in results}):
        rs = [r for r in results if (r.get("dim") or int(r["id"].split(".")[1][0])) == d]
        s = collections.OrderedDict()
        s["cases"] = len(rs)
        s["settled"] = sum(1 for r in rs if r.get("passed"))
        s["not_settled"] = sorted(r["id"] for r in rs if not r.get("passed"))
        s["by_method"] = dict(collections.Counter(r.get("method") or "not settled" for r in rs).most_common())
        table = collections.OrderedDict()
        for k in sorted({r.get("terminal_dimension") for r in rs if r.get("terminal_dimension") is not None}):
            rk = [r for r in rs if r.get("terminal_dimension") == k]
            searched = [r for r in rk if r.get("passed") and r.get("method") != DEFAULT]
            table[str(k)] = collections.OrderedDict([
                ("cases", len(rk)),
                ("by_method", dict(collections.Counter(r.get("method") or "not settled" for r in rk).most_common())),
                ("lattice_points", _quantiles([r["lattice_points"] for r in rk])),
                ("hyperplanes", _quantiles([r["hyperplanes"] for r in rk])),
                ("height_search_start_excess", _quantiles([r["start_excess"] for r in searched if r.get("start_excess") is not None])),
                ("height_search_moves", _quantiles([r["moves"] for r in searched if r.get("moves") is not None])),
                ("height_search_single_move", sum(1 for r in searched if r.get("moves") == 1)),
                ("height_search_seconds", _quantiles([r["search_seconds"] for r in searched if r.get("search_seconds") is not None])),
            ])
        s["by_terminal_dimension"] = table
        s["seconds_per_case"] = _quantiles([r["seconds"] for r in rs if r.get("seconds") is not None])
        s["seconds_total"] = round(math.fsum(r.get("seconds") or 0 for r in rs), 1)
        out[str(d)] = s
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--certificates", default=str(ROOT / "certificates"))
    ap.add_argument("--dims", type=int, nargs="*", default=None, help="default: every dimension with projection certificates")
    ap.add_argument("--ids", nargs="*", default=None)
    ap.add_argument("--ids-file", default=None, help="a file with one identifier per line (added to --ids)")
    ap.add_argument("--rays-only", action="store_true",
                    help="height searches with rays alone (height_search.py --no-escalation: no LP recentering, no search on pairs)")
    ap.add_argument("--sample", type=int, default=0, help="this many random cases per shard file")
    ap.add_argument("--shard", default=None, help="k/n: every n-th shard file, starting with the k-th")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--seconds", type=float, default=120, help="time limit of one height search")
    ap.add_argument("--seeds", type=int, default=3, help="height searches from the default starting height")
    ap.add_argument("--randoms", type=int, default=3, help="height searches from random quadratic heights")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--summary", action="store_true", help="only rewrite OUT/summary.json from OUT/results.jsonl")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    out = Path(a.out).resolve()          # the searches run with cwd = the case directory
    out.mkdir(parents=True, exist_ok=True)
    results_file = out / "results.jsonl"
    previous = [json.loads(l) for l in results_file.read_text().splitlines() if l.strip()] if results_file.exists() else []

    def write_summary(results):
        (out / "summary.json").write_text(json.dumps(summarize(results), indent=1) + "\n")

    if a.summary:
        write_summary(previous)
        print(json.dumps({d: s["by_method"] for d, s in summarize(previous).items()}, indent=1))
        return 0
    if not (HS / "libqtn.so").exists():
        raise SystemExit("build the engine first:  cc -O3 -march=native -std=gnu11 -fPIC -shared "
                         "-o src/height_search/libqtn.so src/height_search/qtncore.c")
    try:
        import highspy, scipy  # noqa: F401
    except ImportError as e:
        raise SystemExit("%s -- pip install numpy scipy highspy" % e)
    root = Path(a.certificates)
    ids = set(a.ids or [])
    if a.ids_file:
        ids |= {l.split()[0] for l in Path(a.ids_file).read_text().splitlines() if l.strip()}
    ids = ids or None
    if ids:
        dims = sorted({int(i.split(".")[1][0]) for i in ids})
    elif a.dims:
        dims = a.dims
    else:
        dims = sorted(int(p.name[3:]) for p in root.glob("dim[1-9]") if (p / "projection").is_dir())
    files = []
    for d in dims:
        files += sorted((root / ("dim%d" % d) / "projection").glob("shard-*.jsonl.gz"))
    if a.shard:
        k, n = map(int, a.shard.split("/"))
        files = files[k - 1::n]
    done = {r["id"] for r in previous}   # resumable: cases already in results.jsonl are skipped
    if done:
        print("resuming: %d cases already in %s" % (len(done), results_file), flush=True)
    rng = random.Random(a.seed)

    def tasks():                         # document lines, one shard file at a time; parsed in the workers
        for f in files:
            lines = gzip.open(f, "rt").read().splitlines()
            if ids is not None:
                lines = [l for l in lines if _line_id(l) in ids]
            if a.sample and len(lines) > a.sample:
                lines = rng.sample(lines, a.sample)
            for l in lines:
                if _line_id(l) not in done:
                    yield (l, str(out), a.seconds, a.seeds, a.randoms, a.rays_only)

    results = list(previous)
    tally = collections.Counter()
    with Pool(a.jobs) as pool, results_file.open("a") as rf:
        for r in pool.imap_unordered(_job, tasks()):
            rf.write(json.dumps(r) + "\n")
            rf.flush()
            results.append(r)
            tally[r.get("method") or "not settled"] += 1
            if r.get("method") != DEFAULT or sum(tally.values()) % 500 == 0:
                print("%-22s %s" % (r["id"], json.dumps({k: v for k, v in r.items() if k != "id"})), flush=True)
    write_summary(results)
    print(json.dumps(dict(tally), indent=1))
    return 0 if all(r.get("passed") for r in results) else 1


if __name__ == "__main__":
    sys.exit(main())
