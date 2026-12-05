"""Command line: verify certificate shards.

    python3 certificates/verify.py                         every shard of every dimension
    python3 certificates/verify.py --dims 1 2 3 4 5 6 7    dimensions 1 to 7
    python3 certificates/verify.py --dims 9 --types projection --shard 3/40 --jobs 8
    python3 certificates/verify.py --ids F.7D.010348 F.8D.196523
    python3 certificates/verify.py --dims 8 --sample 1000 --seed 1

Verdicts are appended to OUT/verdicts-dimN.jsonl (one line per document) and a summary is printed and written to
OUT/summary.json.  Documents already in the verdict files are skipped, so an interrupted run resumes.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import random
import sys
import time
from multiprocessing import Pool
from pathlib import Path

from .document import verify_document

TYPES = ("structural", "projection", "exceptional")


def shard_files(root, dims, types):
    files = []
    for d in dims:
        for t in types:
            files += sorted((root / ("dim%d" % d) / t).glob("shard-*.jsonl.gz"))
    return files


def check_sums(root, dims):
    """Compare every shard with the dimension's SHA256SUMS."""
    bad = []
    for d in dims:
        sums = root / ("dim%d" % d) / "SHA256SUMS"
        if not sums.exists():
            continue
        for line in sums.read_text().split("\n"):
            if not line.strip():
                continue
            digest, name = line.split(None, 1)
            p = root / ("dim%d" % d) / name.strip()
            if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
                bad.append(str(p))
    return bad


def _work(line):
    return verify_document(json.loads(line))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="verify.py", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[2] / "certificates"))
    ap.add_argument("--dims", type=int, nargs="*", default=None, help="default: every dimension in --root")
    ap.add_argument("--types", nargs="*", default=list(TYPES), choices=TYPES)
    ap.add_argument("--ids", nargs="*", default=None, help="identifiers (or a file of identifiers with --ids @FILE)")
    ap.add_argument("--shard", default=None, help="k/n: the k-th of n slices of the shard files (1-based)")
    ap.add_argument("--sample", type=int, default=0, help="verify this many random documents per shard file")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--out", default="verification")
    ap.add_argument("--no-checksums", action="store_true")
    ap.add_argument("--verbose", action="store_true", help="print every verdict")
    a = ap.parse_args(argv)
    root = Path(a.root)
    if not a.dims:
        a.dims = sorted(int(p.name[3:]) for p in root.glob("dim[1-9]") if p.is_dir())
    ids = None
    if a.ids is not None:
        ids = set()
        for x in a.ids:
            ids |= set(Path(x[1:]).read_text().split()) if x.startswith("@") else {x}
        dims = sorted({int(i.split(".")[1][0]) for i in ids})
        a.dims = [d for d in a.dims if d in dims] or dims
    if not a.no_checksums:
        bad = check_sums(root, a.dims)
        if bad:
            print("SHA-256 mismatch:", *bad, sep="\n  ")
            return 2
    files = shard_files(root, a.dims, a.types)
    if a.shard:
        k, n = map(int, a.shard.split("/"))
        files = files[k - 1::n]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    done = set()
    for d in a.dims:
        vf = out / ("verdicts-dim%d.jsonl" % d)
        if vf.exists():
            done |= {json.loads(l)["id"] for l in vf.open() if l.strip()}
    rng = random.Random(a.seed)
    totals = {"documents": 0, "passed": 0, "failed": 0, "seconds": 0.0}
    failures = []
    t0 = time.time()
    with Pool(a.jobs) as pool:
        for f in files:
            lines = gzip.open(f, "rt").read().splitlines()
            if ids is not None:
                lines = [l for l in lines if json.loads(l[:l.find(',"DIM"')] + "}")["_id"] in ids] if lines else []
            if a.sample and len(lines) > a.sample:
                lines = rng.sample(lines, a.sample)
            lines = [l for l in lines if l[8:l.find('"', 8)] not in done]
            if not lines:
                continue
            d = int(f.parts[-3][3:])
            with (out / ("verdicts-dim%d.jsonl" % d)).open("a") as vf:
                for r in pool.imap(_work, lines, chunksize=max(1, min(64, len(lines) // (4 * a.jobs) or 1))):
                    vf.write(json.dumps(r) + "\n")
                    totals["documents"] += 1
                    totals["seconds"] += r["seconds"]
                    if r["passed"]:
                        totals["passed"] += 1
                    else:
                        totals["failed"] += 1
                        failures.append(r)
                    if a.verbose or not r["passed"]:
                        print(("PASSED " if r["passed"] else "FAILED ") + r["id"] + "  " + r["message"], flush=True)
            print("%s: %d documents, %d failed so far (%.0f s)" % (f.relative_to(root), len(lines), totals["failed"],
                                                                    time.time() - t0), flush=True)
    totals["wall_seconds"] = round(time.time() - t0, 1)
    totals["seconds"] = round(totals["seconds"], 1)
    summary = dict(totals, dims=a.dims, types=a.types, shard=a.shard, sample=a.sample,
                   failures=[{"id": r["id"], "message": r["message"]} for r in failures[:100]])
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k != "failures"}))
    return 0 if totals["failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
