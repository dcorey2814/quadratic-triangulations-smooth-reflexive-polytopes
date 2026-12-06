"""Command line: verify certificate shards.

    python3 certificates/verify.py                         every shard of every dimension
    python3 certificates/verify.py --dims 1 2 3 4 5 6 7    dimensions 1 to 7
    python3 certificates/verify.py --dims 9 --shard 3/80   one of 80 slices of dimension 9 (a task of an array job)
    python3 certificates/verify.py --ids F.7D.010348 F.8D.196523
    python3 certificates/verify.py --dims 8 --sample 1000 --seed 1
    python3 certificates/verify.py --summary               check nothing: count the verdicts that OUT holds

Verdicts are appended to OUT/verdicts-dimN.jsonl, one line per document.  A document that has a verdict in OUT is not
checked again, so a run that was stopped (Ctrl-C) goes on where it stopped when the same command is given again.  A
run with --shard k/n writes to a file of its own, OUT/verdicts-dimN.slice-k-of-n.jsonl, so that the tasks of an array
job can share OUT.  The summary that is printed at the end and written to OUT/summary.json (with --shard:
OUT/summary.slice-k-of-n.json) counts all the documents selected, whenever they were checked.  Exit status: 0 when
every document selected has passed, 1 when one has failed, 3 when --summary finds documents without a verdict.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import random
import signal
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


def _ignore_interrupt():
    signal.signal(signal.SIGINT, signal.SIG_IGN)      # Ctrl-C is handled by the main process, which ends the others


def read_verdicts(out, dims):
    """The verdicts that OUT holds: the identifiers, those that failed (identifier -> message), and the number of
    lines that cannot be read (a line is cut off when a run is killed while it writes)."""
    done, failed, unreadable = set(), {}, 0
    for d in dims:
        for vf in sorted(out.glob("verdicts-dim%d*.jsonl" % d)):
            with vf.open() as f:
                for line in f:
                    if not line.strip():
                        continue
                    try:
                        r = json.loads(line)
                        ident, passed = r["id"], bool(r["passed"])
                    except (ValueError, KeyError, TypeError):
                        unreadable += 1
                        continue
                    done.add(ident)
                    if passed:
                        failed.pop(ident, None)
                    else:
                        failed[ident] = r.get("message", "")
    return done, failed, unreadable


def open_verdicts(path):
    """Open a verdict file for appending; a last line that was cut off is ended first."""
    if path.exists() and path.stat().st_size:
        with path.open("rb") as f:
            f.seek(-1, 2)
            cut_off = f.read(1) != b"\n"
        if cut_off:
            with path.open("a") as f:
                f.write("\n")
    return path.open("a")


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
    ap.add_argument("--summary", action="store_true",
                    help="check nothing: count the verdicts in --out for the documents selected and write the summary")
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
    tag = ""
    if a.shard:
        k, n = map(int, a.shard.split("/"))
        if not 1 <= k <= n:
            ap.error("--shard k/n needs 1 <= k <= n")
        files = files[k - 1::n]
        tag = ".slice-%d-of-%d" % (k, n)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    done, failed_before, unreadable = read_verdicts(out, a.dims)
    rng = random.Random(a.seed)
    count = lambda: {"documents": 0, "passed": 0, "failed": 0, "without_verdict": 0}   # noqa: E731
    totals = dict(count(), checked_now=0, checked_before=0, seconds=0.0)
    by_dim = {d: count() for d in a.dims}
    failures = []
    t0 = time.time()
    pool = None if a.summary else Pool(a.jobs, initializer=_ignore_interrupt)
    try:
        for f in files:
            lines = gzip.open(f, "rt").read().splitlines()
            if ids is not None:
                lines = [l for l in lines if json.loads(l[:l.find(',"DIM"')] + "}")["_id"] in ids] if lines else []
            if a.sample and len(lines) > a.sample:
                lines = rng.sample(lines, a.sample)
            if not lines:
                continue
            d = int(f.parts[-3][3:])
            todo = []
            for l in lines:
                ident = l[8:l.find('"', 8)]
                if ident not in done:
                    todo.append(l)
                    continue
                totals["checked_before"] += 1
                if ident in failed_before:
                    failures.append({"id": ident, "message": failed_before[ident]})
                for c in (totals, by_dim[d]):
                    c["documents"] += 1
                    c["failed" if ident in failed_before else "passed"] += 1
            if a.summary:
                for c in (totals, by_dim[d]):
                    c["documents"] += len(todo)
                    c["without_verdict"] += len(todo)
                continue
            if not todo:
                continue
            with open_verdicts(out / ("verdicts-dim%d%s.jsonl" % (d, tag))) as vf:
                for r in pool.imap(_work, todo, chunksize=max(1, min(64, len(todo) // (4 * a.jobs) or 1))):
                    vf.write(json.dumps(r) + "\n")
                    totals["checked_now"] += 1
                    totals["seconds"] += r["seconds"]
                    for c in (totals, by_dim[d]):
                        c["documents"] += 1
                        c["passed" if r["passed"] else "failed"] += 1
                    if not r["passed"]:
                        failures.append({"id": r["id"], "message": r["message"]})
                    if a.verbose or not r["passed"]:
                        print(("PASSED " if r["passed"] else "FAILED ") + r["id"] + "  " + r["message"], flush=True)
            print("%s: %d documents, %d failed so far (%.0f s)" % (f.relative_to(root), len(todo), totals["failed"],
                                                                    time.time() - t0), flush=True)
    except KeyboardInterrupt:
        if pool is not None:
            pool.terminate()
        print("\nstopped: %d documents were checked in this run and their verdicts are in %s; the same command goes on "
              "from there" % (totals["checked_now"], out), flush=True)
        return 130
    finally:
        if pool is not None:
            pool.terminate()
            pool.join()
    totals["wall_seconds"] = round(time.time() - t0, 1)
    totals["seconds"] = round(totals["seconds"], 1)
    summary = dict(totals, dims=a.dims, types=a.types, shard=a.shard, sample=a.sample,
                   by_dimension={str(d): c for d, c in by_dim.items()}, unreadable_verdict_lines=unreadable,
                   failures=failures[:100])
    (out / ("summary%s.json" % tag)).write_text(json.dumps(summary, indent=1))
    for d in a.dims:
        c = by_dim[d]
        if c["documents"]:
            print("dimension %d: %d documents, %d passed, %d failed" % (d, c["documents"], c["passed"], c["failed"])
                  + (", %d without a verdict" % c["without_verdict"] if a.summary else ""))
    print(json.dumps({k: v for k, v in summary.items() if k not in ("failures", "by_dimension")}))
    if totals["failed"]:
        return 1
    return 3 if totals["without_verdict"] else 0


if __name__ == "__main__":
    sys.exit(main())
