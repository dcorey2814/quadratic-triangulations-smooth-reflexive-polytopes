#!/usr/bin/env python3
"""Continue a whole-dimension run with another number of processes without losing what is done.

    python3 discovery/reshard_journals.py RUN/dim7 4          # then: sh discovery/discover_dimensions.sh RUN 4 7

Every process of discovery/discover_dimensions.sh continues from its own journal, RUN/dim<d>/journal-shard-000k-of-N.jsonl,
so a run restarted with another N would start the dimension again.  This script writes, for the new N, the journals a
run with N processes would have by now: the last proved_yes line of every polytope, taken from all journals of the
directory, goes to the journal of the shard that the polytope belongs to (the k-th of every N identifiers of
RUN/ids/dim<d>/ids.txt.gz, as in discover.jl --shard k/N).  The certificates stay where they are; the lines name them.
Lines are only added, never removed, and running it twice adds nothing.  Python standard library only.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dim", help="the directory of one dimension of a run, RUN/dim<d>")
    ap.add_argument("jobs", type=int, help="the new number of processes")
    ap.add_argument("--ids", default=None, help="the identifier list (default RUN/ids/dim<d>/ids.txt.gz)")
    a = ap.parse_args(argv)
    run = Path(a.run_dim).resolve()
    m = re.fullmatch(r"dim(\d)", run.name)
    if not m:
        raise SystemExit("%s is not a directory dim<d> of a run" % run)
    ids_file = Path(a.ids) if a.ids else run.parent / "ids" / run.name / "ids.txt.gz"
    with gzip.open(ids_file, "rt") as f:
        ids = [line.strip() for line in f if line.strip() and not line.startswith("#")]
    n = a.jobs
    if n < 2:
        raise SystemExit("with one process the run is not split into shards; use at least 2")
    shard_of = {ident: k % n + 1 for k, ident in enumerate(ids)}       # discover.jl: all_ids[k:n:end], k from 1
    proved = {}                                                         # id -> its last proved_yes line
    journals = sorted(p for p in run.glob("journal-*.jsonl") if not p.name.startswith("."))
    for p in journals:
        with p.open() as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except ValueError:            # the last line of an interrupted run
                    continue
                if r.get("decision") == "proved_yes" and r.get("certificate") and r.get("certificate_verified") is True:
                    proved[r["id"]] = line
    added = 0
    for k in range(1, n + 1):
        target = run / ("journal-shard-%04d-of-%d.jsonl" % (k, n))
        have = set()
        if target.exists():
            text = target.read_text()
            for line in text.splitlines():
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if r.get("decision") == "proved_yes":
                    have.add(r["id"])
            needs_newline = bool(text) and not text.endswith("\n")
        else:
            needs_newline = False
        new = [proved[i] for i in sorted(proved) if shard_of.get(i) == k and i not in have]
        if new:
            with target.open("a") as f:
                f.write(("\n" if needs_newline else "") + "\n".join(new) + "\n")
        added += len(new)
        print("%s: %d proved polytopes (%d added)" % (target.name, len(have) + len(new), len(new)))
    unknown = sorted(set(proved) - set(shard_of))
    if unknown:
        print("%d proved polytopes are not in %s: %s ..." % (len(unknown), ids_file, " ".join(unknown[:5])))
    print("%d of %d polytopes proved so far; %d lines added" % (len(proved), len(ids), added))
    return 0


if __name__ == "__main__":
    sys.exit(main())
