#!/usr/bin/env python3
"""Write facet files for discovery/discover.jl from the certificates.

    python3 discovery/facets.py F.7D.010348 F.9D.f16.0094268 --out runs/facets
    python3 discovery/facets.py --dims 8 --types projection --out runs/facets/dim8     # every projection case

Each file is OUT/<id>.json = {"id": ..., "facets": [[b, a1, ..., ad], ...]} (b + a.x >= 0, polyDB's presentation),
the input of `julia --project=. discovery/discover.jl --facets FILE`.
"""
import argparse
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("ids", nargs="*")
ap.add_argument("--dims", type=int, nargs="*", default=[1, 2, 3, 4, 5, 6, 7, 8, 9])
ap.add_argument("--types", nargs="*", default=["structural", "projection", "exceptional"])
ap.add_argument("--out", required=True)
a = ap.parse_args()
want = set(a.ids)
dims = sorted({int(i.split(".")[1][0]) for i in want}) if want else a.dims
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)
n = 0
for d in dims:
    for t in a.types:
        for f in sorted((ROOT / "certificates" / ("dim%d" % d) / t).glob("shard-*.jsonl.gz")):
            for line in gzip.open(f, "rt"):
                doc = json.loads(line)
                if want and doc["_id"] not in want:
                    continue
                (out / (doc["_id"] + ".json")).write_text(json.dumps({"id": doc["_id"], "facets": doc["FACETS"]}))
                n += 1
print("wrote %d facet files to %s" % (n, out))
