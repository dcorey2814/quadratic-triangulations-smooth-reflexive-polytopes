#!/usr/bin/env python3
"""Read Paffenholz's lists of smooth reflexive polytopes (https://polymake.org/polytopes/paffenholz/www/fano.html).

    python3 discovery/paffenholz.py ids     --source DIR --dims 3 4 5 6 7 --out runs/ids
    python3 discovery/paffenholz.py facets  --source DIR --dims 7 --out runs/facets        # one facet file per polytope
    python3 discovery/paffenholz.py compare --source DIR --dims 3 4 5 6 7                   # certificates/ against the lists
                                            (--certificates FOLDER: another folder with dim<d>/)

DIR holds the files as downloaded:

    fano-v3d.tgz ... fano-v6d.tgz       dimensions 3-6: one polymake file F.<d>D.<nnnn>.poly per polytope (its FACETS are read)
    smooth_fano_7d.gz, smooth_fano_8d.gz    dimensions 7, 8: blocks "FACETS" + rows (b a), b + a.x >= 0, in the order of the identifiers
    fv-09-<f>p.gz                       dimension 9, by number of facets: the same blocks; identifiers F.9D.f<f>.<nnnnnnn>

The identifiers are those of polyDB (Polytopes.Lattice.SmoothReflexive), which was made from these lists: in a tarball
the name of the member, in a facet list the position of the block (from 0).  Dimensions 1 and 2 are not on the page;
polyDB has them as F.1D.0 and F.2D.0, ..., F.2D.4, and they are listed below.

`ids` writes OUT/dim<d>/ids.txt.gz, the list `discovery/discover.jl --shard k/n` reads (QT_DATA=OUT).  `facets` writes
the input files of `discovery/discover.jl --facets`.  `compare` checks, for every polytope of the list, that
certificates/dim<d> has a document with this identifier whose FACETS are the same rows (in any order), and that there
is no other document.  Python standard library only; nothing here needs polymake.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
import tarfile
from fractions import Fraction
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# polyDB, Polytopes.Lattice.SmoothReflexive, read on 2026-12-04 (not on Paffenholz's page)
LOW = {
    1: {"F.1D.0": [[1, 1], [1, -1]]},
    2: {"F.2D.0": [[1, 0, 1], [1, -1, -1], [1, 1, 0]],
        "F.2D.1": [[1, -1, 0], [1, 0, 1], [1, 0, -1], [1, 1, 0]],
        "F.2D.2": [[1, -1, -1], [1, 1, 0], [1, -1, 0], [1, 0, 1]],
        "F.2D.3": [[1, 0, 1], [1, 0, -1], [1, 1, 0], [1, -1, -1], [1, -1, 0]],
        "F.2D.4": [[1, 0, -1], [1, 0, 1], [1, 1, -1], [1, -1, 0], [1, -1, 1], [1, 1, 0]]},
}
COUNTS = {1: 1, 2: 5, 3: 18, 4: 124, 5: 866, 6: 7622, 7: 72256, 8: 749892, 9: 8229721}

_FACETS = re.compile(r'<property name="FACETS">\s*<m>(.*?)</m>', re.S)
_ROW = re.compile(r"<v>([^<]*)</v>")


def _primitive(entries):
    """a row with rational entries (a few polymake files have rows such as 1/3 -1/3 0 ...) as a primitive integer row"""
    row = [Fraction(x) for x in entries]
    den = 1
    for x in row:
        den = den * x.denominator // gcd(den, x.denominator)
    row = [int(x * den) for x in row]
    g = 0
    for x in row:
        g = gcd(g, abs(x))
    return [x // g for x in row]


def _blocks(path):
    """the blocks of a facet list, in order"""
    rows = None
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line == "FACETS":
                if rows is not None:
                    yield rows
                rows = []
            elif line:
                rows.append([int(x) for x in line.split()])
    if rows is not None:
        yield rows


def polytopes(source, d):
    """(identifier, facet rows) for every polytope of dimension d, in the order of the identifiers"""
    source = Path(source)
    if d in LOW:
        yield from sorted(LOW[d].items())
    elif d <= 6:
        found = {}
        with tarfile.open(source / ("fano-v%dd.tgz" % d)) as tar:
            for member in tar:
                m = re.search(r"(F\.%dD\.\d+)\.poly$" % d, member.name)
                if not m:
                    continue
                text = tar.extractfile(member).read().decode()
                name = re.search(r'<object name="([^"]+)"', text).group(1)
                if name != m.group(1):
                    raise ValueError("%s holds the object %s" % (member.name, name))
                block = _FACETS.search(text)
                if block is None:
                    raise ValueError("%s has no FACETS" % member.name)
                found[name] = [_primitive(r.split()) for r in _ROW.findall(block.group(1))]
        yield from sorted(found.items())
    elif d in (7, 8):
        for k, rows in enumerate(_blocks(source / ("d8" if (source / "d8").is_dir() and d == 8 else "") / ("smooth_fano_%dd.gz" % d))):
            yield "F.%dD.%06d" % (d, k), rows
    elif d == 9:
        for path in sorted(source.glob("fv-09-*p.gz")):
            f = re.search(r"fv-09-(\d+)p", path.name).group(1)
            for k, rows in enumerate(_blocks(path)):
                yield "F.9D.f%s.%07d" % (f, k), rows
    else:
        raise ValueError("no list for dimension %d" % d)


def _documents(d, certificates):
    """(identifier, the text of FACETS) of every document of certificates/dim<d>, without parsing the rest"""
    for t in ("structural", "projection", "exceptional"):
        for f in sorted((Path(certificates) / ("dim%d" % d) / t).glob("shard-*.jsonl.gz")):
            with gzip.open(f, "rt") as fh:
                for line in fh:
                    if not line.startswith('{"_id":"'):
                        raise ValueError("%s: a line does not start with _id" % f)
                    yield line[8:line.index('"', 8)], line[line.index('"FACETS":') + 9:line.index(',"QT_TYPE"')]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("ids", "facets", "compare"))
    ap.add_argument("--source", required=True, help="the directory with Paffenholz's files")
    ap.add_argument("--dims", type=int, nargs="+", default=[3, 4, 5, 6, 7])
    ap.add_argument("--out", default=None)
    ap.add_argument("--certificates", default=str(ROOT / "certificates"), help="compare: the folder with dim<d>/")
    a = ap.parse_args(argv)
    status = 0
    for d in a.dims:
        if a.command == "ids":
            ids = [i for i, _ in polytopes(a.source, d)]
            p = Path(a.out) / ("dim%d" % d) / "ids.txt.gz"
            p.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(p, "wt") as f:
                f.write("\n".join(ids) + "\n")
            print("dimension %d: %d identifiers -> %s%s" % (d, len(ids), p, "" if len(ids) == COUNTS[d] else "  (expected %d)" % COUNTS[d]))
            status |= len(ids) != COUNTS[d]
        elif a.command == "facets":
            out = Path(a.out) / ("dim%d" % d)
            out.mkdir(parents=True, exist_ok=True)
            n = 0
            for i, rows in polytopes(a.source, d):
                (out / (i + ".json")).write_text(json.dumps({"id": i, "facets": rows}))
                n += 1
            print("dimension %d: %d facet files -> %s" % (d, n, out))
        else:
            listed = {i: sorted(map(tuple, rows)) for i, rows in polytopes(a.source, d)}
            seen, different, unknown = set(), [], []
            for i, text in _documents(d, a.certificates):
                if i not in listed:
                    unknown.append(i)
                elif sorted(map(tuple, json.loads(text))) != listed[i]:
                    different.append(i)
                seen.add(i)
            missing = sorted(set(listed) - seen)
            ok = not (missing or different or unknown) and len(listed) == COUNTS[d]
            print("dimension %d: %d polytopes in the list, %d documents; %d without a document, %d with other facets, "
                  "%d documents not in the list%s" % (d, len(listed), len(seen), len(missing), len(different), len(unknown),
                                                       "" if ok else "   <-- DIFFERENT"))
            for name, ids in (("without a document", missing), ("other facets", different), ("not in the list", unknown)):
                if ids:
                    print("   %s: %s%s" % (name, " ".join(ids[:8]), " ..." if len(ids) > 8 else ""))
            status |= not ok
    return status


if __name__ == "__main__":
    sys.exit(main())
