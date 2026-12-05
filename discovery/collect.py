#!/usr/bin/env python3
"""Make certificates/dim<d>/ from a run of the pipeline on a whole dimension.

    sh discovery/discover_dimensions.sh RUN 6 1 2 3 4 5 6 7        # Julia: journals and certificates in RUN/dim<d>/
    python3 discovery/collect.py --run RUN --dims 1 2 3 4 5 6 7    # this script
    python3 certificates/verify.py --dims 1 2 3 4 5 6 7            # then check every document

For every polytope that the run proved, the certificate written by Julia (RUN/dim<d>/certificates-*/ID.proof.json.gz,
with ID.proof.json.hpps.json.gz for a projection) is rewritten as one document of the format of certificates/README.md:
the facets, and either the steps of the structural proof tree with the one choice each needs, or the change of
coordinates, the sequence of deleted coordinates and the heights on the lattice points of the last polytope, in
lexicographic order.  Certificates of single cases (discover.jl --facets/--polydb ID --output RUN/dim<d>/singles) are
read too.

A document that certificates/dim<d>/ already holds is never changed (use --no-keep to make everything from the run
alone): the run only adds the polytopes that have no document yet, so the script can be run again at any time.  In
dimensions 6 and 7 the documents of the polytopes outside the theorem of Haase-Paffenholz-Piechnik-Santos, whose
certificates the paper describes, are older than the whole-dimension run and stay; what the run found for them is in
the table of the run.  The output is written to --out (default certificates/):

    dim<d>/{structural,projection,exceptional}/shard-NNNN.jsonl.gz   sorted by identifier, 10,000 documents per shard
    dim<d>/INDEX.tsv.gz, SUMMARY.json, SHA256SUMS
    dim<d>/BEYOND_HPPS.tsv       (dimensions 6 and 7) the polytopes not settled by Haase-Paffenholz-Piechnik-Santos

and a table of the run, one line per polytope, to --records (default discovery/runs): dim<d>/discover.tsv.gz.

Reading the certificates of a large dimension takes time (minutes for dimension 7).  With --cache DIR the converted
documents are kept in DIR/collect-dim<d>.jsonl, so a call that was interrupted goes on where it stopped, and with
--budget SECONDS a call stops reading after that time and ends with status 3: call it again until the status is 0.

Nothing here needs polymake or OSCAR, and nothing is trusted: certificates/verify.py checks every document from its
facets.  Python standard library only.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import hashlib
import io
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TYPES = ("structural", "projection", "exceptional")
SHARD_SIZE = 10000
POLYTOPES = {1: 1, 2: 5, 3: 18, 4: 124, 5: 866, 6: 7622, 7: 72256, 8: 749892, 9: 8229721}   # smooth reflexive polytopes

REASON = {"type_a": "type A", "cartesian_product": "product", "interval_product": "product with a segment",
          "unit_chimney": "unit chimney", "unit_chimney_direction": "unit chimney", "simplex_fiber": "simplex fiber",
          "integral_interval": "segment", "quadratic_polygon": "polygon"}
ONE_CHILD = {"unit_chimney", "unit_chimney_direction", "interval_product", "simplex_fiber"}
LEAVES = {"type_a", "known_smooth_reflexive_base", "quadratic_polygon", "integral_interval"}

# the polytopes of dimensions 6 and 7 that the theorem of Haase-Paffenholz-Piechnik-Santos (arXiv:1405.1687) leaves open
BEYOND_HPPS = {
    6: {"F.6D.0803": "R", "F.6D.2616": "T(3,4)"},
    7: {"F.7D.004065": "", "F.7D.005078": "", "F.7D.005079": "", "F.7D.009004": "", "F.7D.010348": "", "F.7D.010351": "",
        "F.7D.010869": "unit chimney over R", "F.7D.010986": "unit chimney over R", "F.7D.011756": "R x [-1,1]",
        "F.7D.019743": "", "F.7D.026245": "", "F.7D.026254": "", "F.7D.026312": "", "F.7D.026669": "",
        "F.7D.032084": "unit chimney over T(3,4)", "F.7D.032088": "T(3,4) x [-1,1]"},
}


def J(v):
    return json.dumps(v, separators=(",", ":"))


def read_json(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def integer(text):
    """a constant written by Julia ("1//1", "5//2", 1) as an integer"""
    s = str(text)
    num, _, den = s.partition("//")
    if den not in ("", "1"):
        raise ValueError("nonintegral constant %s" % s)
    return int(num)


def facets_of(source):
    return [[integer(b)] + [int(x) for x in a] for b, a in zip(source["constants"], source["normals"])]


def structural_steps(node):
    """the proof tree in preorder; every step keeps the one choice its method needs"""
    m, w = node["method"], node.get("witness") or {}
    step = collections.OrderedDict([("METHOD", m)])
    if m == "type_a":
        step["MAP"] = w["map"]
    elif m == "unit_chimney":
        step["COORDINATE"] = int(w["coordinate"])
    elif m == "unit_chimney_direction":
        if int(w["normalized_step"]["coordinate"]) != 1:
            raise ValueError("a direction chimney that is not in the first normalized coordinate")
        step["MATRIX"] = w["normalization"]
    elif m == "interval_product":
        step["MATRIX"] = w["normalization"]
    elif m == "cartesian_product":
        step["COORDINATE_BLOCKS"] = w["coordinate_blocks"]
    elif m == "simplex_fiber":
        step["FIBER_COORDINATES"] = w["fiber_coordinates"]
    elif m not in LEAVES:
        raise ValueError("no document form for the structural method %r" % m)
    children = node.get("children") or []
    expected = 1 if m in ONE_CHILD else 0 if m in LEAVES else len(step["COORDINATE_BLOCKS"])
    if len(children) != expected:
        raise ValueError("%s with %d children" % (m, len(children)))
    out = [step]
    for c in children:
        out += structural_steps(c)
    return out


def projection_block(h, d):
    """the PROJECTION block from the projection certificate written by Julia (ID.proof.json.hpps.json.gz)"""
    U = [[int(x) for x in r] for r in h["normalization"]["map_original_to_normalized"]]
    if len(U) != d or any(len(r) != d for r in U):
        raise ValueError("the change of coordinates is not %d x %d" % (d, d))
    t = h["terminal_quadratic_triangulation"]
    points = [tuple(int(x) for x in p) for p in t["points"]]
    heights = [int(x) for x in t["regular_height_vector"]]
    if len(points) != len(heights) or len(set(points)) != len(points):
        raise ValueError("points and heights of the last polytope do not match")
    order = sorted(range(len(points)), key=lambda i: points[i])
    block = collections.OrderedDict()
    if any(U[i][j] != (i == j) for i in range(d) for j in range(d)):
        block["MATRIX"] = U
    block["SEQUENCE"] = [int(s["deleted_current_coordinate"]) for s in h["projection_chain"]]
    block["HEIGHTS"] = [heights[i] for i in order]
    block["N_LATTICE_POINTS"] = len(points)
    block["NORMALIZED_VOLUME"] = int(t["expected_normalized_volume"])
    if len(points[0]) != d - len(block["SEQUENCE"]):
        raise ValueError("the last polytope has dimension %d after %d deletions from dimension %d"
                         % (len(points[0]), len(block["SEQUENCE"]), d))
    return block, len(points[0])


def document(ident, d, path):
    """the document of one polytope from the certificate file at `path`"""
    root = read_json(path)
    if root.get("identifier", ident) != ident:
        raise ValueError("the certificate is for %s" % root.get("identifier"))
    doc = collections.OrderedDict([("_id", ident), ("DIM", d), ("FACETS", facets_of(root["source"]))])
    if any(len(r) != d + 1 for r in doc["FACETS"]):
        raise ValueError("facet rows do not have %d entries" % (d + 1))
    if root["method"] == "hpps_dlfmr_fallback":
        block, k = projection_block(read_json(Path(path).parent / root["hpps_certificate"]), d)
        doc["QT_TYPE"], doc["QT_REASON"], doc["PROJECTION"] = "projection", "projection to dimension %d" % k, block
    else:
        if root["method"] not in REASON:
            raise ValueError("unexpected method %r at the root" % root["method"])
        doc["QT_TYPE"], doc["QT_REASON"], doc["STRUCTURAL"] = "structural", REASON[root["method"]], structural_steps(root)
    return doc


# ---------------------------------------------------------------------------------------------------------------------
# the run

def journal_rows(run_dir):
    """the last journal line of every polytope, over all journals of the dimension"""
    latest = {}
    for jf in sorted(run_dir.glob("journal-*.jsonl")):
        with jf.open() as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except ValueError:          # the last line of an interrupted run
                    continue
                old = latest.get(r["id"])
                if old is None or old.get("decision") != "proved_yes" or r.get("decision") == "proved_yes":
                    latest[r["id"]] = r
    return latest


def certificate_dirs(run_dir):
    return sorted(p for p in run_dir.glob("certificates-*") if p.is_dir()) + [run_dir / "singles", run_dir]


def certificate_file(run_dir, dirs, ident, row):
    """where the certificate of `ident` is: where the journal says, or under that name beside the journal (the journal
    records the path on the machine of the run, which need not be this one), or among the single cases"""
    name = ident + ".proof.json"
    cands = []
    if row and row.get("certificate"):
        recorded = Path(row["certificate"])
        cands += [recorded, run_dir / recorded.parent.name / recorded.name]
    for sub in dirs:
        cands += [sub / (name + ".gz"), sub / name]
    return next((c for c in cands if c.is_file()), None)


def record(ident, row, doc):
    """one line of the table of the run"""
    h = (row or {}).get("hpps") or {}
    sat = ((h.get("run_statistics") or {}).get("sat")) or []
    return [ident, (row or {}).get("decision") or "single case", doc["QT_TYPE"] if doc else "", doc["QT_REASON"] if doc else "",
            (row or {}).get("method") or "", "%.3f" % float((row or {}).get("seconds") or 0),
            h.get("normalization") or "", str(h.get("projection_steps", "")), str(h.get("terminal_dimension", "")),
            str(h.get("terminal_lattice_points", "")), str(h.get("terminal_walls", "")), h.get("terminal_method") or "",
            str((h.get("run_statistics") or {}).get("search_states", "")), str(len(sat)) if h else "",
            str(sum(int(s.get("rounds") or 0) for s in sat)) if h else ""]


RECORD_HEADER = ["id", "decision", "qt_type", "qt_reason", "method", "seconds", "coordinates", "projections", "terminal_dimension",
                 "terminal_lattice_points", "terminal_hyperplanes", "terminal_method", "search_states", "sat_runs", "sat_rounds"]


# ---------------------------------------------------------------------------------------------------------------------
# writing a dimension

def gz_bytes(lines):
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=6, mtime=0) as g:
        for line in lines:
            g.write(line.encode())
    return buf.getvalue()


def kept_documents(folder):
    """the document lines that the folder already holds, by identifier"""
    kept = {}
    for t in TYPES:
        for f in sorted((folder / t).glob("shard-*.jsonl.gz")):
            with gzip.open(f, "rt") as fh:
                for line in fh:
                    line = line.rstrip("\n")
                    if line:
                        kept[json.loads(line)["_id"]] = (t, line)
    return kept


def write_dimension(d, lines_by_type, out, summary_extra):
    """shards, INDEX, SUMMARY, SHA256SUMS of one dimension; lines_by_type[type] = {id: line}"""
    folder = out / ("dim%d" % d)
    sums, index, shards, raw, gzb = [], ["id\tshard\tline\n"], collections.OrderedDict(), 0, 0
    by_reason = collections.Counter()
    for t in TYPES:
        old = sorted((folder / t).glob("shard-*.jsonl.gz"))
        ids = sorted(lines_by_type.get(t, {}))
        chunks = [ids[k:k + SHARD_SIZE] for k in range(0, len(ids), SHARD_SIZE)]
        if chunks:
            (folder / t).mkdir(parents=True, exist_ok=True)
            shards[t] = len(chunks)
        for n, chunk in enumerate(chunks):
            name = "%s/shard-%04d.jsonl.gz" % (t, n)
            lines = [lines_by_type[t][i] + "\n" for i in chunk]
            data = gz_bytes(lines)
            target = folder / name
            if target.exists() and gzip.decompress(target.read_bytes()) == "".join(lines).encode():
                data = target.read_bytes()        # the same documents: the file stays as it is, byte for byte
            else:
                target.write_bytes(data)
            sums.append("%s  %s\n" % (hashlib.sha256(data).hexdigest(), name))
            raw += sum(len(x.encode()) for x in lines)
            gzb += len(data)
            for k, i in enumerate(chunk):
                index.append("%s\t%s\t%d\n" % (i, name, k))
            for line in lines:
                by_reason[json.loads(line)["QT_REASON"]] += 1
        if len(old) > len(chunks):            # never the case when documents are only added
            raise SystemExit("%s would no longer be used; move it away and run again" % old[len(chunks)])
    (folder / "INDEX.tsv.gz").write_bytes(gz_bytes(index))
    (folder / "SHA256SUMS").write_text("".join(sums))
    s = collections.OrderedDict()
    s["format"] = "minimal 1.0"
    s["dimension"] = d
    s["documents"] = sum(len(v) for v in lines_by_type.values())
    s["shard_size"] = SHARD_SIZE
    s["shards"] = shards
    s["by_qt_type"] = {t: len(lines_by_type[t]) for t in sorted(lines_by_type) if lines_by_type[t]}
    s["by_qt_reason"] = dict(sorted(by_reason.items()))
    s["bytes"] = {"gzipped": gzb, "uncompressed": raw}
    s.update(summary_extra)
    s["created"] = time.strftime("%Y-%m-%d")
    (folder / "SUMMARY.json").write_text(json.dumps(s, indent=1) + "\n")
    return s


def collect(d, run, out, records, keep=True, budget=None, cache=None):
    run_dir = run / ("dim%d" % d)
    rows = journal_rows(run_dir)
    kept = kept_documents(out / ("dim%d" % d)) if keep else {}
    singles = {p.name.split(".proof.json")[0] for sub in (run_dir / "singles", run_dir)
               for p in sub.glob("F.*.proof.json*") if ".hpps." not in p.name} if run_dir.is_dir() else set()
    dirs = certificate_dirs(run_dir)
    lines = {t: {} for t in TYPES}
    for ident, (t, line) in kept.items():
        lines[t][ident] = line

    def convert(ident):
        """(identifier, the document as a line or None, an error message or None)"""
        row = rows.get(ident)
        if not (ident in singles or (row or {}).get("decision") == "proved_yes"):
            return ident, None, None
        path = certificate_file(run_dir, dirs, ident, row)
        if path is None:
            return ident, None, "the certificate file is not there"
        try:
            return ident, J(document(ident, d, path)), None
        except Exception as e:                # reported; the polytope then counts as open
            return ident, None, "%s: %s" % (type(e).__name__, e)

    # the converted documents; with --cache they are kept between calls, so that a large dimension can be done in
    # several calls with a time --budget each (reading 70,000 small files from a slow disk takes a while)
    done = {}
    cache_file = Path(cache) / ("collect-dim%d.jsonl" % d) if cache else None
    if cache_file is not None and cache_file.exists():
        for line in cache_file.read_text().splitlines():
            try:
                ident, doc_line, err = json.loads(line)
            except ValueError:
                continue
            done[ident] = (doc_line, err)
    todo = [i for i in sorted(set(rows) | singles) if i not in done]
    t0 = time.time()
    if todo:
        if cache_file is not None:
            cache_file.parent.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(max_workers=16) as pool:
            for k in range(0, len(todo), 400):
                results = list(pool.map(convert, todo[k:k + 400]))
                for ident, doc_line, err in results:
                    done[ident] = (doc_line, err)
                if cache_file is not None:
                    with cache_file.open("a") as f:
                        f.write("".join(json.dumps(r) + "\n" for r in results))
                if budget is not None and time.time() - t0 > budget and k + 400 < len(todo):
                    return {"dimension": d, "converted_so_far": len(done), "polytopes_in_the_run": len(set(rows) | singles),
                            "unfinished": True}
    table, failed, open_ids = [], [], []
    for ident in sorted(set(rows) | singles):
        doc_line, err = done[ident]
        if err:
            failed.append((ident, err))
        doc = json.loads(doc_line) if doc_line else None
        table.append(record(ident, rows.get(ident), doc))
        if doc is None:
            if ident not in kept:
                open_ids.append(ident)
        elif ident not in kept:               # a document already there is never changed
            lines[doc["QT_TYPE"]][ident] = doc_line
    extra = collections.OrderedDict()
    extra["source"] = ("the smooth reflexive polytopes of dimension %d of polyDB (Polytopes.Lattice.SmoothReflexive), "
                       "which are Paffenholz's lists (https://polymake.org/polytopes/paffenholz/www/fano.html)" % d)
    old_beyond = sorted(set(kept) & set(BEYOND_HPPS.get(d, ())))
    extra["made_from"] = ("a run of discovery/discover.jl on the whole dimension by discovery/collect.py"
                          + ("; the documents of %d polytopes of BEYOND_HPPS.tsv are older than the run and were kept"
                             % len(old_beyond) if old_beyond else ""))
    if d in BEYOND_HPPS:
        extra["beyond_hpps"] = sorted(BEYOND_HPPS[d])
    summary = write_dimension(d, lines, out, extra)
    folder = out / ("dim%d" % d)
    if d in BEYOND_HPPS:
        all_lines = {i: (t, l) for t in TYPES for i, l in lines[t].items()}
        with (folder / "BEYOND_HPPS.tsv").open("w") as f:
            f.write("id\tqt_type\tqt_reason\tnote\n")
            for ident in sorted(BEYOND_HPPS[d]):
                if ident not in all_lines:            # left open by the run, and no older document in --out
                    print("%s, outside the theorem of HPPS, was left open by the run: no document" % ident,
                          file=sys.stderr)
                    f.write("%s\tnone\tno document: left open by the run\t%s\n" % (ident, BEYOND_HPPS[d][ident]))
                    continue
                doc = json.loads(all_lines[ident][1])
                f.write("%s\t%s\t%s\t%s\n" % (ident, doc["QT_TYPE"], doc["QT_REASON"], BEYOND_HPPS[d][ident]))
    rec = records / ("dim%d" % d)
    rec.mkdir(parents=True, exist_ok=True)
    (rec / "discover.tsv.gz").write_bytes(gz_bytes(["\t".join(RECORD_HEADER) + "\n"] + ["\t".join(r) + "\n" for r in table]))
    info = {"dimension": d, "documents": summary["documents"], "polytopes_of_the_dimension": POLYTOPES.get(d),
            "by_qt_type": summary["by_qt_type"],
            "polytopes_in_the_run": len(table), "documents_already_there": len(kept),
            "without_a_document": open_ids, "certificates_that_could_not_be_converted": failed}
    return info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="the run directory of discovery/discover_dimensions.sh")
    ap.add_argument("--dims", type=int, nargs="+", required=True)
    ap.add_argument("--out", default=str(ROOT / "certificates"))
    ap.add_argument("--records", default=str(ROOT / "discovery" / "runs"))
    ap.add_argument("--no-keep", action="store_true", help="do not keep the documents that --out already holds")
    ap.add_argument("--cache", default=None, help="a directory where converted documents are kept between calls")
    ap.add_argument("--budget", type=float, default=None,
                    help="with --cache: stop converting after this many seconds (exit status 3); call again to continue")
    a = ap.parse_args(argv)
    status = 0
    for d in a.dims:
        info = collect(d, Path(a.run), Path(a.out), Path(a.records), keep=not a.no_keep, budget=a.budget, cache=a.cache)
        if info.get("unfinished"):
            print(json.dumps(info))
            return 3
        open_ids, failed = info.pop("without_a_document"), info.pop("certificates_that_could_not_be_converted")
        print(json.dumps(info))
        if info["documents"] != info["polytopes_of_the_dimension"]:
            status = 1
            print("  dimension %d: %d documents for %d polytopes" % (d, info["documents"], info["polytopes_of_the_dimension"]))
        if open_ids:
            status = 1
            print("  dimension %d: %d polytopes of the run without a document: %s%s"
                  % (d, len(open_ids), " ".join(open_ids[:12]), " ..." if len(open_ids) > 12 else ""))
        for ident, message in failed[:20]:
            status = 1
            print("  %s: %s" % (ident, message))
    return status


if __name__ == "__main__":
    sys.exit(main())
