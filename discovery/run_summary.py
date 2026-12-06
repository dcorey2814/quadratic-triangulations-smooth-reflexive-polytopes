#!/usr/bin/env python3
"""Write the record of a run of the discovery on whole dimensions: discovery/runs/dim<d>/README.md.

    python3 discovery/run_summary.py --dims 1 2 3 4 5 6 7 --run RUN --terminals runs/terminals

The record of dimension d has two parts, each made from the files of a run:

  * the pipeline (Julia; discovery/discover_dimensions.sh RUN ..., then discovery/collect.py --run RUN ...):
    discovery/runs/dim<d>/discover.tsv.gz, one line per polytope, written by collect.py; with --run, the versions of
    Julia, OSCAR and Polymake.jl and the number of processes are read from RUN/dim<d>/;
  * the terminal searches (Python; discovery/rerun_terminals.py --dims d ... --out DIR): the lines of DIR/results.jsonl
    for the dimension are copied to discovery/runs/dim<d>/terminals.jsonl.gz, sorted by identifier.

README.md gives the counts by construction, the sizes of the last polytopes, the number of moves of the height
searches and the running times; summary.json holds the same numbers.  A part whose files are not there is left out.
Needs what discovery/rerun_terminals.py needs (NumPy), whose summary it uses.

A dimension without discover.tsv.gz (dimensions 8 and 9, whose certificates were not made by one run) gets the
counts of certificates/dim<d>/SUMMARY.json in place of the first part.  When the terminal searches were run on a
part of the projection certificates, --selection says on which, --terminals-options gives the options of the run
and --terminals-note a remark for the record.  A table NAME.tsv in the folder whose first lines, starting with
'#', are a title and a description becomes a section of README.md (discovery/runs/dim9/original_searches.tsv):

    python3 discovery/run_summary.py --dims 8 --terminals runs/dim8/height_search --date 2026-12-04 \
        --selection "the 818 projection certificates that hold a height search" --terminals-options "--jobs 8 --seconds 300"
"""
from __future__ import annotations

import argparse
import collections
import gzip
import io
import json
import math
import re
import statistics
import sys
import textwrap
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rerun_terminals as RT  # noqa: E402   (summarize, the method labels)

POLYTOPES = {1: 1, 2: 5, 3: 18, 4: 124, 5: 866, 6: 7622, 7: 72256, 8: 749892, 9: 8229721}


def gz_text(text):
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=6, mtime=0) as g:
        g.write(text.encode())
    return buf.getvalue()


def num(x, digits=1):
    if x is None:
        return "-"
    if isinstance(x, float) and not x.is_integer():
        return ("{:,.%df}" % digits).format(x)
    return "{:,}".format(int(x))


def dist(values):
    v = sorted(values)
    if not v:
        return None
    return {"min": v[0], "median": statistics.median(v), "p90": v[min(len(v) - 1, int(0.9 * len(v)))], "max": v[-1],
            "total": math.fsum(v) if any(isinstance(x, float) for x in v) else sum(v)}


def sec(x, digits=3):
    return "-" if x is None else "<0.001" if 0 <= x < 0.0005 else ("%." + str(digits) + "f") % x


def seconds_cells(d):
    return "| - | - | - | - |" if d is None else "| %s | %s | %s | %s |" % (
        sec(d["median"]), sec(d["p90"]), sec(d["max"], 1), num(round(d["total"])))


def pipeline_part(d, folder, run):
    """the summary of discover.tsv.gz (and of the journals' own summaries), and its lines of markdown"""
    path = folder / "discover.tsv.gz"
    if not path.exists():
        return None, []
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
    S = collections.OrderedDict()
    S["polytopes"] = len(rows)
    S["proved"] = sum(1 for r in rows if r["qt_type"])
    S["left_open"] = sorted(r["id"] for r in rows if not r["qt_type"])
    S["seconds_total"] = round(math.fsum(float(r["seconds"]) for r in rows), 1)
    versions = {}
    if run is not None:
        for p in sorted((run / ("dim%d" % d)).glob("journal-*.jsonl.summary.json")):
            j = json.loads(p.read_text())
            for k in ("julia_version", "oscar_version", "polymake_jl_version"):
                versions[k] = j.get(k)
            versions["processes"] = versions.get("processes", 0) + 1
    S.update(versions)
    structural = [r for r in rows if r["qt_type"] == "structural"]
    projection = [r for r in rows if r["qt_type"] == "projection"]
    S["structural"] = collections.OrderedDict()
    for reason, n in collections.Counter(r["qt_reason"] for r in structural).most_common():
        S["structural"][reason] = {"polytopes": n, "seconds": dist([float(r["seconds"]) for r in structural if r["qt_reason"] == reason])}
    S["projection"] = collections.OrderedDict()
    for k in sorted({r["terminal_dimension"] for r in projection}, key=lambda x: int(x or 0)):
        rk = [r for r in projection if r["terminal_dimension"] == k]
        ints = lambda key: [int(r[key]) for r in rk if r[key] not in ("", "None")]
        S["projection"][k] = collections.OrderedDict([
            ("polytopes", len(rk)),
            ("coordinates", dict(collections.Counter(r["coordinates"] or "?" for r in rk).most_common())),
            ("projections", dist(ints("projections"))),
            ("lattice_points", dist(ints("terminal_lattice_points"))),
            ("hyperplanes", dist(ints("terminal_hyperplanes"))),
            ("search_states", dist(ints("search_states"))),
            ("terminal_found_by", dict(collections.Counter(r["terminal_method"] or "?" for r in rk).most_common())),
            ("seconds", dist([float(r["seconds"]) for r in rk])),
        ])
    L = ["## The pipeline", "",
         "`sh discovery/discover_dimensions.sh RUN JOBS %d`, then `python3 discovery/collect.py --run RUN --dims %d`: for every"
         % (d, d),
         "polytope the structural constructions of Section 2.1 in the order type A, product with a segment, product, unit",
         "chimney, simplex fiber, chimney in another direction; then the projection search of Section 2.2 with last polytopes",
         "of dimension at most 3 and at most 250 lattice points (`--caps main3`).", ""]
    if versions:
        ps = versions["processes"]
        L += ["Julia %s, OSCAR %s, Polymake.jl %s; %s." % (
            versions.get("julia_version"), versions.get("oscar_version"), versions.get("polymake_jl_version"),
            "one process" if ps == 1 else "%d processes side by side" % ps), ""]
    L += ["%s polytope%s, %s proved; %s s of search in all (the sum over the polytopes)."
          % (num(S["polytopes"]), "" if S["polytopes"] == 1 else "s", num(S["proved"]), num(round(S["seconds_total"]))), ""]
    if structural:
        L += ["| structural construction | polytopes | seconds: median | 90% | max | total |", "|---|---:|---:|---:|---:|---:|"]
        for reason, v in S["structural"].items():
            L.append("| %s | %s %s" % (reason, num(v["polytopes"]), seconds_cells(v["seconds"])))
        L.append("")
    if projection:
        L += ["| projection to dimension | polytopes | coordinates | projections | lattice points: median, max | hyperplanes: median, max "
              "| states searched: median, max | seconds: median | 90% | max | total |",
              "|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|"]
        for k, v in S["projection"].items():
            pr, lp, hy, st = v["projections"], v["lattice_points"], v["hyperplanes"], v["search_states"]
            L.append("| %s | %s | %s | %s | %s | %s | %s %s" % (
                k, num(v["polytopes"]), ", ".join("%s %s" % (a.replace("_", " "), num(b)) for a, b in v["coordinates"].items()),
                "-" if pr is None else ("%s" % num(pr["min"]) if pr["min"] == pr["max"] else "%s-%s" % (num(pr["min"]), num(pr["max"]))),
                "-" if lp is None else "%s, %s" % (num(lp["median"]), num(lp["max"])),
                "-" if hy is None else "%s, %s" % (num(hy["median"]), num(hy["max"])),
                "-" if st is None else "%s, %s" % (num(st["median"]), num(st["max"])),
                seconds_cells(v["seconds"])))
        L.append("")
        found = collections.Counter()
        for v in S["projection"].values():
            found.update(v["terminal_found_by"])
        L += ["The quadratic triangulation of the last polytope was found in this run by: "
              + ", ".join("%s %s" % (METHOD_NAMES.get(a, a), num(b)) for a, b in found.most_common())
              + " (docs/DISCOVERY.md, section 2).", ""]
    if S["left_open"]:
        beyond = {}
        f = ROOT / "certificates" / ("dim%d" % d) / "BEYOND_HPPS.tsv"
        if f.exists():
            for line in f.read_text().splitlines()[1:]:
                c = line.split("\t")
                beyond[c[0]] = ", ".join(x for x in (c[3] if len(c) > 3 else "", c[2]) if x)
        L += textwrap.wrap("Not proved with these caps: " + ", ".join(
            "`%s`" % i + (" (%s)" % beyond[i] if i in beyond else "")
            for i in S["left_open"][:40]) + (" ..." if len(S["left_open"]) > 40 else "") + "."
            + ("  In brackets: the certificate in the document of the polytope, which is the one described in the paper "
               "(`certificates/dim%d/BEYOND_HPPS.tsv`)." % d if any(i in beyond for i in S["left_open"][:40]) else ""),
            116, break_on_hyphens=False) + [""]
    return S, L


METHOD_NAMES = {"dlfmr_carrier_sat": "the Boolean search", "deterministic_height_recipe": "a height function of the form (3.4)",
                "oscar_regular_triangulation": "one regular triangulation (OSCAR)", "integral_interval": "a lattice interval",
                "qtn_height_search": "the height search"}


def certificates_part(d):
    """for a dimension without the table of a run: the counts of certificates/dim<d>/SUMMARY.json, and markdown"""
    f = ROOT / "certificates" / ("dim%d" % d) / "SUMMARY.json"
    if not f.exists():
        return None, []
    summary = json.loads(f.read_text())
    reasons = summary["by_qt_reason"]
    is_projection = lambda r: r.startswith("projection to dimension")
    structural = sorted(((r, n) for r, n in reasons.items() if not is_projection(r) and r != "direct certificate"),
                        key=lambda x: -x[1])
    projection = sorted(((r, n) for r, n in reasons.items() if is_projection(r)), key=lambda x: int(x[0].split()[-1]))
    S = collections.OrderedDict([("documents", summary["documents"]), ("by_qt_type", summary["by_qt_type"]),
                                 ("by_qt_reason", collections.OrderedDict(structural + projection + [
                                     (r, n) for r, n in reasons.items() if r == "direct certificate"]))])
    L = ["## The pipeline", ""] + textwrap.wrap(
        "The certificates of this dimension were not made by one run of `discovery/discover_dimensions.sh`: they come "
        "from the stages that docs/DISCOVERY.md describes in its sections 1 to 4, with the counts and the times of each "
        "stage, and with the methods of its section 8 (Table 2 of the paper).  No table of a run, one line per polytope, is kept "
        "here; the construction of every polytope is in its document.  Section 7 there says how to run the pipeline "
        "on the whole dimension again and what that costs.  The counts below are those of `certificates/dim%d`." % d,
        116) + ["", "| certificate | polytopes |", "|---|---:|"]
    L += ["| %s | %s |" % (r, num(n)) for r, n in S["by_qt_reason"].items()]
    L += ["| all | %s |" % num(S["documents"]), ""]
    return S, L


def terminals_part(d, folder, terminals, machine=None, selection=None, options=None, note=None):
    lines = []
    if terminals is not None and (terminals / "results.jsonl").exists():
        for l in (terminals / "results.jsonl").read_text().splitlines():
            if l.strip():
                r = json.loads(l)
                if (r.get("dim") or int(r["id"].split(".")[1][0])) == d:
                    lines.append(r)
        if lines:
            lines.sort(key=lambda r: r["id"])
            (folder / "terminals.jsonl.gz").write_bytes(gz_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in lines)))
    elif (folder / "terminals.jsonl.gz").exists():
        lines = [json.loads(l) for l in gzip.open(folder / "terminals.jsonl.gz", "rt") if l.strip()]
    if not lines:
        return None, []
    S = RT.summarize(lines)[str(d)]
    if selection:
        S["selection"] = selection
    command = "python3 discovery/rerun_terminals.py --dims %d%s --out DIR%s" % (
        d, " --ids-file IDS" if selection else "", " " + options if options else "")
    L = ["## The searches on the last polytopes", ""] + textwrap.wrap(
        "`%s`: for %s the recorded projections are replayed; then the default starting height of Lemma 3.7, and when "
        "its minimum height graph is not a quadratic triangulation the height search (Algorithm 3.8) from it.  Every "
        "result is checked by Proposition 3.6." % (command, selection or "every projection certificate"),
        116, break_on_hyphens=False) + [
         "",
         "%s cases, %s settled; %s s in all, median %s s per case%s." % (
             num(S["cases"]), num(S["settled"]), num(round(S["seconds_total"])), sec(S["seconds_per_case"]["median"], 2),
             " (on %s)" % machine if machine else "")]
    if note:
        S["note"] = note
        L += [""] + textwrap.wrap(note, 116, break_on_hyphens=False)
    L += ["",
         "| dimension of the last polytope | cases | default starting height | height search | from a random height "
         "| lattice points: median, max | hyperplanes: median, max | cubic excess at the start: median, max "
         "| moves: median, max | one move |", "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k, v in S["by_terminal_dimension"].items():
        m, lp, hy, ex, mv = v["by_method"], v["lattice_points"], v["hyperplanes"], v["height_search_start_excess"], v["height_search_moves"]
        L.append("| %s | %s | %s | %s | %s | %s, %s | %s, %s | %s | %s | %s |" % (
            k, num(v["cases"]), num(m.get(RT.DEFAULT, 0)), num(m.get(RT.SEARCH, 0)), num(m.get(RT.RANDOM, 0)),
            num(lp["median"]), num(lp["max"]), num(hy["median"]), num(hy["max"]),
            "-" if ex is None else "%s, %s" % (num(ex["median"]), num(ex["max"])),
            "-" if mv is None else "%s, %s" % (num(mv["median"]), num(mv["max"])),
            num(v["height_search_single_move"]) if mv else "-"))
    L.append("")
    if S["not_settled"]:
        L += ["Not settled: " + ", ".join("`%s`" % i for i in S["not_settled"]) + ".", ""]
    return S, L


def extra_tables(folder):
    """Other tables kept in the folder: NAME.tsv whose first lines, starting with '#', are a title and a description
    (an empty '#' line ends a paragraph).  Returns their sections of markdown and (file name, title) pairs."""
    L, names = [], []
    for f in sorted(folder.glob("*.tsv")):
        lines = f.read_text().splitlines()
        comment = [l[1:].strip() for l in lines if l.startswith("#")]
        body = [l.split("\t") for l in lines if l and not l.startswith("#")]
        if not comment or len(body) < 2:
            continue
        L += ["## " + comment[0], ""]
        paragraph = []
        for l in comment[1:] + [""]:
            if l:
                paragraph.append(l)
            elif paragraph:
                L += textwrap.wrap(" ".join(paragraph), 116, break_on_hyphens=False) + [""]
                paragraph = []
        header, rows = body[0], body[1:]
        numeric = [all(re.fullmatch(r"\d*", r[k]) for r in rows) for k in range(len(header))]
        L += ["| " + " | ".join(header) + " |", "|" + "|".join("---:" if n else "---" for n in numeric) + "|"]
        for r in rows:
            L.append("| " + " | ".join(
                "-" if not c else num(int(c)) if numeric[k] else "`%s`" % c if k == 0 and c.startswith("F.") else c
                for k, c in enumerate(r)) + " |")
        L.append("")
        names.append((f.name, comment[0]))
    return L, names


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dims", type=int, nargs="+", required=True)
    ap.add_argument("--records", default=str(ROOT / "discovery" / "runs"))
    ap.add_argument("--run", default=None, help="the run directory of discovery/discover_dimensions.sh")
    ap.add_argument("--terminals", default=None, help="the output directory of discovery/rerun_terminals.py")
    ap.add_argument("--date", default=time.strftime("%Y-%m-%d"))
    ap.add_argument("--machine", default=None, help="a line about the machine, for the record")
    ap.add_argument("--terminals-machine", default=None,
                    help="the machine of the terminal searches, when it is not the machine of the pipeline")
    ap.add_argument("--selection", default=None,
                    help="the certificates the terminal searches were run on, when not all (rerun_terminals.py --ids-file)")
    ap.add_argument("--terminals-options", default=None, help="the other options of that run of rerun_terminals.py")
    ap.add_argument("--terminals-note", default=None, help="a remark on that run, for the record")
    a = ap.parse_args(argv)
    for d in a.dims:
        folder = Path(a.records) / ("dim%d" % d)
        folder.mkdir(parents=True, exist_ok=True)
        P, LP = pipeline_part(d, folder, Path(a.run) if a.run else None)
        T, LT = terminals_part(d, folder, Path(a.terminals) if a.terminals else None, a.terminals_machine,
                               a.selection, a.terminals_options, a.terminals_note)
        if P is None and T is None:
            print("dimension %d: nothing to summarize" % d)
            continue
        LX, extra = extra_tables(folder)
        C = None
        if P is None:                 # no table of a run: the counts of the certificates take the place of the pipeline
            C, LP = certificates_part(d)
            head = ["# Dimension %d: the certificates and a run of the searches on the last polytopes" % d, ""] + textwrap.wrap(
                "%s smooth reflexive polytopes.  The searches on the last polytopes below were run on %s%s; they are randomized, so "
                "another run can give other numbers of moves and other times."
                % (num(POLYTOPES[d]), a.date, " on " + (a.terminals_machine or a.machine)
                   if (a.terminals_machine or a.machine) else ""), 116) + [""]
        else:
            head = ["# Dimension %d: a run of the discovery" % d, ""] + textwrap.wrap(
                "%s smooth reflexive polytope%s.  Run of %s%s.  These are the numbers of one run: the searches are "
                "randomized or depend on timing, so another run gives other heights and slightly different counts and "
                "times." % (num(POLYTOPES[d]), "" if POLYTOPES[d] == 1 else "s", a.date,
                            " on " + a.machine if a.machine else ""), 116) + [""]
        files = ["## Files", "",
                 "| file | |", "|---|---|"]
        if P is not None:
            files.append("| `discover.tsv.gz` | the pipeline, one line per polytope: decision, construction, seconds, and for a projection "
                         "the coordinates, the number of projections, the last polytope and the states searched |")
        if T is not None:
            files.append("| `terminals.jsonl.gz` | the searches on the last polytopes, one line per projection certificate: method, cubic excess of the "
                         "default starting height%s, moves, seconds |" % (" (where it was recorded)" if C is not None else ""))
        files += ["| `%s` | the table of the section \"%s\" |" % (name, title) for name, title in extra]
        files += ["| `summary.json` | the numbers of the first sections |" if extra else
                  "| `summary.json` | the numbers of this page |", ""]
        (folder / "README.md").write_text("\n".join(head + LP + LT + LX + files))
        (folder / "summary.json").write_text(json.dumps(collections.OrderedDict(
            [("dimension", d), ("polytopes", POLYTOPES[d]), ("date", a.date), ("machine", a.machine),
             ("terminals_machine", a.terminals_machine if T is not None else None),
             ("pipeline", P)] + ([("certificates", C)] if C is not None else []) + [("terminal_searches", T)]),
            indent=1) + "\n")
        print("dimension %d -> %s" % (d, folder / "README.md"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
