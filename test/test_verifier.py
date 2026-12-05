#!/usr/bin/env python3
"""Tests of the certificate verifier: every document of dimensions 1 to 5 passes, and so do the documents of the
polytopes of dimensions 6 and 7 outside the theorem of Haase-Paffenholz-Piechnik-Santos (certificates/dim<d>/
BEYOND_HPPS.tsv); altered documents fail.

    python3 test/test_verifier.py
"""
import copy
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from certificate_verifier import verify_document  # noqa: E402

CERTS = ROOT / "certificates"


def docs(d, t):
    for f in sorted((CERTS / ("dim%d" % d) / t).glob("shard-*.jsonl.gz")):
        for line in gzip.open(f, "rt"):
            yield json.loads(line)


def expect(doc, ok, label, quiet=False):
    r = verify_document(doc)
    status = "ok" if r["passed"] == ok else "WRONG"
    if not quiet or r["passed"] != ok:
        print("%-5s %-44s %s" % (status, label, r["message"][:90]))
    return r["passed"] == ok


def beyond_hpps(d):
    """the identifiers listed in certificates/dim<d>/BEYOND_HPPS.tsv, or None when the file is not there"""
    f = CERTS / ("dim%d" % d) / "BEYOND_HPPS.tsv"
    return {line.split("\t")[0] for line in f.read_text().splitlines()[1:]} if f.exists() else None


def main():
    good = True
    for d in (1, 2, 3, 4, 5):
        n = 0
        for t in ("structural", "projection", "exceptional"):
            for doc in docs(d, t):
                good &= expect(doc, True, "%s (%s)" % (doc["_id"], t), quiet=True)
                n += 1
        print("%-5s dimension %d: %d documents" % ("ok" if good else "WRONG", d, n))
    for d in (6, 7):
        only = beyond_hpps(d)
        for t in ("exceptional", "structural", "projection"):
            for doc in docs(d, t):
                if only is None or doc["_id"] in only:
                    good &= expect(doc, True, "%s (%s)" % (doc["_id"], t))
    # altered documents: fixed ones, since whether an alteration must fail depends on the document (heights with a
    # large slack in (3.3) induce the same quadratic triangulation after one of them is changed by 1000)
    s = next(doc for doc in docs(7, "structural") if doc["_id"] == "F.7D.010869")       # a unit chimney over R
    x = copy.deepcopy(s); x["STRUCTURAL"][0]["COORDINATE"] = 2
    good &= expect(x, False, "chimney on a wrong coordinate")
    x = copy.deepcopy(s); x["STRUCTURAL"] = x["STRUCTURAL"][1:]
    good &= expect(x, False, "chimney step removed")
    x = copy.deepcopy(s); x["FACETS"][0][0] = 2
    good &= expect(x, False, "a facet constant changed")
    p = next(doc for doc in docs(7, "projection") if doc["_id"] == "F.7D.004065")       # projection to dimension 3
    x = copy.deepcopy(p); x["PROJECTION"]["HEIGHTS"][7] += 1000
    good &= expect(x, False, "one terminal height changed")
    x = copy.deepcopy(p); x["PROJECTION"]["SEQUENCE"] = x["PROJECTION"]["SEQUENCE"][:-1]
    good &= expect(x, False, "one projection step removed")
    x = copy.deepcopy(p); x["PROJECTION"]["NORMALIZED_VOLUME"] += 1
    good &= expect(x, False, "NORMALIZED_VOLUME changed")
    x = copy.deepcopy(p); x["PROJECTION"]["HEIGHTS"] = [0] * len(x["PROJECTION"]["HEIGHTS"])
    good &= expect(x, False, "all terminal heights zero (ties)")
    e = next(docs(6, "exceptional"))
    x = copy.deepcopy(e); x["DIRECT"]["HEIGHTS"] = [0] * len(x["DIRECT"]["HEIGHTS"])
    good &= expect(x, False, "all heights zero (ties)")
    x = copy.deepcopy(e); h = x["DIRECT"]["HEIGHTS"]; h[0], h[1] = h[1], h[0]
    good &= expect(x, False, "two heights exchanged")
    print("ALL TESTS PASSED" if good else "SOME TESTS FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
