#!/usr/bin/env python3
"""Tests of the certificate verifier: every document of dimensions 6 and 7 passes, and altered documents fail.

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


def expect(doc, ok, label):
    r = verify_document(doc)
    status = "ok" if r["passed"] == ok else "WRONG"
    print("%-5s %-44s %s" % (status, label, r["message"][:90]))
    return r["passed"] == ok


def main():
    good = True
    for d, t in [(6, "exceptional"), (7, "structural"), (7, "projection")]:
        for doc in docs(d, t):
            good &= expect(doc, True, "%s (%s)" % (doc["_id"], t))
    s = next(doc for doc in docs(7, "structural") if doc["STRUCTURAL"][0]["METHOD"] == "unit_chimney")
    x = copy.deepcopy(s); x["STRUCTURAL"][0]["COORDINATE"] = 2
    good &= expect(x, False, "chimney on a wrong coordinate")
    x = copy.deepcopy(s); x["STRUCTURAL"] = x["STRUCTURAL"][1:]
    good &= expect(x, False, "chimney step removed")
    x = copy.deepcopy(s); x["FACETS"][0][0] = 2
    good &= expect(x, False, "a facet constant changed")
    p = next(docs(7, "projection"))
    x = copy.deepcopy(p); x["PROJECTION"]["HEIGHTS"][7] += 1000
    good &= expect(x, False, "one terminal height changed")
    x = copy.deepcopy(p); x["PROJECTION"]["SEQUENCE"] = x["PROJECTION"]["SEQUENCE"][:-1]
    good &= expect(x, False, "one projection step removed")
    x = copy.deepcopy(p); x["PROJECTION"]["NORMALIZED_VOLUME"] += 1
    good &= expect(x, False, "NORMALIZED_VOLUME changed")
    e = next(docs(6, "exceptional"))
    x = copy.deepcopy(e); x["DIRECT"]["HEIGHTS"] = [0] * len(x["DIRECT"]["HEIGHTS"])
    good &= expect(x, False, "all heights zero (ties)")
    x = copy.deepcopy(e); h = x["DIRECT"]["HEIGHTS"]; h[0], h[1] = h[1], h[0]
    good &= expect(x, False, "two heights exchanged")
    print("ALL TESTS PASSED" if good else "SOME TESTS FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
