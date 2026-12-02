#!/usr/bin/env python3
"""Finalize the certificates of the solved cases: compact the heights (LP, gap >= 2), re-check from scratch, write the
final flag RUT certificate `results/<case>/<case>.rut_certificate.json.gz` (which src/projection/Convert.jl turns into a
projection certificate of the package).

    python3 finalize.py --case-dir CASES [--cases A,B] [--results DIR]
"""
import argparse, gzip, json, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent


def read_json(path):
    raw = Path(path).read_bytes(); return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case-dir", required=True); ap.add_argument("--results", default=str(HERE / "results")); ap.add_argument("--cases", default=None)
    ap.add_argument("--gap", type=int, default=2)
    args = ap.parse_args()
    proofs = Path(args.case_dir) / "proofs"; res = Path(args.results)
    cases = args.cases.split(",") if args.cases else sorted(p.name for p in res.iterdir() if p.is_dir() and (p / "check.json").exists())
    table = []
    for case in cases:
        out = res / case; t0 = time.time()
        best = sorted(out.glob(f"{case}.best_SCORE0000.candidate.json.gz"))
        if not best: print(f"{case}: no score-0 state", flush=True); continue
        small = out / f"{case}.compact.candidate.json.gz"
        log = open(out / "finalize.log", "w")
        rc = subprocess.run([sys.executable, str(HERE / "compact.py"), "--problem", str(proofs / (case + ".terminal.json")), "--input", str(best[0]), "--output", str(small), "--gap", str(args.gap)], stdout=log, stderr=subprocess.STDOUT).returncode
        src = small if rc == 0 and small.exists() else best[0]
        cert = out / f"{case}.rut_certificate.json.gz"
        rc2 = subprocess.run([sys.executable, str(HERE / "check.py"), "--problem", str(proofs / (case + ".terminal.json")), "--input", str(src), "--output", str(out / "check_final.json"), "--certificate", str(cert)], stdout=log, stderr=subprocess.STDOUT).returncode
        chk = read_json(out / "check_final.json") if (out / "check_final.json").exists() else {}
        row = {"case": case, "compact_ok": rc == 0, "max_abs_height": chk.get("degree_two", {}).get("max_abs_height"), "min_gap": chk.get("degree_two", {}).get("min_gap"),
               "check": chk.get("status", "").split(": ")[-1], "simplices": chk.get("simplices", {}).get("unimodular_volume"), "certificate_ok": rc2 == 0,
               "certificate_sha256": chk.get("certificate_sha256"), "seconds": round(time.time() - t0)}
        table.append(row); print(json.dumps(row), flush=True)
    with open(res / "FINAL.tsv", "w") as f:
        keys = ["case", "compact_ok", "max_abs_height", "min_gap", "check", "simplices", "certificate_ok", "certificate_sha256", "seconds"]
        f.write("\t".join(keys) + "\n")
        for r in table: f.write("\t".join(str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
