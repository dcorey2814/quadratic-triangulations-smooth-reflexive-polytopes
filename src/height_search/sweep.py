#!/usr/bin/env python3
"""Sweep the cases of a case directory (CASES.csv, proofs/<case>.terminal.json, proofs/<case>.rut_certificate.json.gz): for every terminal, run the region-first search from the RUT heights (one worker per case,
`--jobs` cases at a time, smallest first), then check the best state from scratch (check.py) and, at score 0, write the
flag RUT certificate.  Results in results/<case>/; a summary table in results/SWEEP.tsv.

    python3 sweep.py --case-dir CASES --seconds 1800 --jobs 2 [--cases A,B,...] [--skip-done]
"""
import argparse, csv, gzip, hashlib, json, os, shutil, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent


def read_json(path):
    raw = Path(path).read_bytes(); return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def terminal_key(term):
    """cases with the same terminal point set and walls share a triangulation"""
    t = read_json(term)
    return hashlib.sha256(json.dumps({"points": t["points"], "walls": t["walls"]}, sort_keys=True).encode()).hexdigest()[:16]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case-dir", required=True); ap.add_argument("--results", default=str(HERE / "results"))
    ap.add_argument("--seconds", type=float, default=1800); ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--cases", default=None); ap.add_argument("--skip-done", action="store_true")
    ap.add_argument("--stall-region", type=float, default=120); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--extra", default="", help="extra search.py arguments")
    ap.add_argument("--repair-weight", type=int, default=10)
    args = ap.parse_args()
    proofs = Path(args.case_dir) / "proofs"; res = Path(args.results); res.mkdir(exist_ok=True)
    rows = list(csv.DictReader(open(Path(args.case_dir) / "CASES.csv")))
    rows.sort(key=lambda r: int(r["lattice_points"]))
    if args.cases: want = set(args.cases.split(",")); rows = [r for r in rows if r["case"] in want]
    summary = {}
    sfile = res / "SWEEP.tsv"
    if sfile.exists():
        for line in sfile.read_text().splitlines()[1:]:
            f = line.split("\t"); summary[f[0]] = f
    def write_summary():
        with open(sfile, "w") as f:
            f.write("case\tdim\tpoints\twalls\tstart\tbest\tseconds\tstatus\tcertificate\n")
            for r in rows:
                if r["case"] in summary: f.write("\t".join(map(str, summary[r["case"]])) + "\n")
    running = []
    queue = list(rows)
    keys = {r["case"]: terminal_key(proofs / (r["case"] + ".terminal.json")) for r in rows}
    done_keys = {}
    def finish(r, proc, t0):
        case = r["case"]; out = res / case
        best = None; bestp = None
        for p in out.glob("run/BEST_SCORE*.candidate.json.gz"):
            s = int(p.name.split("BEST_SCORE")[1].split("_")[0])
            if best is None or s < best: best = s; bestp = p
        status = "no_state"; cert = ""
        if bestp is not None:
            shutil.copy2(bestp, out / f"{case}.best_SCORE{best:04d}.candidate.json.gz")
            cmd = [sys.executable, str(HERE / "check.py"), "--problem", str(proofs / (case + ".terminal.json")), "--input", str(out / f"{case}.best_SCORE{best:04d}.candidate.json.gz"), "--output", str(out / "check.json")]
            if best == 0: cmd += ["--certificate", str(out / f"{case}.rut_certificate.json.gz")]
            with open(out / "check.log", "w") as lf: rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
            try: rep = read_json(out / "check.json"); status = rep["status"].split(": ")[-1]; cert = rep.get("certificate_sha256", "")
            except Exception: status = f"check_failed_rc{rc}"
            if best == 0 and status == "YES": done_keys[keys[case]] = case
        start = ""
        try: start = str(read_json(out / "run/events.jsonl".replace("events.jsonl", "SUMMARY.json")).get("best", ""))
        except Exception: pass
        try:
            first = json.loads((out / "run/events.jsonl").read_text().splitlines()[0]); start = first.get("score", "")
        except Exception: pass
        summary[case] = [case, r["terminal_dimension"], r["lattice_points"], r["required_walls"], start, best if best is not None else "", round(time.time() - t0), status, cert]
        write_summary()
        print(f"{time.strftime('%H:%M:%S')} done {case}: start {start} best {best} {status} ({round(time.time() - t0)} s)", flush=True)
    while queue or running:
        while queue and len(running) < args.jobs:
            r = queue.pop(0); case = r["case"]; out = res / case
            if args.skip_done and case in summary and summary[case][7] == "YES": continue
            # same terminal already solved: reuse
            if keys[case] in done_keys:
                src = res / done_keys[keys[case]]
                out.mkdir(exist_ok=True)
                for p in src.glob("*.rut_certificate.json.gz"):
                    cert = read_json(p); cert["polydb_id"] = case; cert["terminal_file"] = case + ".terminal.json"
                    cert["terminal_sha256"] = hashlib.sha256((proofs / (case + ".terminal.json")).read_bytes()).hexdigest()
                    cert["reused_from"] = done_keys[keys[case]]
                    (out / f"{case}.rut_certificate.json.gz").write_bytes(gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0))
                summary[case] = [case, r["terminal_dimension"], r["lattice_points"], r["required_walls"], "", 0, 0, "YES(same terminal as %s)" % done_keys[keys[case]], ""]
                write_summary(); print(f"{case}: same terminal as {done_keys[keys[case]]}, certificate reused", flush=True); continue
            if out.exists():
                keep = out.with_name(case + "_pass" + str(len(list(res.glob(case + "_pass*"))) + 1))
                shutil.move(str(out), str(keep))
            out.mkdir(parents=True)
            # anchor: the best state of an earlier pass when there is one, else the RUT heights
            anchor = proofs / (case + ".rut_certificate.json.gz"); abest = None
            for p in res.glob(case + "_pass*/run/BEST_SCORE*.candidate.json.gz"):
                sc = int(p.name.split("BEST_SCORE")[1].split("_")[0])
                if abest is None or sc < abest: abest = sc; anchor = p
            if abest is not None: print(f"{case}: anchor = earlier best {abest} ({anchor})", flush=True)
            cmd = [sys.executable, str(HERE / "search.py"), "--problem", str(proofs / (case + ".terminal.json")), "--anchor", str(anchor),
                   "--output", str(out / "run"), "--seconds", str(args.seconds), "--seed", str(args.seed), "--formal-every", "0",
                   "--then-repair", "--auto-regions", "--stall-region", str(args.stall_region), "--repair-weight", str(args.repair_weight), "--checkpoint-seconds", "300"] + (args.extra.split() if args.extra else [])
            lf = open(out / "search.log", "w")
            proc = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT)
            running.append((r, proc, time.time(), lf))
            print(f"{time.strftime('%H:%M:%S')} started {case} ({r['lattice_points']} points, dim {r['terminal_dimension']}, {r['required_walls']} walls)", flush=True)
        time.sleep(5)
        for item in list(running):
            r, proc, t0, lf = item
            # early stop: score 0 reached -> the worker exits by itself (best == 0 ends the loop)
            if proc.poll() is not None:
                lf.close(); running.remove(item); finish(r, proc, t0)
    print("sweep finished", flush=True)


if __name__ == "__main__":
    main()
