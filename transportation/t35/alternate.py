#!/usr/bin/env python3
"""Rays and Algorithm 3.11 in alternation, until the excess is zero and the certificate is checked.

The recipe found on T(3,5) from Berggren's triangulation (2026-11-20/22):
  phase R  rounds of W independent ray workers (src/height_search/search.py); the best of a round starts the next; with
           --recentre-below E the round's start is first recentred by the LP once the excess is at most E.
           The phase ends after --stall-rounds rounds without a better graph.
  phase P  Algorithm 3.11 (search_on_pairs pairs) from the current best, with a NEW auxiliary graph built from
           G_h (only at excess <= --pair-below); it ends when no proposal has a height, or at zero.
  R, P, R, P, ... until zero (then P's step Q6 = Proposition 3.6 certifies) or the time is over.

  $QT_PYTHON transportation/t35/alternate.py START.candidate.json.gz --out runs/t35_alt --hours 24 --workers 8
Resumable: run the same command again.
"""
import argparse, json, re, shutil, subprocess, sys, time
from pathlib import Path
import bench

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("start", nargs="?", help="a state to start from (omit with --from-berggren)"); ap.add_argument("--out", required=True)
    ap.add_argument("--from-berggren", action="store_true", help="start from Berggren's framing triangulation (recorded source priority, excess 11,949): "
                    "transportation/berggren.py, then an exact height realizing its edge graph (search_on_pairs realize)")
    ap.add_argument("--seed", type=int, default=1, help="changes the random seeds of all ray workers (for reproducibility runs)")
    ap.add_argument("--endgame-below", type=int, default=10, help="at or below this excess Algorithm 3.9 runs with the wide domains and retries that finished T(3,5)")
    ap.add_argument("--no-verify", action="store_true", help="skip check.py, the export and the Julia verification at zero excess"); ap.add_argument("--problem", default=None)
    ap.add_argument("--hours", type=float, default=24); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--round-minutes", type=float, default=20); ap.add_argument("--stall-rounds", type=int, default=2)
    ap.add_argument("--recentre-below", type=int, default=150, help="recentre the start of a ray round at or below this excess")
    ap.add_argument("--pair-below", type=int, default=100, help="Algorithm 3.11 is used at or below this excess")
    ap.add_argument("--pair-seconds", type=float, default=14400); ap.add_argument("--aux-seconds", type=float, default=2400)
    ap.add_argument("--recentre-seconds", type=float, default=900); ap.add_argument("--max-released", type=int, default=12000)
    ap.add_argument("--pair-first", action="store_true", help="begin with Algorithm 3.11 (when the rays have already stalled on the start state)")
    ap.add_argument("--max-idle-cycles", type=int, default=3, help="stop after this many R+P cycles without any gain")
    a = ap.parse_args()
    out = Path(a.out).resolve(); out.mkdir(parents=True, exist_ok=True)
    prob = Path(a.problem).resolve() if a.problem else out / "problem.json"
    if not prob.exists():
        subprocess.run([sys.executable, str(bench.ROOT / "transportation" / "t35" / "make_problem.py"), str(prob)], check=True)
    t0 = time.time(); left = lambda: a.hours * 3600 - (time.time() - t0)
    def log(m):
        line = time.strftime("%F %T ") + m; print(line, flush=True)
        with open(out / "LOG", "a") as f: f.write(line + "\n")
    statef = out / "STATE.json"
    if statef.exists():
        st = json.loads(statef.read_text()); log(f"resuming: excess {st['score']}, after phase {st['phase']}")
    else:
        if a.from_berggren:
            sd = out / "seed"; sd.mkdir(exist_ok=True); g = sd / "framing_seed.json.gz"; anc = sd / "anchor.candidate.json.gz"
            e2 = bench.env(); e2["PYTHONPATH"] = str(bench.ROOT / "src" / "search_on_pairs") + ":" + e2["PYTHONPATH"]
            with open(out / "seed.log", "ab") as lf:
                if not g.exists():
                    subprocess.run([sys.executable, str(bench.ROOT / "transportation" / "berggren.py"), "5", "--out", str(g)], env=e2, stdout=lf, stderr=subprocess.STDOUT, check=True)
                if not anc.exists():
                    subprocess.run([sys.executable, "-m", "search_on_pairs", "realize", str(prob), str(g), "--out", str(anc), "--seconds", "3600"], env=e2, stdout=lf, stderr=subprocess.STDOUT, check=True)
            a.start = str(anc); log(f"Berggren's triangulation: edge graph and realizing height written ({time.time() - t0:.0f} s)")
        if not a.start: raise SystemExit("give a start state or --from-berggren")
        st = dict(score=bench.file_score(a.start), path=str(Path(a.start).resolve()), phase=0, deps=None, idle=0, certified=False)
        log(f"start: excess {st['score']}; {a.workers} ray workers, rounds of {a.round_minutes} min; Algorithm 3.11 at or below {a.pair_below}")
    def save(): statef.write_text(json.dumps(st, indent=1))

    def rays_phase(n):
        gained = False; stall = 0; k = 0
        while stall < a.stall_rounds and st["score"] > 0 and left() > 300:
            k += 1; rd = out / f"phase{n:03d}_rays" / f"round{k}"; rd.mkdir(parents=True, exist_ok=True)
            anchor = st["path"]
            if st["score"] <= a.recentre_below:
                rc = rd / "recentred.candidate.json.gz"; t1 = time.time()
                with open(rd / "recentre.log", "ab") as lf:
                    try:
                        subprocess.run([sys.executable, "-m", "search_on_pairs", "recentre", str(prob), st["path"], "--out", str(rc), "--seconds", str(int(a.recentre_seconds))],
                                       cwd=str(rd), env=bench.env(), stdout=lf, stderr=subprocess.STDOUT, timeout=a.recentre_seconds + 300)
                    except subprocess.TimeoutExpired: pass
                if rc.exists(): anchor = str(rc)
                log(f"  R{n}.{k}: recentring {'ok' if rc.exists() else 'failed (raw height used)'}, {time.time() - t1:.0f} s")
            secs = int(min(a.round_minutes * 60, left() - 60))
            if secs < 60: break
            procs = []
            for w in range(a.workers):
                wd = rd / f"w{w:03d}"
                cmd = [sys.executable, "search.py", "--problem", str(prob), "--anchor", anchor, "--output", str(wd), "--seconds", str(secs),
                       "--seed", str(10000000 * a.seed + 100000 * n + 100 * k + w), "--label", f"w{w:03d}", "--formal-every", "0"]
                procs.append(subprocess.Popen(cmd, cwd=str(bench.QTN), env=bench.env(), stdout=open(rd / f"w{w:03d}.log", "ab"), stderr=subprocess.STDOUT))
            deadline = time.time() + secs + 120
            for p in procs:
                try: p.wait(max(1, deadline - time.time()))
                except subprocess.TimeoutExpired: p.kill()
            res = []; before = st["score"]
            for w in range(a.workers):
                b = bench.best_file(rd / f"w{w:03d}", "BEST_SCORE*.candidate.json.gz"); res.append(b[0] if b else None)
                if b and b[0] < st["score"]: st["score"] = b[0]; st["path"] = str(b[1])
            if st["score"] < before: gained = True; stall = 0
            else: stall += 1
            save(); log(f"  R{n}.{k}: workers {res} -> best {st['score']}  ({(time.time() - t0) / 3600:.2f} h)")
        return gained

    def pair_phase(n):
        pd = out / f"phase{n:03d}_pair"; before = st["score"]
        if pd.exists(): shutil.rmtree(pd, ignore_errors=True)
        secs = int(min(a.pair_seconds, left() - 60))
        if secs < 120: return False
        cmd = [sys.executable, "-m", "search_on_pairs", "pairs", str(prob), st["path"], "--out", str(pd), "--seconds", str(secs),
               "--aux-max-excess", "1000000", "--aux-seconds", str(int(a.aux_seconds)), "--recentre-seconds", str(int(a.recentre_seconds)),
               "--max-released", str(a.max_released), "--no-certify"]
        if st["score"] <= a.endgame_below:
            cmd[cmd.index("--aux-max-excess") + 1] = "-1"; cmd[cmd.index("--max-released") + 1] = "60000"
            cmd += ["--max-vars", "400000", "--max-triangles", "6000000", "--repair-retries", "300"]
        if st.get("deps") and Path(st["deps"]).exists(): cmd += ["--certificates", st["deps"]]
        with open(out / f"phase{n:03d}_pair.log", "ab") as lf:
            try: subprocess.run(cmd, cwd=str(out), env=bench.env(), stdout=lf, stderr=subprocess.STDOUT, timeout=secs + 1800)
            except subprocess.TimeoutExpired: log(f"  P{n}: stopped at the time limit")
        b = bench.best_file(pd, "STEP*_SCORE*.candidate.json.gz")
        if b and b[0] < st["score"]: st["score"] = b[0]; st["path"] = str(b[1])
        if (pd / "dependences.json").exists(): st["deps"] = str(pd / "dependences.json")
        status = None
        try: status = json.loads((pd / "SUMMARY.json").read_text()).get("status")
        except Exception: pass
        save(); log(f"  P{n}: Algorithm 3.11: {before} -> {st['score']}  ({status}; {(time.time() - t0) / 3600:.2f} h)")
        return st["score"] < before

    while left() > 600 and st["score"] > 0:
        n = st["phase"] + 1
        g1 = rays_phase(n) if st["score"] > 0 and not (a.pair_first and st["phase"] == 0) else False
        st["phase"] = n; save()
        g2 = False
        if st["score"] <= a.pair_below and left() > 900:
            n += 1; g2 = pair_phase(n); st["phase"] = n; save()
        st["idle"] = 0 if (g1 or g2) else st["idle"] + 1; save()
        if st["idle"] >= a.max_idle_cycles:
            log(f"no gain in {st['idle']} full cycles: stopping"); break
    log(f"end: excess {st['score']}  {st['path']}  ({(time.time() - t0) / 3600:.2f} h)")
    if st["score"] == 0 and not a.no_verify:
        ev = out / "evidence"; ev.mkdir(exist_ok=True); cj = ev / "F.8D.196523.quadratic_triangulation.json"
        e2 = bench.env(); e2["PYTHONPATH"] = str(bench.ROOT / "src" / "search_on_pairs") + ":" + e2["PYTHONPATH"]
        r = subprocess.run([sys.executable, str(bench.QTN / "check.py"), "--problem", str(prob), "--input", st["path"], "--output", str(ev / "check.json"), "--no-3P"], env=e2, capture_output=True, text=True)
        ok = (ev / "check.json").exists() and "CERTIFICATE: YES" in (ev / "check.json").read_text()
        log(f"check.py (criterion from scratch): {'YES' if ok else 'NO  ' + r.stdout[-300:] + r.stderr[-300:]}")
        r = subprocess.run([sys.executable, str(bench.ROOT / "transportation" / "t35" / "export_certificate.py"), str(prob), st["path"], str(cj), "--search", f"transportation/t35/alternate.py --seed {a.seed}",
                            "--chain", "Berggren framing triangulation -> rays / Algorithm 3.11 in alternation -> joint repair -> 0"], env=e2, capture_output=True, text=True)
        log("export: " + (r.stdout.strip().splitlines() or [r.stderr[-300:]])[-1])
        if shutil.which("julia") and cj.exists():
            jl = 'using QuadraticTriangulations; const QT = QuadraticTriangulations.HPPS; t35 = t35_direct_certificate(ARGS[1]); r = QT.verify_direct(t35); println(r.passed ? "PASSED: " : "FAILED: ", r.message)'
            e3 = dict(e2); e3["JULIA_NUM_THREADS"] = str(a.workers)
            r = subprocess.run(["julia", "--project=.", "-e", jl, str(cj)], cwd=str(bench.ROOT), env=e3, capture_output=True, text=True)
            st["certified"] = "PASSED" in r.stdout; save()
            log("Julia verify_direct (Proposition 3.6): " + ((r.stdout.strip().splitlines() or ["no output"])[-1] if r.stdout.strip() else r.stderr[-400:]))
        else:
            log("julia not found: run verify_direct on " + str(cj))

if __name__ == "__main__":
    main()
