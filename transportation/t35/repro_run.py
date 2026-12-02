#!/usr/bin/env python3
"""T(3,5) from Berggren's triangulation, exactly repeatable, with statistics.

The recipe of transportation/t35/alternate.py with every wall-clock limit replaced by a count:
  phase R  rounds of W independent ray workers (src/height_search/search.py --clock iters --max-iters ROUND_ITERS --stats), seeds
           fixed by --seed; the best state of a round starts the next; at or below --recentre-below the start is
           first recentred by the LP (deterministic variant: fixed random first rows).  The phase ends after
           --stall-rounds rounds without a better graph.
  phase P  Algorithm 3.11 (search_on_pairs pairs, QT_DETERMINISTIC=1: SAT limits in conflicts) with a new auxiliary
           graph, at or below --pair-below; at or below --endgame-below the wide joint repair with retries.
  R, P, R, P, ... until the excess is zero; then check.py, the export and the Julia verification.

The same command on the same machine with the same package versions repeats the run step for step.  The LP solver
has safety time limits of one hour; if one is ever hit the log says NOT REPEATABLE at that point.

  $QT_PYTHON transportation/t35/repro_run.py --out runs/t35_repro --seed 1 --workers 8
  $QT_PYTHON transportation/t35/route_report.py runs/t35_repro          # ROUTE.md: the statistics
Resumable: run the same command again (a round or phase that was interrupted is redone from its start).
"""
import argparse, gzip, hashlib, json, os, platform, re, shutil, subprocess, sys, time
from pathlib import Path
import bench

ROOT = bench.ROOT


def heights_hash(path):
    with gzip.open(path, "rt") as f:
        d = json.load(f)
    h = d.get("regular_height_vector") or d.get("heights")
    return hashlib.sha256(json.dumps([int(x) for x in h]).encode()).hexdigest()[:16]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True); ap.add_argument("--start", default=None, help="a state to start from (default: Berggren's triangulation)")
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--round-iters", type=int, default=8000, help="iterations of every ray worker in a round (about 20 minutes on the 2026-11 laptop)")
    ap.add_argument("--stall-rounds", type=int, default=2); ap.add_argument("--recentre-below", type=int, default=150)
    ap.add_argument("--escape", type=int, default=12, help="the ray workers may enter cones with up to this many more than the best excess "
                    "(src/height_search/search.py --escape; 12 is that program's default)")
    ap.add_argument("--recentre-every", type=int, default=0, help="also recentre by the LP before every K-th ray round at any excess, the first round included "
                    "(0 = only at or below --recentre-below; 1 = before every round)")
    ap.add_argument("--pair-below", type=int, default=100); ap.add_argument("--endgame-below", type=int, default=10)
    ap.add_argument("--aux-seconds", type=float, default=2400, help="auxiliary-graph budget in nominal seconds (x QT_CONFLICTS_PER_SECOND conflicts)")
    ap.add_argument("--max-released", type=int, default=12000); ap.add_argument("--max-idle-cycles", type=int, default=3)
    ap.add_argument("--max-rounds", type=int, default=0, help="stop after this many ray rounds in total (0 = no limit; for tests)")
    ap.add_argument("--no-verify", action="store_true")
    ap.add_argument("--pair-first", action="store_true", help="begin with Algorithm 3.11 (for a start state on which the rays have stalled)")
    ap.add_argument("--repair-retries", type=int, default=300, help="retries of a refuted wide joint repair (endgame)")
    a = ap.parse_args()
    out = Path(a.out).resolve(); out.mkdir(parents=True, exist_ok=True)
    prob = out / "problem.json"
    env = bench.env(); env["QT_DETERMINISTIC"] = "1"
    env["PYTHONPATH"] = env["PYTHONPATH"] + os.pathsep + str(ROOT / "src" / "search_on_pairs")
    py = sys.executable; QTN = bench.QTN; T0 = time.time()

    def log(m):
        line = time.strftime("%F %T ") + m; print(line, flush=True)
        with open(out / "LOG", "a") as f: f.write(line + "\n")

    def route(**kw):
        with open(out / "ROUTE.jsonl", "a") as f: f.write(json.dumps(kw, separators=(",", ":")) + "\n")

    # the engine must contain the statistics accessor; rebuild when the source is newer
    so = QTN / "libqtn.so"
    if not so.exists() or (QTN / "qtncore.c").stat().st_mtime > so.stat().st_mtime:
        log("building src/height_search/libqtn.so")
        subprocess.run(["cc", "-O3", "-march=native", "-std=gnu11", "-fPIC", "-shared", "-o", "libqtn.so", "qtncore.c"], cwd=str(QTN), check=True)
    if not prob.exists():
        subprocess.run([py, str(ROOT / "transportation" / "t35" / "make_problem.py"), str(prob)], check=True, stdout=subprocess.DEVNULL)

    statef = out / "STATE.json"
    if statef.exists():
        st = json.loads(statef.read_text()); log(f"resuming: excess {st['score']}, after phase {st['phase']}")
    else:
        # the environment, for the record
        vers = subprocess.run([py, "-c", "import numpy, scipy, pysat, highspy, sys, json; print(json.dumps(dict(python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__, python_sat=pysat.__version__, highspy=getattr(highspy, '__version__', '?'))))"],
                              env=env, capture_output=True, text=True).stdout.strip()
        src = {}
        for f in sorted(list((ROOT / "src" / "height_search").glob("*.py")) + [QTN / "qtncore.c"] + list((ROOT / "src" / "search_on_pairs" / "search_on_pairs").glob("*.py"))
                        + list((ROOT / "src" / "search_on_pairs" / "search_on_pairs").glob("*.py")) + list((ROOT / "transportation" / "t35").glob("*.py")) + list(Path(__file__).parent.glob("*.py"))):
            src[str(f.relative_to(ROOT))] = hashlib.sha256(f.read_bytes()).hexdigest()
        (out / "ENV.json").write_text(json.dumps(dict(command=sys.argv, options=vars(a), packages=json.loads(vers) if vers else None, platform=platform.platform(),
                                                      machine=platform.machine(), conflicts_per_second=os.environ.get("QT_CONFLICTS_PER_SECOND", "200"), sources_sha256=src), indent=1))
        if a.start:
            start = str(Path(a.start).resolve()); origin = "given state"
        else:
            sd = out / "seed"; sd.mkdir(exist_ok=True); g = sd / "framing_seed.json.gz"; anc = sd / "anchor.candidate.json.gz"; t = time.time()
            with open(out / "seed.log", "ab") as lf:
                if not g.exists():
                    subprocess.run([py, str(ROOT / "transportation" / "berggren.py"), "5", "--out", str(g)], env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
                if not anc.exists():
                    subprocess.run([py, "-m", "search_on_pairs", "realize", str(prob), str(g), "--out", str(anc), "--seconds", "7200"], env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
            start = str(anc); origin = "Berggren's framing triangulation (recorded source priority) with a realizing height (search_on_pairs realize)"
            log(f"Berggren's triangulation and a realizing height: {time.time() - t:.0f} s")
        st = dict(score=bench.file_score(start), path=start, phase=0, deps=None, idle=0, rounds=0, certified=False,
                  mode="pair" if a.pair_first else "rays", cur=None, g1=False)
        route(ev="start", origin=origin, excess=st["score"], state=heights_hash(start), seed=a.seed, workers=a.workers, round_iters=a.round_iters)
        log(f"start: excess {st['score']}; seed {a.seed}; {a.workers} ray workers x {a.round_iters} iterations per round; escape {a.escape}; LP recentering "
            + (f"every {a.recentre_every} round(s) and " if a.recentre_every else "") + f"at or below {a.recentre_below}")

    def save():
        tmp = statef.with_suffix(".tmp"); tmp.write_text(json.dumps(st, indent=1)); os.replace(tmp, statef)

    _G = []
    def distances(pa_, pb_):
        """(degree-two fibres with different selections, cubic fibres with different standard monomials) between two states"""
        try:
            sys.path[:0] = [str(ROOT / "src" / "search_on_pairs")] if str(ROOT / "src" / "search_on_pairs") not in sys.path else []
            from search_on_pairs.model import Geometry
            if not _G: _G.append(Geometry(str(prob)))
            G = _G[0]; ra = G.winners(G.read_heights(pa_))[0]; rb = G.winners(G.read_heights(pb_))[0]
            return int(((ra != rb) & ~G.square_forced).sum()), G.cubic_difference(ra, rb)[0]
        except Exception as e:
            return None, None

    def lp_recentre(src, dst, logf):
        t = time.time()
        with open(logf, "ab") as lf:
            subprocess.run([py, "-m", "search_on_pairs", "recentre", str(prob), src, "--out", str(dst), "--seconds", "3600"], cwd=str(dst.parent), env=env, stdout=lf, stderr=subprocess.STDOUT)
        return dst.exists(), round(time.time() - t, 1)

    def rays_phase(n):
        # the rounds done, the stall count and the gain of this phase are in STATE.json, so that an interrupted phase goes on
        # with the round it was in (redone from its start: same seeds, same result)
        cur = st.get("cur") if (st.get("cur") or {}).get("n") == n else None
        if cur is None: cur = dict(n=n, k=0, stall=0, gained=False)
        while cur["stall"] < a.stall_rounds and st["score"] > 0 and not (a.max_rounds and st["rounds"] >= a.max_rounds):
            k = cur["k"] + 1; rd = out / f"phase{n:03d}_rays" / f"round{k}"
            if rd.exists(): shutil.rmtree(rd, ignore_errors=True)
            rd.mkdir(parents=True, exist_ok=True)
            anchor = st["path"]; rc_info = None; t_round = time.time()
            if st["score"] <= a.recentre_below or (a.recentre_every and st["rounds"] % a.recentre_every == 0):
                if st.get("lp_src") == st["path"] and st.get("lp_path") and Path(st["lp_path"]).exists():
                    # the same graph as at the last recentering: the LP is deterministic and would return the same height
                    anchor = st["lp_path"]; rc_info = dict(ok=True, seconds=0.0, reused=True)
                else:
                    keep = out / "recentred" / f"phase{n:03d}_round{k}.candidate.json.gz"; keep.parent.mkdir(exist_ok=True)
                    if keep.exists(): keep.unlink()
                    ok, secs = lp_recentre(st["path"], keep, rd / "recentre.log")
                    rc_info = dict(ok=ok, seconds=secs)
                    if ok: anchor = str(keep); st["lp_src"] = st["path"]; st["lp_path"] = str(keep)
                    else: log(f"  R{n}.{k}: the recentering LP gave no height (safety time limit?) - NOT REPEATABLE from here")
            procs = []
            for w in range(a.workers):
                wd = rd / f"w{w:03d}"
                cmd = [py, "search.py", "--problem", str(prob), "--anchor", anchor, "--output", str(wd), "--clock", "iters", "--max-iters", str(a.round_iters),
                       "--seconds", "100000000", "--stats", "--seed", str(10000000 * a.seed + 100000 * n + 100 * k + w), "--label", f"w{w:03d}", "--formal-every", "0", "--escape", str(a.escape)]
                procs.append(subprocess.Popen(cmd, cwd=str(QTN), env=env, stdout=open(rd / f"w{w:03d}.log", "ab"), stderr=subprocess.STDOUT))
            codes = [p.wait() for p in procs]
            if any(codes):
                log(f"  R{n}.{k}: a worker failed (exit codes {codes}); see {rd}"); raise SystemExit(1)
            before = st["score"]; start_path = st["path"]; res = []; ws = []; winner = None
            for w in range(a.workers):
                b = bench.best_file(rd / f"w{w:03d}", "BEST_SCORE*.candidate.json.gz"); res.append(b[0] if b else None)
                try: s = json.loads((rd / f"w{w:03d}" / "STATS.json").read_text())
                except Exception: s = {}
                ws.append({x: s.get(x) for x in ("best", "iterations", "moves", "rays", "cones_evaluated", "decreases", "coordinate_centrings", "moves_by_kind")})
                if b and b[0] < st["score"]: st["score"] = b[0]; st["path"] = str(b[1]); winner = w
            st["rounds"] += 1
            d2 = c3 = None
            if st["score"] < before:
                cur["gained"] = True; cur["stall"] = 0; d2, c3 = distances(start_path, st["path"])
            else: cur["stall"] += 1
            cur["k"] = k; st["cur"] = cur
            route(ev="rays", phase=n, round=k, e_from=before, e_to=st["score"], workers=res, winner=winner, recentred=rc_info, per_worker=ws,
                  fibres_changed=d2, cubic_fibres_changed=c3, state=heights_hash(st["path"]), dir=str(rd.relative_to(out)), wall_seconds=round(time.time() - t_round, 1))
            save()
            log(f"  R{n}.{k}: {before} -> {st['score']}  workers {res}" + (f"  (LP recentering {'reused' if rc_info.get('reused') else '%.0f s' % rc_info['seconds']})" if rc_info else "")
                + (f"  [{d2} fibres, {c3} cubic fibres changed]" if d2 is not None else "") + f"  ({(time.time() - T0) / 3600:.2f} h)")
        return cur["gained"]

    def pair_phase(n):
        pd = out / f"phase{n:03d}_pair"; before = st["score"]; start_path = st["path"]; t = time.time()
        if pd.exists(): shutil.rmtree(pd, ignore_errors=True)
        endgame = st["score"] <= a.endgame_below
        cmd = [py, "-m", "search_on_pairs", "pairs", str(prob), st["path"], "--out", str(pd), "--seconds", "100000000", "--gate-seconds", "3600",
               "--recentre-seconds", "3600", "--aux-seconds", str(int(a.aux_seconds)), "--no-certify",
               "--aux-max-excess", "-1" if endgame else "1000000", "--max-released", "60000" if endgame else str(a.max_released)]
        if endgame: cmd += ["--max-vars", "400000", "--max-triangles", "6000000", "--repair-retries", str(a.repair_retries)]
        if st.get("deps") and Path(st["deps"]).exists(): cmd += ["--certificates", st["deps"]]
        with open(out / f"phase{n:03d}_pair.log", "ab") as lf:
            rc = subprocess.run(cmd, cwd=str(out), env=env, stdout=lf, stderr=subprocess.STDOUT).returncode
        b = bench.best_file(pd, "STEP*_SCORE*.candidate.json.gz")
        if b and b[0] < st["score"]: st["score"] = b[0]; st["path"] = str(b[1])
        if (pd / "dependences.json").exists(): st["deps"] = str(pd / "dependences.json")
        summ = {}
        try: summ = json.loads((pd / "SUMMARY.json").read_text())
        except Exception: log(f"  P{n}: pairsearch ended without a summary (exit {rc}); see phase{n:03d}_pair.log")
        text = (out / f"phase{n:03d}_pair.log").read_text(errors="replace")
        if "gave no height" in text or "INCONCLUSIVE" in text:
            log(f"  P{n}: an LP hit its safety time limit or was inconclusive - NOT REPEATABLE from here")
        d2 = c3 = None
        if st["score"] < before: d2, c3 = distances(start_path, st["path"])
        route(ev="pair", phase=n, e_from=before, e_to=st["score"], endgame=endgame, status=summ.get("status"), steps=summ.get("steps"), counts=summ.get("counts"),
              sat=summ.get("sat"), fibres_changed=d2, cubic_fibres_changed=c3, state=heights_hash(st["path"]), dir=str(pd.relative_to(out)), wall_seconds=round(time.time() - t, 1))
        log(f"  P{n}: Algorithm 3.11{' (wide joint repair)' if endgame else ''}: {before} -> {st['score']}  ({summ.get('status')}; {summ.get('steps')} steps)"
            + (f"  [{d2} fibres, {c3} cubic fibres changed]" if d2 is not None else "") + f"  ({(time.time() - T0) / 3600:.2f} h)")
        return st["score"] < before

    st.setdefault("mode", "rays"); st.setdefault("cur", None); st.setdefault("g1", False)
    try:
        while st["score"] > 0 and not (a.max_rounds and st["rounds"] >= a.max_rounds):
            n = st["phase"] + 1
            if st["mode"] == "rays":
                g1 = rays_phase(n)
                if a.max_rounds and st["rounds"] >= a.max_rounds and st["score"] > 0: break
                st.update(phase=n, g1=bool(g1), mode="pair", cur=None); save()
            else:
                g2 = False
                if 0 < st["score"] <= a.pair_below:
                    g2 = pair_phase(n); st["phase"] = n
                st["idle"] = 0 if (st["g1"] or g2) else st["idle"] + 1
                st.update(mode="rays", g1=False); save()
                if st["idle"] >= a.max_idle_cycles:
                    log(f"no gain in {st['idle']} full cycles: stopping"); break
    except KeyboardInterrupt:
        log("interrupted: the round or phase in progress is discarded; run the same command to resume (it is redone from its start, with the same result)")
        raise SystemExit(130)

    # fingerprint of the route: the states reached, in order
    fp = hashlib.sha256(); recs = {}
    for line in (out / "ROUTE.jsonl").read_text().splitlines():
        r = json.loads(line); recs[(r.get("ev"), r.get("phase"), r.get("round"))] = r      # a redone round or phase replaces its first record
    for r in recs.values():
        fp.update(f"{r.get('ev')}:{r.get('e_to', r.get('excess'))}:{r.get('state')};".encode())
    log(f"end: excess {st['score']}  {st['path']}  ({(time.time() - T0) / 3600:.2f} h)   route fingerprint {fp.hexdigest()[:16]}")
    if st["score"] == 0 and not a.no_verify and not st.get("certified"):
        ev = out / "evidence"; ev.mkdir(exist_ok=True); cj = ev / "F.8D.196523.quadratic_triangulation.json"
        subprocess.run([py, str(QTN / "check.py"), "--problem", str(prob), "--input", st["path"], "--output", str(ev / "check.json"), "--no-3P"], env=env, capture_output=True, text=True)
        ok = (ev / "check.json").exists() and "CERTIFICATE: YES" in (ev / "check.json").read_text()
        log(f"check.py (criterion from scratch): {'YES' if ok else 'NO'}")
        r = subprocess.run([py, str(ROOT / "transportation" / "t35" / "export_certificate.py"), str(prob), st["path"], str(cj), "--search", f"transportation/t35/repro_run.py --seed {a.seed}",
                            "--chain", "Berggren framing triangulation -> rays / Algorithm 3.11 in alternation -> joint repair -> 0"], env=env, capture_output=True, text=True)
        log("export: " + (r.stdout.strip().splitlines() or [r.stderr[-300:]])[-1])
        if shutil.which("julia") and cj.exists():
            jl = 'using QuadraticTriangulations; const QT = QuadraticTriangulations.HPPS; t35 = t35_direct_certificate(ARGS[1]); r = QT.verify_direct(t35); println(r.passed ? "PASSED: " : "FAILED: ", r.message)'
            e3 = dict(os.environ); e3["JULIA_NUM_THREADS"] = str(a.workers)
            r = subprocess.run(["julia", "--project=.", "-e", jl, str(cj)], cwd=str(ROOT), env=e3, capture_output=True, text=True)
            st["certified"] = "PASSED" in r.stdout; save()
            msg = (r.stdout.strip().splitlines() or [r.stderr[-400:]])[-1]
            route(ev="verified", passed=st["certified"], message=msg)
            log("Julia verify_direct (Proposition 3.6): " + msg)
        else:
            log("julia not found: run verify_direct on " + str(cj))
    rep = Path(__file__).parent / "route_report.py"
    if rep.exists():
        subprocess.run([py, str(rep), str(out)], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        log(f"statistics: {out / 'ROUTE.md'}")


if __name__ == "__main__":
    main()
