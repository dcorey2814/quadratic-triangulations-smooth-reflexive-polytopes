#!/usr/bin/env python3
"""Whole-node supervisor for the qtn search (generic lattice point sets with walls): forks W workers (sharing the read-only
engine tables copy-on-write), assigns anchors by score, exchanges best states through
a shared directory, writes progress tables, stops at the deadline and exports the best
candidates with their independent verification reports."""
import argparse, json, os, shutil, signal, sys, tarfile, time
from pathlib import Path
import multiprocessing as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import qtn, problem, search

PROFILES = [
    # name, overrides.  stall_adopt: seconds without improvement before drawing a new state from the shared pool;
    # adopt_window: how far above the global best the drawn state may be; stall_restart: return to the own incumbent
    # from a fresh random position after that many seconds (0 = never).
    ("exploit",  dict(escape=8,  adopt_window=1, hot_prob=0.85, single_prob=0.7, recentre_every=150, stall_adopt=1800, stall_restart=900)),
    ("guided",   dict(escape=12, adopt_window=2, hot_prob=0.8,  single_prob=0.7, recentre_every=200, stall_adopt=2700, stall_restart=0)),
    ("explore",  dict(escape=16, adopt_window=4, hot_prob=0.65, single_prob=0.6, recentre_every=300, stall_adopt=5400, stall_restart=0)),
    ("deep",     dict(escape=10, adopt_window=2, hot_prob=0.8,  single_prob=0.5, recentre_every=100, stall_adopt=2700, stall_restart=1800, walls=128, batch=48)),
]

def anchor_scores(paths, facet=-1, mask=None, weight=0, allow_missing=0):
    eng = qtn.Engine(); out = []
    PROB = search.PROB
    if mask is not None: eng.set_fmasks(PROB.rows(search.parse_range(mask))); facet = 99
    elif facet >= 0: eng.set_fmasks(PROB.rows([(facet, 0, 0)]))
    def score():
        if facet < 0: return int(eng.excess) + allow_missing * int(eng.missing)
        return int(eng.excess + weight * eng.mexcess) if weight else int(eng.mexcess)
    for p in paths:
        try:
            hs = search.load_heights(p)
        except Exception as e:
            print(f"skipping non-candidate file {p} ({e})", flush=True); continue
        if len(hs) != qtn.N:
            print(f"skipping {p}: {len(hs)} heights", flush=True); continue
        eng.set_heights(hs); st = eng.load()
        missing = max(eng.mmissing, eng.missing) if facet >= 0 else (0 if allow_missing else eng.missing)
        if st != 0 or missing != 0:
            print(f"skipping invalid anchor {p} (status {st}, missing {missing})", flush=True); continue
        out.append((score(), str(p)))
    out.sort()
    return out

def allocate(scored, workers, temperature=2.0, window=8):
    best = scored[0][0]
    scored = [x for x in scored if x[0] <= best + window]
    weights = [2.0 ** (-(s - best) / temperature) for s, _ in scored]
    total = sum(weights)
    counts = [int(round(workers * w / total)) for w in weights]
    counts[0] = max(counts[0], 1)
    # fix rounding to exactly `workers`
    while sum(counts) > workers:
        i = max(range(len(counts)), key=lambda i: (counts[i] - workers * weights[i] / total, -i)); counts[i] -= 1
    while sum(counts) < workers:
        i = max(range(len(counts)), key=lambda i: (workers * weights[i] / total - counts[i], -i)); counts[i] += 1
    plan = []
    for (s, p), c in zip(scored, counts):
        plan += [(s, p)] * c
    # interleave so that early worker indices (and profiles) spread over anchors
    plan.sort(key=lambda x: x[0])
    return plan

def recentre_lane(shared, every, problem_path, seconds_per, label="lane"):
    """The node's re-centring lane (the exact re-centring of search_on_pairs contributing during the descent, not only at the end): every
    `every` seconds the lowest pool state without a re-centred copy is moved to the Chebyshev centre of its height
    cone (search_on_pairs.recentre.centre, the exact LP) and written back as RECENTRED{score}_{hash}.candidate.json.gz — the
    same winner graph in a new position, which a worker stuck on that graph takes (--stall-recentre).  Measured on
    a 1,594 state: from the raw position a worker gained 2 defects in 8 minutes, from the re-centred one 39."""
    # the lane is forked after the supervisor installed its SIGTERM handler, which must not run here (it tests the
    # supervisor's children and raises; the block lane's error guard then swallowed the signal and the node hung at
    # exit on 2026-10-07): back to the default handlers, so that terminate() terminates
    signal.signal(signal.SIGTERM, signal.SIG_DFL); signal.signal(signal.SIGINT, signal.SIG_DFL)
    import re as _re
    log = (shared / "recentre_lane.log").open("a", buffering=1)
    def say(msg): log.write(time.strftime("%H:%M:%S ") + msg + "\n")
    try:
        from search_on_pairs.model import Geometry
        from search_on_pairs.recentre import centre
    except ImportError as e:
        say(f"search_on_pairs not importable ({e}); the lane is off"); return
    G = Geometry(problem_path)
    eng = qtn.Engine()
    pool_re = _re.compile(r"^(SCORE|PLATEAU|SEED)(\d{4,})_([0-9a-f]{16})\.candidate\.json\.gz$")
    done = set()
    say(f"lane started: every {every} s, {seconds_per} s per re-centring")
    time.sleep(min(every, 120))
    while True:
        t_cycle = time.time()
        try:
            cands = sorted((int(m.group(2)), p, m.group(3)) for p in shared.glob("*.candidate.json.gz") for m in [pool_re.match(p.name)] if m)
            have = {m.group(1) for p in shared.glob("RECENTRED*.candidate.json.gz") for m in [_re.search(r"_([0-9a-f]{16})", p.name)] if m}
            todo = [(sc, p, h) for sc, p, h in cands if h not in done and h not in have]
            if todo:
                sc, p, h = todo[0]
                t0 = time.time()
                hs = search.load_heights(p)
                eng.set_heights(hs); st = eng.load(); h0 = f"{eng.hash:016x}"
                if st != 0 or h0 != h:
                    say(f"skip {p.name}: status {st}, hash {h0}"); done.add(h)
                else:
                    hz, rep = centre(G, hs, seconds=seconds_per, log=None)
                    if hz is None:
                        say(f"{p.name}: {rep.get('outcome')} ({round(time.time() - t0)} s)"); done.add(h)
                    else:
                        eng.set_heights([int(x) for x in hz]); st2 = eng.load()
                        if st2 == 0 and f"{eng.hash:016x}" == h and eng.missing == 0:
                            payload = search.candidate_payload(eng, {"recentred_from": p.name, "lane": label}, {"recentred": True, "min_gap": rep.get("min_gap_after"), "objective": int(eng.excess), "total_excess": int(eng.excess), "total_missing": 0, "phase": "B"})
                            search.atomic_json(shared / f"RECENTRED{sc:04d}_{h}.candidate.json.gz", payload)
                            say(f"{p.name}: re-centred, min gap {rep.get('min_gap_before')} -> {rep.get('min_gap_after')} ({round(time.time() - t0)} s)")
                        else:
                            say(f"{p.name}: re-centred heights do not replay the graph (status {st2}); skipped")
                        done.add(h)
        except Exception as e:
            say(f"lane error: {type(e).__name__}: {e}")
        time.sleep(max(10.0, every - (time.time() - t_cycle)))


def block_lane(shared, problem_path, below, label="blocks", seed=1, resync_every=600.0, recentre_after=5):
    """The block strategy of search_on_pairs beside the ray workers: from the pool's best state (its re-centred copy when the
    re-centring lane has one) propose lift-bounded block SAT repairs of single duplicates (top-12 / lift ≤ 300, then
    top-20 / lift ≤ 1000, touch neighbourhood), gate every proposal exactly, keep the obstructions as no-good clauses,
    and deposit every strictly realised improvement into the pool as an ordinary SCORE state (BEST.json updated when
    it is the global best), so that the workers adopt it.  Runs once the global best is ≤ `below`; re-synchronises to
    the pool's best every `resync_every` seconds when that is better than its own state; re-centres its own state
    after every `recentre_after` accepted blocks.  Measured at 1,594: one accepted block per ~10 tries, 3–6 defects
    each, 9 defects in 20 minutes — slower than a ray worker there; the ratio turns in the blocks' favour as the
    rays stall."""
    # the lane is forked after the supervisor installed its SIGTERM handler, which must not run here (it tests the
    # supervisor's children and raises; the block lane's error guard then swallowed the signal and the node hung at
    # exit on 2026-10-07): back to the default handlers, so that terminate() terminates
    signal.signal(signal.SIGTERM, signal.SIG_DFL); signal.signal(signal.SIGINT, signal.SIG_DFL)
    import random as _random, re as _re
    log = (shared / f"{label}.log").open("a", buffering=1)
    def say(msg): log.write(time.strftime("%H:%M:%S ") + msg + "\n")
    try:
        from search_on_pairs.model import Geometry
        from search_on_pairs.blocks import duplicates
        from search_on_pairs.blocksat import block_sat
        from search_on_pairs.gate import gate
        from search_on_pairs.recentre import centre
    except ImportError as e:
        say(f"search_on_pairs not importable ({e}); the block lane is off"); return
    import numpy as _np
    G = Geometry(problem_path)
    eng = qtn.Engine()
    rng = _random.Random(seed)
    pool_re = _re.compile(r"^(SCORE|PLATEAU|SEED|RECENTRED)(\d{4,})_([0-9a-f]{16})\.candidate\.json\.gz$")
    certs = []
    cert_file = shared / f"{label}_certificates.json"
    if cert_file.exists():
        try: certs = search.read_json(cert_file)
        except Exception: certs = []
    say(f"block lane started: active once the global best is <= {below}; {len(certs)} certificates loaded")
    h = None; rows = None; ex = None; last_sync = 0.0; accepted_since_centre = 0; tries = 0; accepted = 0; removed = 0
    memo_graph = None; memo_unsat = set()        # duplicates proved unsatisfiable (in the lane's domains) at the current graph
    def pool_best():
        cands = sorted((int(m.group(2)), p, m.group(3), m.group(1)) for p in shared.glob("*.candidate.json.gz") for m in [pool_re.match(p.name)] if m and m.group(1) != "RECENTRED")
        if not cands: return None
        sc, p, hx, _ = cands[0]
        rc = sorted(shared.glob(f"RECENTRED*_{hx}.candidate.json.gz"))
        return sc, (rc[0] if rc else p), hx
    def deposit(h, rows, note):
        eng.set_heights([int(x) for x in h]); st = eng.load()
        if st != 0 or eng.missing != 0: say(f"deposit refused: status {st} missing {eng.missing}"); return
        sc = int(eng.excess); hx = f"{eng.hash:016x}"
        payload = search.candidate_payload(eng, {"lane": label, "note": note}, {"objective": sc, "total_excess": sc, "total_missing": 0, "phase": "B", "worker": label, "promotions": accepted})
        sp = shared / f"SCORE{sc:04d}_{hx}.candidate.json.gz"
        if not sp.exists(): search.atomic_json(sp, payload)
        try: cur = search.read_json(shared / "BEST.json"); better = int(cur["score"]) > sc
        except Exception: better = True
        if better:
            search.atomic_json(shared / "BEST.json", {"score": sc, "path": str(sp), "sha256": search.sha256(sp), "hash": hx, "t": round(time.time()), "worker": label})
        say(f"deposited {sp.name}" + (" (global best)" if better else ""))
    while True:
        try:
            pb = pool_best()
            if pb is None or pb[0] > below:
                time.sleep(60); continue
            now = time.time()
            if h is None or (now - last_sync > resync_every and pb[0] < ex):
                sc, p, hx = pb
                h = G.read_heights(p); rows, _, _ = G.winners(h); ex = G.d3(rows)["excess"]; last_sync = now
                if _np.abs(h).max() >= 2 ** 40:
                    hz, rep = centre(G, h, seconds=600, log=None)
                    if hz is not None: h = hz
                say(f"synced to {p.name} (excess {ex})")
            keys, counts, stats = duplicates(G, rows)
            gkey = int(_np.bitwise_xor.reduce(rows.astype(_np.int64))) ^ (len(rows) << 40)   # cheap identity of the graph
            if gkey != memo_graph: memo_graph = gkey; memo_unsat = set()
            fresh_i = [k for k in range(len(keys)) if int(keys[k]) not in memo_unsat]
            if not fresh_i:
                say(f"every duplicate of this graph is unsatisfiable in the lane's domains ({len(keys)}); waiting for the pool"); time.sleep(120); last_sync = 0; continue
            i = rng.choice(fresh_i)
            t1 = time.time(); res = None
            for cfg in (dict(topk=12, lcap=300.0), dict(topk=20, lcap=1000.0)):
                res = block_sat(G, h, rows, dups=[i], touch=True, allow_partial=True, min_fix=1, certificates=certs,
                                base_seconds=60, scan_seconds=30, lns_seconds=20, log=None, **cfg)
                if res.get("rows") is not None or res.get("status") == "too_large": break
            tries += 1
            if res.get("rows") is None or res["d3"]["excess"] >= stats["excess"]:
                memo_unsat.add(int(keys[i]))
                continue
            g = gate(G, h, res["rows"], seconds=300, log=None)
            if g["classification"] == "STRICT_CANDIDATE":
                gained = stats["excess"] - res["d3"]["excess"]
                h = _np.array(g["heights"], dtype=_np.int64); rows = res["rows"].copy(); ex = res["d3"]["excess"]
                accepted += 1; removed += gained; accepted_since_centre += 1
                say(f"accepted: duplicate {i}, {len(res['changes'])} changes, -{gained} -> {ex} (SAT {round(time.time() - t1, 1)} s, gate {g['seconds']} s; {accepted}/{tries} tries, {removed} removed)")
                deposit(h, rows, f"block SAT single duplicate, {len(res['changes'])} changes")
                if accepted_since_centre >= recentre_after:
                    hz, rep = centre(G, h, seconds=600, log=None)
                    if hz is not None: h = hz
                    accepted_since_centre = 0
            elif g["classification"] == "EXACT_GLOBAL_INFEASIBLE":
                certs.append(g["obstruction"])
                search.atomic_json(cert_file, certs)
                memo_unsat.add(int(keys[i]))
        except Exception as e:
            say(f"block lane error: {type(e).__name__}: {e}"); time.sleep(30)


def worker_entry(ns):
    # each worker: own RNG seed, own output dir; SIGTERM handled by search.run
    try:
        search.run(ns)
    except Exception as e:
        Path(ns.output).mkdir(parents=True, exist_ok=True)
        search.atomic_json(Path(ns.output) / "FAILED.json", {"error": f"{type(e).__name__}: {e}"})
        raise

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--problem", default=os.environ.get("QTN_PROBLEM"), help="problem JSON (points, facets, walls); default $QTN_PROBLEM")
    ap.add_argument("--anchors", default=None, help="anchor directory (default qtn/anchors; with --attach: the pool's own states)")
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1), help="search processes (production: 176 of 192 cores)")
    ap.add_argument("--seconds", type=float, default=3600, help="search seconds per worker")
    ap.add_argument("--seed-base", type=int, default=9000)
    ap.add_argument("--verifier", default=str(HERE / "check.py"), help="independent checker script (--input/--output interface)")
    ap.add_argument("--no-verifier", action="store_true")
    ap.add_argument("--poll", type=float, default=60)
    ap.add_argument("--launch-interval", type=float, default=0.5)
    ap.add_argument("--temperature", type=float, default=2.0)
    ap.add_argument("--facet", default=-1, help="facet mode (stage 1 of facet-first): functional label (F<i>/C<i>/W<i>); objective = defects of the targets with value 0, moves on its points")
    ap.add_argument("--freeze-file", default=None, help="stage 2 of facet-first: JSON list of vertices whose heights must not move")
    ap.add_argument("--mask", default=None, help="masked objective CELL:LO-HI (see search.py)")
    ap.add_argument("--region", default=None, help="move region CELL:LO-HI (see search.py)")
    ap.add_argument("--mask-weight", type=int, default=0, help="soft freeze: objective = total + W * masked (see search.py)")
    ap.add_argument("--then-repair", action="store_true", help="region-first two-phase workers (see search.py)")
    ap.add_argument("--repair-weight", type=int, default=0, help="phase B soft-freeze weight (0 = region frozen)")
    ap.add_argument("--regions", default=None, help="region stages 'MASK/REGION;...' (see search.py)")
    ap.add_argument("--stall-region", type=float, default=2700, help="seconds of stall before the next region stage")
    ap.add_argument("--stall-min-gain", type=float, default=10, help="see search.py")
    ap.add_argument("--auto-regions", action="store_true", help="pick further regions automatically")
    ap.add_argument("--auto-min", type=int, default=3)
    ap.add_argument("--auto-max", type=int, default=150, help="see search.py")
    ap.add_argument("--top-weight", type=float, default=0.6, help="see search.py")
    ap.add_argument("--region-max-seconds", type=float, default=600, help="see search.py")
    ap.add_argument("--profiles", default=None, help="comma-separated subset of the profiles (default all)")
    ap.add_argument("--target", default=None, help="guidance graph file (see search.py)")
    ap.add_argument("--target-weight", type=float, default=0.5)
    ap.add_argument("--target-prob", type=float, default=0.5)
    ap.add_argument("--stall-adopt-min", type=float, default=0, help="raise every profile's stall_adopt to at least this many seconds "
                    "(independent lineages, e.g. from make_anchor.py anchors, keep their own states longer before adopting pool states)")
    ap.add_argument("--attach", default=None, help="join an existing run's shared pool (its shared/ directory, e.g. of a job on another node): "
                    "workers start from the pool's frontier states, deposit into it and adopt from it; the pool's BEST.json is never reset")
    ap.add_argument("--label-prefix", default="", help="prefix of the worker labels (e.g. the attaching job), shown in the pool files")
    ap.add_argument("--pool-anchors", type=int, default=48, help="with --attach: score at most this many of the pool's lowest states as anchors")
    ap.add_argument("--stop-glob", action="append", default=[], help="stop all workers as soon as a file matching this pattern exists "
                    "(e.g. the case's certificate); with --attach the workers also stop when the pool reaches score 0")
    ap.add_argument("--formal-every", type=float, default=0, help="seconds between formal-flip+LP adjacent tests per worker (0 = off; job 65169: 0 of 23,513 improving formal flips were realisable)")
    ap.add_argument("--allow-missing", type=int, default=0, help="repair mode (see search.py): anchors may have missing targets, counted as this many defects each")
    ap.add_argument("--recentre-every", type=float, default=300, help="the re-centring lane: seconds between exact re-centrings of pool states (0 = off; needs src/search_on_pairs on PYTHONPATH)")
    ap.add_argument("--recentre-seconds", type=float, default=600, help="time limit of one re-centring LP")
    ap.add_argument("--stall-recentre", type=float, default=300, help="workers take a re-centred copy of their graph after this many seconds without improvement (see search.py)")
    ap.add_argument("--recentre-window", type=int, default=12, help="see search.py")
    ap.add_argument("--block-lanes", type=int, default=1, help="search_on_pairs' block strategy beside the workers: this many block-SAT + exact-gate lanes (0 = off; needs src/search_on_pairs)")
    ap.add_argument("--block-below", type=int, default=1000, help="the block lanes work once the global best is at or below this score")
    args = ap.parse_args()
    if not args.problem: raise SystemExit("--problem (or $QTN_PROBLEM) required")
    PROB = search.setup(args.problem)        # engine tables built once here, forked into the workers
    print(f"problem {PROB.name}: N={qtn.N} D={qtn.D} NF={qtn.NF} NT={qtn.NT} walls={len(PROB.walls)} illegal_pairs={qtn._lib.qt_illegal() if False else '-'}", flush=True)
    facet = PROB.fid(args.facet) if str(args.facet) not in ("-1", "") else -1
    profiles = PROFILES if not args.profiles else [pr for pr in PROFILES if pr[0] in args.profiles.split(",")]

    out = Path(args.output).resolve(); out.mkdir(parents=True, exist_ok=False)
    import re as _re
    if args.attach:
        shared = Path(args.attach).resolve()
        if not (shared / "BEST.json").exists(): raise SystemExit(f"--attach {shared}: no BEST.json (not a qtn pool)")
        pool_re = _re.compile(r"^(SCORE|PLATEAU|SEED)(\d{4,})_[0-9a-f]{16}\.candidate\.json\.gz$")
        pool = sorted((int(m.group(2)), p) for p in shared.glob("*.candidate.json.gz") for m in [pool_re.match(p.name)] if m)
        anchors = [p for _, p in pool[:args.pool_anchors]]
        if args.anchors:
            anchors = sorted(p for p in Path(args.anchors).glob("*.json*") if p.name != "BEST.json" and not p.name.endswith(".tmp"))
    else:
        if not args.anchors: args.anchors = str(HERE / "anchors")
        shared = out / "shared"; shared.mkdir()
        # a run's shared/ directory holds BEST.json and transient *.tmp files besides the candidates
        anchors = sorted(p for p in Path(args.anchors).glob("*.json*") if p.name != "BEST.json" and not p.name.endswith(".tmp"))
    if not anchors: raise SystemExit("no anchors found")
    pure_masked = bool(args.mask) and not args.then_repair and not args.mask_weight and not args.regions
    scored = anchor_scores(anchors, facet, args.mask if pure_masked else None, 0, args.allow_missing)   # pool units: total unless a pure masked job
    # QTN_WINDOW / QTN_TEMPERATURE (env) widen the anchor allocation, e.g. to spread workers over many facet-0 states
    window = int(os.environ.get("QTN_WINDOW", 8)); temperature = float(os.environ.get("QTN_TEMPERATURE", args.temperature))
    plan = allocate(scored, args.workers, temperature, window)
    verifier = None if args.no_verifier else args.verifier
    # seed the shared pool with every anchor near the frontier (distinct graphs), and BEST.json with the best one
    best_score = scored[0][0]
    seen = set(); seed_best = None
    if args.attach:
        print(f"attached to the pool {shared}: {len(scored)} of its states as anchors, best {best_score}", flush=True)
    else:
        for s, p in scored:
            if s > best_score + window: continue
            hs = search.load_heights(p); eng = qtn.Engine(); eng.set_heights(hs); eng.load()
            hx = f"{eng.hash:016x}"
            if hx in seen: continue
            seen.add(hx)
            dst = shared / f"SEED{s:04d}_{hx}.candidate.json.gz"
            shutil.copy2(p, dst)
            if seed_best is None: seed_best = dst
        search.atomic_json(shared / "BEST.json", {"score": best_score, "path": str(seed_best), "sha256": search.sha256(seed_best), "worker": "anchor", "t": 0})
        print(f"pool seeded with {len(seen)} distinct graphs", flush=True)
    started = time.time()
    plan_rec = {"started_unix": started, "attach": str(shared) if args.attach else None, "stall_adopt_min": args.stall_adopt_min, "workers": args.workers, "seconds": args.seconds, "anchors": scored,
                "allocation": [{"score": s, "anchor": p, "workers": plan.count((s, p))} for s, p in scored], "profiles": [n for n, _ in profiles],
                "hostname": os.uname().nodename, "pid": os.getpid(), "cpu_count": os.cpu_count(), "problem": PROB.name, "problem_file": args.problem, "facet": str(args.facet), "freeze_file": args.freeze_file, "mask": args.mask, "region": args.region, "mask_weight": args.mask_weight, "then_repair": args.then_repair, "repair_weight": args.repair_weight, "regions": args.regions, "stall_region": args.stall_region, "auto_regions": args.auto_regions, "target": args.target, "target_weight": args.target_weight, "target_prob": args.target_prob}
    search.atomic_json(out / "PLAN.json", plan_rec)
    print(json.dumps(plan_rec["allocation"], indent=1), flush=True)

    if not args.no_verifier or True:
        try:
            import lp_realize; lp_realize.static()     # build the LP's static tables once, shared copy-on-write
        except Exception as e:
            print(f"LP tables unavailable ({e}); formal lane disabled", flush=True)
    ctx = mp.get_context("fork")
    procs = []
    stop = {"flag": False}
    MAIN_PID = os.getpid()
    def on_term(*_):
        if os.getpid() != MAIN_PID: os._exit(0)
        stop["flag"] = True
        for p, _ in procs:
            if p.is_alive():
                try: os.kill(p.pid, signal.SIGTERM)
                except ProcessLookupError: pass
    signal.signal(signal.SIGTERM, on_term); signal.signal(signal.SIGINT, on_term)

    base = search.parser().parse_args(["--anchor", "x", "--output", "x", "--problem", args.problem])
    for i, (score, anchor) in enumerate(plan):
        name, over = profiles[i % len(profiles)]
        ns = argparse.Namespace(**vars(base))
        for k, v in over.items(): setattr(ns, k, v)
        ns.anchor = anchor; ns.output = str(out / f"w{i:03d}"); ns.shared = str(shared)
        ns.label = f"{args.label_prefix}w{i:03d}_{name}_s{score}"; ns.seed = args.seed_base + i; ns.seconds = args.seconds
        ns.verifier = verifier; ns.verify_async = True; ns.verify_global_only = True; ns.verbose = False
        if args.stall_adopt_min: ns.stall_adopt = max(ns.stall_adopt, args.stall_adopt_min)
        ns.formal_every = args.formal_every; ns.facet = args.facet; ns.freeze_file = args.freeze_file; ns.mask = args.mask; ns.region = args.region; ns.mask_weight = args.mask_weight; ns.then_repair = args.then_repair; ns.repair_weight = args.repair_weight; ns.regions = args.regions; ns.stall_region = args.stall_region; ns.stall_min_gain = args.stall_min_gain; ns.auto_regions = args.auto_regions; ns.auto_min = args.auto_min; ns.auto_max = args.auto_max; ns.top_weight = args.top_weight; ns.region_max_seconds = args.region_max_seconds; ns.target = args.target; ns.target_weight = args.target_weight; ns.target_prob = args.target_prob; ns.allow_missing = args.allow_missing; ns.stall_recentre = args.stall_recentre; ns.recentre_window = args.recentre_window
        p = ctx.Process(target=worker_entry, args=(ns,), name=ns.label)
        p.start(); procs.append((p, ns))
        time.sleep(args.launch_interval)
        if stop["flag"]: break
    print(f"launched {len(procs)} workers", flush=True)
    lanes = []
    if args.recentre_every > 0:
        lane = ctx.Process(target=recentre_lane, args=(shared, args.recentre_every, args.problem, args.recentre_seconds), name="recentre_lane", daemon=True)
        lane.start(); lanes.append(lane); print("re-centring lane started", flush=True)
    for k in range(max(0, args.block_lanes)):
        bl = ctx.Process(target=block_lane, args=(shared, args.problem, args.block_below), kwargs={"label": f"blocks{k}", "seed": args.seed_base + 1000 + k}, name=f"block_lane{k}", daemon=True)
        bl.start(); lanes.append(bl)
    if args.block_lanes > 0: print(f"{args.block_lanes} block lane(s) started (active at or below {args.block_below})", flush=True)

    def snapshot():
        rows = []
        for p, ns in procs:
            st = None
            try: st = json.loads((Path(ns.output) / "STATUS.json").read_text())
            except Exception: pass
            rows.append({"label": ns.label, "alive": p.is_alive(), "exitcode": p.exitcode, "status": st})
        bests = [r["status"]["best"] for r in rows if r["status"] and r["status"].get("phase", "B") != "A"]
        solving = sum(1 for r in rows if r["status"] and r["status"].get("phase") == "A")
        gb = None
        try: gb = json.loads((shared / "BEST.json").read_text())
        except Exception: pass
        distinct = len(set(r["status"]["best_hash"] for r in rows if r["status"] and "best_hash" in r["status"]))
        pool = len(list(shared.glob("*.candidate.json.gz")))
        realized = sum((r["status"] or {}).get("formal", {}).get("realized", 0) for r in rows)
        rec = {"updated_unix": time.time(), "elapsed": round(time.time() - started), "global_best": gb,
               "best_histogram": {str(b): bests.count(b) for b in sorted(set(bests))}, "distinct_best_graphs": distinct,
               "pool_size": pool, "formal_realized": realized, "alive": sum(r["alive"] for r in rows), "rows": rows}
        search.atomic_json(out / "PROGRESS.json", rec)
        lines = [f"elapsed {rec['elapsed']} s   alive {rec['alive']}/{len(rows)}   global best: {gb['score'] if gb else None}  ({gb['worker'] if gb else ''})" + (f"   solving region (phase A): {solving} workers" if solving else ""),
                 f"best histogram: {rec['best_histogram']}   distinct incumbent graphs: {distinct}   pool: {pool} states   LP jumps: {realized}", "",
                 f"{'worker':26s} {'best':>5s} {'cur':>5s} {'moves':>8s} {'scans':>9s} {'Mcham':>7s} {'adopt':>5s} {'stall_s':>8s} {'plateau':>8s}"]
        for r in rows:
            s = r["status"] or {}
            lines.append(f"{r['label']:26s} {(('A' + str(s.get('objective_best', s['best']))) if s.get('phase') == 'A' else s.get('best', '-')):>5} {s.get('current', '-'):>5} {s.get('moves', '-'):>8} {s.get('scans', '-'):>9} "
                         f"{(s.get('chambers', 0) / 1e6):7.1f} {s.get('adopted', '-'):>5} {s.get('since_improve', '-'):>8} {s.get('plateau_distinct', '-'):>8}")
        (out / "progress.txt").write_text("\n".join(lines) + "\n")
        return rec

    deadline = started + args.seconds + 120
    while any(p.is_alive() for p, _ in procs):
        time.sleep(args.poll)
        rec = snapshot()
        gb = rec["global_best"]
        if gb and gb["score"] == 0:
            print("SCORE ZERO FOUND: " + gb["path"], flush=True)
            if args.attach and not stop["flag"]:
                print("attached pool solved; stopping the workers (the owning job certifies it)", flush=True); on_term(); deadline = time.time()
        import glob as _glob
        if args.stop_glob and not stop["flag"] and any(_glob.glob(g) for g in args.stop_glob):
            print("stop file present (%s); stopping the workers" % ", ".join(g for g in args.stop_glob if _glob.glob(g)), flush=True)
            on_term(); deadline = time.time()
        if time.time() > deadline and not stop["flag"]:
            print("deadline reached; terminating workers", flush=True); on_term()
        if stop["flag"] and time.time() > deadline + 600:
            for p, _ in procs:
                if p.is_alive(): p.kill()
    for p, _ in procs: p.join(timeout=60)
    for lane in lanes:
        if lane.is_alive():
            lane.terminate(); lane.join(timeout=30)
        if lane.is_alive():
            lane.kill(); lane.join(timeout=10)
    rec = snapshot()
    # export best candidates
    best_dir = out / "best"; best_dir.mkdir(exist_ok=True)
    import re
    cands = sorted(shared.glob("*.candidate.json.gz"), key=lambda p: (int(re.search(r"(\d{4,})_", p.name).group(1)) if re.search(r"(\d{4,})_", p.name) else 9999, p.name))
    keep = cands[:12]
    for c in keep: shutil.copy2(c, best_dir / c.name)
    # gather verification reports from workers
    for p, ns in procs:
        for v in Path(ns.output).glob("BEST_SCORE*.verification.json"):
            shutil.copy2(v, best_dir / f"{ns.label}_{v.name}")
    gb = rec["global_best"]
    lines = [f"# qtn node run report ({PROB.name})", "", f"Started: {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(started))} UTC   elapsed {round(time.time() - started)} s",
             f"Workers: {len(procs)}   seconds per worker: {args.seconds}", "",
             f"**Global best score: {gb['score'] if gb else 'n/a'}**  ({gb['path'] if gb else ''})", "",
             f"Best histogram: {rec['best_histogram']}", "", "Candidates (best 12) copied to best/; independent verification reports alongside.", ""]
    (out / "REPORT.md").write_text("\n".join(lines))
    with tarfile.open(out / "best_export.tar.gz", "w:gz") as tf:
        tf.add(best_dir, arcname="best"); tf.add(out / "REPORT.md", arcname="REPORT.md"); tf.add(out / "PROGRESS.json", arcname="PROGRESS.json")
        tf.add(out / "PLAN.json", arcname="PLAN.json")
    print((out / "REPORT.md").read_text(), flush=True)
    print(f"EXPORT={out / 'best_export.tar.gz'}", flush=True)

if __name__ == "__main__":
    main()
