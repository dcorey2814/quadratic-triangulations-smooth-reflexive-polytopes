#!/usr/bin/env python3
"""qtn guided search worker (generic lattice point sets with walls): penalty-guided (breakout) local search over exact
wall-crossing moves in height space, with plateau moves, sparse rays, random
re-centring, periodic full sweeps and shared-best adoption.

Score S = cubic duplicate excess (missing targets must stay 0).  Energy
E = 4*S + sum_t p_t * max(m_t - 1, 0) with adaptive penalties p_t.
"""
import argparse, collections, gzip, hashlib, json, math, os, random, signal, subprocess, sys, time
from pathlib import Path
import numpy as np
import qtn, problem
try:
    import lp_realize as LP
    HAVE_LP = True
except Exception:
    LP = None; HAVE_LP = False

HERE = Path(__file__).resolve().parent
N = NF = 0        # set by setup() after the problem is loaded
PROB = None

def setup(path, walls=True):
    """load the problem (engine tables) once per process and set the module globals"""
    global N, NF, PROB
    PROB = problem.load(path, walls)
    N, NF = qtn.N, qtn.NF
    return PROB

# ----------------------------------------------------------------------------- candidate files
def candidate_payload(eng, anchor_info, extra=None):
    """Candidate file: heights + winner graph + counts, in a schema that `check.py` verifies from scratch."""
    heights = eng.heights()
    edges = eng.edge_list()
    payload = {
        "schema": "qtn.regular_candidate.v1",
        "problem": PROB.name, "problem_file": Path(PROB.path).name, "problem_sha256": PROB.sha256,
        "points": N, "dimension": PROB.D, "walls": PROB.walls,
        "regular_height_vector": [int(x) for x in heights],
        "selected_edges_by_offdiagonal_fiber": [[int(a), int(b)] for a, b in edges],
        "degree_two": {"points": N, "offdiagonal_fibers": len(edges), "pair_sum_fibers": qtn.NF, "ties": 0, "square_failures": 0, "illegal_winners": int(eng.illegal)},
        "degree_three": {"duplicate_excess": int(eng.excess), "missing_fibers": int(eng.missing) - int(eng.illegal),
                         "expected_targets": qtn.NT, "standard_carriers": int(qtn.NT + eng.excess)},
        "anchor": anchor_info,
        "selection_stratum": "QTN_GUIDED_SEARCH_V1",
        "scope": "Heuristic search candidate produced by qtn; score zero still requires the independent check (check.py) and the Section 5 argument.",
    }
    if extra: payload.update(extra)
    return payload

def atomic_json(path, payload):
    path = Path(path)
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    if path.suffix == ".gz": raw = gzip.compress(raw, compresslevel=3, mtime=0)
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    with tmp.open("wb") as f: f.write(raw); f.flush(); os.fsync(f.fileno())
    os.replace(tmp, path)

def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def read_json(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)

def load_target(path):
    """Target pair per fibre from a graph file (`selected_edges_by_offdiagonal_fiber`, e.g. a certified flag triangulation
    or any candidate): int32 array of NF pair indices; squares are filled in."""
    lib = qtn._lib
    p = read_json(path); edges = p["selected_edges_by_offdiagonal_fiber"]
    t = np.full(NF, -1, dtype=np.int32)
    for a, b in edges:
        a, b = int(a), int(b); q = lib.qt_pair_index(min(a, b), max(a, b)); t[lib.qt_pair_fibre(q)] = q
    for v in range(N):
        q = lib.qt_pair_index(v, v); t[lib.qt_pair_fibre(q)] = q
    return t

def load_heights(path):
    p = read_json(path)
    if "regular_height_vector" in p: return [int(x) for x in p["regular_height_vector"]]
    if "heights" in p: return [int(x) for x in p["heights"]]
    raise ValueError("no heights in " + str(path))

# ----------------------------------------------------------------------------- independent verifier
def independent_verify(cand_path, out_path, verifier, timeout=900):
    """Run an independent verifier script (optional; check.py by default in run_node.py). Returns report dict or None."""
    if not verifier: return None
    env = dict(os.environ)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    log = Path(str(out_path) + ".log")
    with log.open("w") as lf:
        proc = subprocess.run([sys.executable, "-B", str(verifier), "--input", str(cand_path), "--output", str(out_path)],
                              stdout=lf, stderr=subprocess.STDOUT, timeout=timeout, env=env)
    if proc.returncode != 0: return {"status": "VERIFIER_FAILED", "returncode": proc.returncode}
    return read_json(out_path)


def parse_range(spec):
    """'LABEL:LO-HI[+LABEL:LO-HI...]' -> [(fid, lo, hi), ...] (problem.py has the labels: F<i> facet, C<i> coordinate, W<i> wall)"""
    return PROB.parse_range(spec)

class Objective:
    """Score view of the engine: the full score, or a masked score — the excess/missing of the cubic targets whose
    value in one cell lies in a range (facet mode: cell == 0), with moves restricted to a region of points given by a
    range of the same kind (facet mode: the facet's points). E.g. mask 7:6-9 / region 7:2-3 is the top of the x[2,3]
    chimney: targets with x23 >= 6, moves on the points with x23 >= 2."""
    def __init__(self, eng, facet_cell=-1, mask=None, region=None, weight=0, missing_weight=0):
        if facet_cell >= 0 and mask is None: mask = [(facet_cell, 0, 0)]; region = [(facet_cell, 0, 0)]
        self.eng = eng; self.mask = mask; self.region = region; self.facet = mask is not None
        self.w = int(weight) if mask else 0          # weight > 0: combined objective total + w * masked (soft freeze)
        # repair mode (missing_weight > 0): states with missing cubic targets are allowed; every missing target
        # counts missing_weight defects in the objective, so the search drives missing to 0 while lowering the
        # excess (anchors that are regular but not unimodular triangulations, e.g. a seed with released fibres)
        self.wm = int(missing_weight) if not self.facet else 0
        self.cell = mask[0][0] if mask else -1
        self.T = PROB.FVAL
        if mask: eng.set_fmasks(PROB.rows(mask))
        self.vertices = PROB.region_vertices(region) if region else list(range(N))
    @property
    def excess(self):
        if not self.facet: return self.eng.excess + self.wm * self.eng.missing if self.wm else self.eng.excess
        return self.eng.excess + self.w * self.eng.mexcess if self.w else self.eng.mexcess
    @property
    def missing(self):
        """the missing count the search must keep at 0 (in repair mode the missing targets are in the objective instead)"""
        if self.wm: return 0
        return max(self.eng.mmissing, self.eng.missing) if self.facet else self.eng.missing
    def scan(self, vs, cs, walls):
        """per chamber: objective, missing, hash, stop flag, penalty energy, target agreement"""
        ex, mi, hs, stop, pe, mex, mmi, ag = self.eng.scan_all(vs, cs, walls)
        if self.wm: return ex + self.wm * mi, np.zeros_like(mi), hs, stop, pe, ag
        if not self.facet: return ex, mi, hs, stop, pe, ag
        obj = ex + self.w * mex if self.w else mex
        return obj, np.maximum(mi, mmi), hs, stop, pe, ag      # the state must stay a cover everywhere
    def in_mask(self, cs):
        return any(lo <= sum(int(self.T[v, c]) for v in cs[0]) <= hi for c, lo, hi in self.mask)
    def defects(self):
        d = self.eng.defects()
        if not self.facet or self.w: return d
        return [cs for cs in d if self.in_mask(cs)]
    def defect_targets(self):
        return self.eng.defect_targets_masked() if (self.facet and not self.w) else self.eng.defect_targets()

# ----------------------------------------------------------------------------- penalties
class Penalties:
    def __init__(self, eng, obj=None):
        self.eng = eng; self.obj = obj or eng; self.values = {}   # target index -> penalty
    def bump(self, cap=128):
        eng = self.eng
        ts = self.obj.defect_targets()
        if len(ts) == 0: return 0
        # utility (m-1)/(1+p): compare as fractions
        best = None; chosen = []
        for t in ts.tolist():
            m = eng.count(t) - 1; p = self.values.get(t, 0)
            u = (m, 1 + p)
            if best is None or u[0] * best[1] > best[0] * u[1]:
                best = u; chosen = [t]
            elif u[0] * best[1] == best[0] * u[1]:
                chosen.append(t)
        if any(self.values.get(t, 0) >= cap for t in chosen):
            for t, p in list(self.values.items()):
                np_ = p // 2
                if np_: self.values[t] = np_
                else: del self.values[t]
                eng.set_penalty(t, np_)
        for t in chosen:
            self.values[t] = self.values.get(t, 0) + 1
            eng.set_penalty(t, self.values[t])
        return len(chosen)
    def clear(self):
        for t in list(self.values): self.eng.set_penalty(t, 0)
        self.values = {}
    def decay(self, factor=2):
        for t, p in list(self.values.items()):
            np_ = p // factor
            if np_: self.values[t] = np_
            else: del self.values[t]
            self.eng.set_penalty(t, np_)

# ----------------------------------------------------------------------------- worker
STOP = False
def _stop(*_):
    global STOP; STOP = True

def run(args):
    global STOP
    signal.signal(signal.SIGTERM, _stop); signal.signal(signal.SIGINT, _stop)
    out = Path(args.output); out.mkdir(parents=True, exist_ok=True)
    shared = Path(args.shared) if args.shared else None
    if shared: shared.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    start = time.monotonic(); deadline = start + args.seconds
    iteration = 0
    def clock():
        """the search clock: wall-clock seconds, or (--clock iters) the iteration count, which makes a single-worker run
        without a shared pool fully deterministic for a given seed (the engine is exact integer arithmetic)"""
        return time.monotonic() if args.clock == "time" else float(iteration)
    log = (out / "events.jsonl").open("a", buffering=1)
    def event(kind, **kw):
        rec = dict(kw); rec["event"] = kind; rec["t"] = round(time.monotonic() - start, 1)
        log.write(json.dumps(rec, sort_keys=True) + "\n")
        if args.verbose: print(json.dumps(rec, sort_keys=True), flush=True)

    if PROB is None: setup(args.problem)
    eng = qtn.Engine()
    heights = load_heights(args.anchor)
    eng.set_heights(heights); st = eng.load()
    facet_fid = PROB.fid(args.facet) if args.facet not in (None, "", "-1", -1) else -1
    obj = Objective(eng, facet_fid, parse_range(args.mask), parse_range(args.region), args.mask_weight, args.allow_missing)
    target = None; dis_fibres = [None]; dis_winners = [None]
    if args.target:
        target = load_target(args.target); eng.set_target(target)
        print(f"target graph {args.target}: distance {NF - eng.agree} fibres", flush=True)
    TW = int(round(4 * args.target_weight))
    def cur_energy():
        """search energy of the current state: 4 per defect + penalties (+ target-weight per disagreeing fibre)"""
        e = 4 * obj.excess + eng.penalty_energy
        return e + TW * (NF - eng.agree) if target is not None else e
    if st != 0 or obj.missing != 0:
        raise SystemExit(f"anchor invalid: status {st} missing {obj.missing}" + ("" if args.allow_missing else " (a regular anchor with missing targets needs --allow-missing W)"))
    if args.allow_missing and eng.missing:
        print(f"repair mode: the anchor has {eng.missing} missing targets (weight {args.allow_missing} defects each)", flush=True)
    anchor_info = {"path": str(Path(args.anchor).resolve()), "sha256": sha256(args.anchor), "score": int(obj.excess), "facet": str(args.facet), "mask": args.mask, "region": args.region}
    # conditioning: compact & rescale so heights sit around 2^60 with wide gaps
    def condition(mode=0, seed=None):
        eng.centre(seed if seed is not None else rng.getrandbits(62) or 1, mode)
        while eng.height_bits > 44 and eng.try_halve(): pass
        eng.normalize()
        b = eng.height_bits
        if b < 60: eng.scale_up(60 - b)
    condition(0)
    best = int(obj.excess); best_hash = eng.hash
    best_total = int(eng.excess)
    best_path = None
    # region stages: [(mask ranges, region ranges), ...]; a pure masked job (no repair, no weight) keeps masked units in the pool
    stages = []
    if args.regions:
        for part in str(args.regions).split(";"):
            m, r = part.split("/"); stages.append((parse_range(m), parse_range(r)))
    elif args.mask:
        stages.append((parse_range(args.mask), parse_range(args.region)))
    pure_masked = bool(obj.facet and not obj.w and not args.then_repair)
    def pscore(): return int(obj.excess) if (pure_masked or (args.allow_missing and eng.missing)) else int(eng.excess)     # score units of the shared pool
    pen = Penalties(eng, obj)
    tabu = collections.deque(maxlen=args.tabu)
    tabu.append(eng.hash); tabu_set = {eng.hash}
    def tabu_add(h):
        if len(tabu) == tabu.maxlen:
            old = tabu[0]
            # rebuild set lazily (cheap enough at this size)
        tabu.append(h)
        if len(tabu) == tabu.maxlen and len(tabu_set) > tabu.maxlen + 512:
            tabu_set.clear(); tabu_set.update(tabu)
        tabu_set.add(h)
    hot = []; hot_moves = -100
    moves = iteration = scans = chambers = bumps = 0
    # --stats: one record per decrease of the best excess, three histograms, and file writes that do not depend on the clock
    ST = None
    if args.stats:
        import collections as _co
        ST = dict(rows=[], w_best=eng.winners(), w_cur=None, c_best=eng.counts(), mv=0, sc=0, ch=0, path=0, it=0,
                  h_rank=_co.Counter(), h_rays=_co.Counter(), h_flip=_co.Counter(), kinds=_co.Counter(), best_h=None, written_hash=None)
        ST["w_cur"] = ST["w_best"].copy()
        def _bucket(x):
            return int(x) if x <= 8 else (16 if x <= 16 else 32 if x <= 32 else 64 if x <= 64 else 128 if x <= 128 else 256 if x <= 256 else 1024 if x <= 1024 else 99999)
    plateau_seen = set()   # distinct graph hashes visited at the incumbent score
    last_improve_t = clock(); last_ckpt = clock(); last_status = 0.0
    last_adopt_check = clock(); adopted = 0; recentres = 0; sweeps = 0
    verify_jobs = []
    last_formal = [clock() + rng.random() * 60]
    last_target = [clock() + rng.random() * 20]
    last_deposit = [clock() + rng.random() * 60]
    last_write = [0.0]
    last_restart = [clock()]
    phase = ["A" if (args.then_repair and obj.facet and not obj.w) else "B"]   # A: solve the masked region privately, then B: repair
    event("loaded", score=best, anchor=anchor_info, bits=eng.height_bits, seed=args.seed, mode=args.mode, phase=phase[0])

    POOL_WINDOW = int(os.environ.get("QTN_POOL_WINDOW", 8)); VERIFY_MAX = int(os.environ.get("QTN_VERIFY_MAX", 150))
    disposable = [None]      # this worker's last BEST file that was not near the frontier (removed on the next write)
    def write_best():
        """Write the improved state. The shared pool only receives states within POOL_WINDOW of the global best, and a
        worker's previous far-from-frontier file is removed (job 65636 wrote 140k pool files in an hour without this)."""
        nonlocal best_path
        cur = None
        if shared:
            bj = shared / "BEST.json"
            try:
                cur = read_json(bj) if bj.exists() else None
            except Exception:
                cur = None
        sc = pscore()
        gb = int(cur["score"]) if cur else sc
        global_improvement = cur is None or cur["score"] > sc
        near = global_improvement or sc <= gb + POOL_WINDOW
        payload = candidate_payload(eng, anchor_info, {"promotions": moves, "seed": args.seed, "worker": args.label, "facet": str(args.facet), "objective": int(obj.excess), "masked_excess": int(eng.mexcess) if (args.mask or args.regions) else None, "total_excess": int(eng.excess), "total_missing": int(eng.missing), "phase": phase[0]})
        name = f"BEST_SCORE{sc}_{moves:07d}.candidate.json.gz"
        path = out / name
        atomic_json(path, payload)
        if disposable[0] is not None and disposable[0] != path:
            try: disposable[0].unlink()
            except Exception: pass
        disposable[0] = path                     # keep only this worker's latest state file: the pool holds every state that matters (a night of ten workers once left several GB of BEST files)
        best_path = path
        rec = {"score": sc, "path": str(path), "sha256": sha256(path), "hash": f"{eng.hash:016x}", "t": round(time.monotonic() - start, 1), "worker": args.label}
        atomic_json(out / "BEST.json", rec)
        if shared and near and phase[0] != "A" and eng.missing == 0:
            sp = shared / f"SCORE{sc:04d}_{eng.hash:016x}.candidate.json.gz"
            if not sp.exists(): atomic_json(sp, payload)
            if global_improvement:
                try: cur2 = read_json(shared / "BEST.json"); still = int(cur2["score"]) > sc
                except Exception: still = True
                if still: atomic_json(shared / "BEST.json", dict(rec, path=str(sp)))
        if args.verifier and not pure_masked and int(eng.excess) <= VERIFY_MAX and (global_improvement or not args.verify_global_only):
            vpath = path.with_name(path.name.replace(".candidate.json.gz", ".verification.json"))
            if args.verify_async:
                proc = subprocess.Popen([sys.executable, "-B", str(args.verifier), "--input", str(path), "--output", str(vpath)],
                                        stdout=open(str(vpath) + ".log", "w"), stderr=subprocess.STDOUT,
                                        env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1"))
                verify_jobs.append((proc, path, vpath))
            else:
                rep = independent_verify(path, vpath, args.verifier)
                event("independent_verification", status=rep.get("status") if rep else None, path=str(path))
        return rec

    def checkpoint():
        atomic_json(out / "CHECKPOINT.json.gz", {"heights": [int(x) for x in eng.heights()], "score": int(obj.excess), "best": best,
                                                  "moves": moves, "iteration": iteration, "penalties": sorted(pen.values.items()),
                                                  "seed": args.seed, "t": round(time.monotonic() - start, 1)})

    def status():
        atomic_json(out / "STATUS.json", {"best": best if pure_masked else best_total, "objective_best": best, "current": int(obj.excess) if pure_masked else int(eng.excess), "moves": moves, "iteration": iteration, "scans": scans,
                                          "chambers": chambers, "bumps": bumps, "penalized": len(pen.values), "bits": eng.height_bits,
                                          "adopted": adopted, "recentres": recentres, "sweeps": sweeps, "t": round(time.monotonic() - start, 1),
                                          "since_improve": round(time.monotonic() - last_improve_t, 1), "pid": os.getpid(), "label": args.label, "formal": formal_stats, "plateau_distinct": len(plateau_seen), "best_hash": f"{best_hash:016x}", "total_excess": int(eng.excess), "total_missing": int(eng.missing), "phase": phase[0], "masked_excess": int(eng.mexcess) if (args.mask or args.regions) else None, "stage": stage[0], "mask": [list(m) for m in mask_union], "target_distance": (NF - eng.agree) if target is not None else None, "target_lane": target_stats})

    def refresh_hot():
        nonlocal hot, hot_moves
        if obj.excess > args.bulk_threshold:      # far from the frontier: uniform sampling, no defect enumeration
            hot = []; hot_moves = moves; return
        d = obj.defects()
        hot = [v for carriers in d for c in carriers for v in c]
        hot_moves = moves
        if target is not None:
            w = eng.winners().astype(np.int64); dis_fibres[0] = np.flatnonzero(w != target); dis_winners[0] = w

    frozen = set()
    if args.freeze_file:
        frozen = set(int(v) for v in read_json(args.freeze_file))
    if obj.facet:
        frozen |= set(range(N)) - set(obj.vertices)
    free_vertices = [v for v in range(N) if v not in frozen]
    def target_direction():
        """a ray that makes one disagreeing fibre adopt its target pair: lower the target pair's heights, optionally
        raise the current winner's"""
        D = dis_fibres[0]
        if D is None or len(D) == 0: return None
        f = int(D[rng.randrange(len(D))]); w = dis_winners[0]
        c, d = eng.pair(int(target[f])); a, b = eng.pair(int(w[f]))
        coef = {}
        for v in (c, d):
            if v not in frozen: coef[v] = -1
        if rng.random() < 0.5:
            for v in (a, b):
                if v not in frozen and v not in coef: coef[v] = 1
        return tuple(sorted(coef.items())) if coef else None
    def make_directions(batch):
        seen = set()
        hot_free = [v for v in hot if v not in frozen] if frozen else hot
        while len(seen) < batch:
            if target is not None and rng.random() < args.target_prob:
                td = target_direction()
                if td is not None: seen.add(td); continue
            k = 1 if rng.random() < args.single_prob else rng.choice((2, 2, 3, 4))
            vs = set()
            while len(vs) < k:
                vs.add(rng.choice(hot_free) if hot_free and rng.random() < args.hot_prob else rng.choice(free_vertices))
            seen.add(tuple(sorted((v, rng.choice((-1, 1))) for v in vs)))
        dirs = list(seen); rng.shuffle(dirs); return dirs

    def evaluate(dirs, energy_now, ceiling, first_improve=True):
        """scan directions; return chosen (verts, coefs, rank, ex, energy, hash) or None"""
        nonlocal scans, chambers
        choice = None
        for d in dirs:
            if STOP or (args.clock == 'time' and time.monotonic() >= deadline): break
            vs = [v for v, _ in d]; cs = [c for _, c in d]
            ex, mi, hs, stop, pe, ag = obj.scan(vs, cs, args.walls)
            scans += 1; chambers += len(ex)
            if len(ex) == 0: continue
            ok = (mi == 0) & (ex <= ceiling)
            if not ok.any(): continue
            en = 4 * ex + pe
            if target is not None: en = en + TW * (NF - ag)   # 4 energy units = one defect
            idx = np.flatnonzero(ok)
            # strict true improvement
            j = idx[np.argmin(ex[idx])]
            if ex[j] < best:
                return (vs, cs, int(j) + 1, int(ex[j]), int(en[j]), int(hs[j]), True)
            # best non-tabu energy
            order = idx[np.lexsort((ex[idx], en[idx]))]
            for j in order:
                j = int(j)
                if int(en[j]) > energy_now: break
                if int(hs[j]) in tabu_set: continue
                cand = (vs, cs, j + 1, int(ex[j]), int(en[j]), int(hs[j]), False)
                if choice is None or (cand[4], cand[3]) < (choice[4], choice[3]): choice = cand
                break
            if choice is not None and choice[4] < energy_now and first_improve:
                return choice
        return choice

    def commit(choice):
        nonlocal moves
        vs, cs, rank, ex, en, hsh, _ = choice
        rc = eng.commit(vs, cs, rank)
        if rc != 0:
            event("commit_failed", rc=rc, verts=vs, coefs=cs, rank=rank); return False
        if obj.excess != ex or eng.hash != hsh or cur_energy() != en:
            raise RuntimeError(f"scan/commit mismatch: {obj.excess} vs {ex}")
        moves += 1; tabu_add(eng.hash)
        if obj.excess <= best and len(plateau_seen) < 2_000_000: plateau_seen.add(eng.hash)
        return True

    import re as _re
    _pool_re = _re.compile(r"^[A-Z]+(\d{4,})_([0-9a-f]{16})")
    def pool_files():
        """(score, path, hash) for every candidate in the shared pool (SCORE/PLATEAU/SEED files)."""
        out = []
        for p in shared.glob("*.candidate.json.gz"):
            m = _pool_re.match(p.name)
            if m: out.append((int(m.group(1)), p, m.group(2)))
        return out
    def adoption_counts():
        c = collections.Counter()
        f = shared / "adoptions.log"
        if f.exists():
            try:
                for line in f.read_text().splitlines(): c[line.strip()] += 1
            except Exception: pass
        return c
    def global_best_score():
        try: return int(read_json(shared / "BEST.json")["score"])
        except Exception: return best
    def deposit(force=False):
        """Deposit the current state into the pool if it is near the frontier and new."""
        if not shared or eng.missing != 0 or phase[0] == "A": return False
        gb = global_best_score()
        if pscore() > gb + args.deposit_window and not force: return False
        hx = f"{eng.hash:016x}"
        if any(h == hx for _, _, h in pool_files()): return False
        if len(list(shared.glob("PLATEAU*.candidate.json.gz"))) >= args.pool_max: return False
        payload = candidate_payload(eng, anchor_info, {"promotions": moves, "seed": args.seed, "worker": args.label, "deposit": True, "facet": str(args.facet), "objective": int(obj.excess), "total_excess": int(eng.excess), "total_missing": int(eng.missing), "phase": phase[0]})
        atomic_json(shared / f"PLATEAU{pscore():04d}_{hx}.candidate.json.gz", payload)
        event("deposited", score=int(obj.excess))
        return True
    def maybe_adopt(force=False, prefer_recentred=False):
        """Pool adoption: when stalled, draw a near-frontier state from the shared pool, weighted towards
        better scores and away from states many workers already adopted (keeps the node diverse).
        prefer_recentred: take a RECENTRED state (a near-frontier graph at the Chebyshev centre of its height cone,
        written by the node's re-centring lane) not yet used by this worker, lowest score first."""
        nonlocal adopted, best, best_hash, best_path, last_improve_t, best_total
        if not shared or not force or phase[0] == "A": return False
        gb = global_best_score()
        # a RECENTRED file is a new *position* for a graph; a worker stuck on that graph takes it once, with priority —
        # measured on a 1,594 state: the raw position gave 1,594 → 1,592 in 8 min, the re-centred one 1,594 → 1,555
        mine = {f"{eng.hash:016x}", f"{best_hash:016x}"}
        fresh = [(s, p, h) for s, p, h in pool_files() if p.name.startswith("RECENTRED") and h in mine and str(p) not in used_recentred]
        if not fresh and prefer_recentred:
            # a re-centred graph a little behind the frontier is still the better start: the position effect
            # (5-7x in defects per minute at ~1,600) outweighs a dozen points of score; drawn like an ordinary
            # adoption (better scores and less-crowded graphs preferred) so that the node does not collapse onto one
            fresh = sorted((s, p, h) for s, p, h in pool_files() if p.name.startswith("RECENTRED") and s <= gb + args.adopt_window + args.recentre_window and str(p) not in used_recentred)[:4]
            if not fresh: return False
            counts = adoption_counts()
            pool = fresh; weights = [2.0 ** (-(s - gb) / 1.5) / (1.0 + counts.get(h, 0) / 2.0) for s, p, h in fresh]
        elif fresh:
            pool = fresh; weights = [1.0] * len(fresh)
        else:
            pool = [(s, p, h) for s, p, h in pool_files() if s <= gb + args.adopt_window and h not in mine and not p.name.startswith("RECENTRED")]
            if not pool: return False
            counts = adoption_counts()
            weights = [2.0 ** (-(s - gb) / 1.5) / (1.0 + counts.get(h, 0) / 4.0) for s, p, h in pool]
        counts = adoption_counts()
        s, p, h = rng.choices(pool, weights=weights, k=1)[0]
        if p.name.startswith("RECENTRED"): used_recentred.add(str(p))
        deposit()   # keep the lineage we are leaving
        try:
            hs = load_heights(p)
        except Exception as e:
            event("adopt_failed", error=str(e)); return False
        backup = eng.heights()
        eng.set_heights(hs); st = eng.load()
        if st != 0 or eng.missing != 0 or pscore() != s:
            event("adopt_rejected", status=st, excess=int(obj.excess), path=str(p)); eng.set_heights(backup); eng.load()
            for tt, pv in pen.values.items(): eng.set_penalty(tt, pv)
            return False
        for tt, pv in pen.values.items(): eng.set_penalty(tt, pv)
        condition(1)
        best = int(obj.excess); best_total = min(best_total, int(eng.excess)); best_hash = eng.hash; best_path = p; adopted += 1; last_improve_t = clock()
        pen.decay(4); refresh_hot(); tabu_add(eng.hash)
        try:
            with (shared / "adoptions.log").open("a") as f: f.write(h + "\n")
        except Exception: pass
        event("adopted", score=best, path=p.name, pool=len(pool), crowd=counts.get(h, 0))
        return True
    used_recentred = set()
    def recentred_copy(hash_hex):
        """the lane's re-centred heights of the graph with this hash, if present and not yet used"""
        if not shared: return None
        for p in shared.glob(f"RECENTRED*_{hash_hex}*.candidate.json.gz"):
            if str(p) not in used_recentred:
                return p
        return None
    def take_recentred():
        """after --stall-recentre seconds without improvement: continue the incumbent graph from the lane's re-centred
        heights (same graph, Chebyshev-centre position), once per file"""
        nonlocal recentres
        rc = recentred_copy(f"{best_hash:016x}")
        if rc is None: return False
        used_recentred.add(str(rc))
        try: hs = load_heights(rc)
        except Exception as e:
            event("recentred_failed", error=str(e)); return False
        backup = eng.heights()
        eng.set_heights(hs); st = eng.load()
        if st != 0 or eng.missing != 0 or eng.hash != best_hash:
            event("recentred_rejected", status=st, path=rc.name); eng.set_heights(backup); eng.load()
            for tt, pv in pen.values.items(): eng.set_penalty(tt, pv)
            return False
        for tt, pv in pen.values.items(): eng.set_penalty(tt, pv)
        condition(1); pen.decay(2); refresh_hot(); recentres += 1
        event("recentred_position", score=int(obj.excess), path=rc.name)
        return True
    def heights_backup(): return eng.heights()

    formal_stats = {"scans": 0, "improving_flips": 0, "realized": 0, "lp_calls": 0}
    def formal_lane():
        """Exhaustive test for an improving *adjacent* chamber: formal single flips with dex<0, dmi==0,
        realized by a local LP (heights of the flip's vertices, then their neighbourhood)."""
        if not HAVE_LP: return False
        formal_stats["scans"] += 1
        res, _ = eng.formal_scan(maxdmi=0)
        if len(res) == 0: return False
        w = eng.winners().astype(np.int64); h = eng.heights()
        cands = sorted((int(r[2]), int(r[0]), int(r[1])) for r in res)   # most negative first
        formal_stats["improving_flips"] += len(cands)
        for dex, f, q in cands[:6]:
            a, b = eng.pair(int(w[f])); c, d = eng.pair(q)
            w2 = w.copy(); w2[f] = q
            formal_stats["lp_calls"] += 1
            ok, newh = LP.realize_local(w2, h, [a, b, c, d])
            if not ok:
                # second attempt: free the common neighbours of the four vertices first (bounded size keeps
                # the LP's constraint set, and the worker's transient memory, small)
                R = {a, b, c, d}
                cnt = collections.Counter()
                for v in (a, b, c, d):
                    for u in range(N):
                        if eng.adjacent(v, u): cnt[u] += 1
                for u, _ in cnt.most_common(args.formal_neighbourhood): R.add(u)
                formal_stats["lp_calls"] += 1
                ok, newh = LP.realize_local(w2, h, sorted(R))
            if ok:
                eng.set_heights(newh); st = eng.load()
                if st == 0 and eng.missing == 0 and np.array_equal(eng.winners().astype(np.int64), w2):
                    formal_stats["realized"] += 1
                    event("formal_jump", dex=dex, flip=[[a, b], [c, d]], score=int(obj.excess))
                    # penalties are reset onto the new counts by reload: re-apply stored values
                    for t, pv in pen.values.items(): eng.set_penalty(t, pv)
                    condition(1)
                    return True
                eng.set_heights(h); eng.load()
                for t, pv in pen.values.items(): eng.set_penalty(t, pv)
        return False

    target_stats = {"calls": 0, "lp_calls": 0, "realized": 0, "accepted": 0}
    def target_lane():
        """Block move towards the target graph: flip a small random set of disagreeing fibres to their target pairs
        at once, realised by the local LP (the pairs' vertices, then their neighbourhood); accepted when the exact
        score does not rise. This is the local-search analogue of a MILP-CEGAR block step (search_on_pairs.blocksat)."""
        nonlocal best, best_hash, last_improve_t, best_total
        if not HAVE_LP or target is None: return False
        D = dis_fibres[0]
        if D is None or len(D) == 0: return False
        target_stats["calls"] += 1
        w = eng.winners().astype(np.int64); h = eng.heights(); s1 = int(obj.excess)
        for attempt in range(args.target_attempts):
            k = rng.randint(1, args.target_block)
            fs = [int(f) for f in rng.sample([int(x) for x in D], min(k, len(D)))]
            w2 = w.copy(); R = set()
            for f in fs:
                w2[f] = int(target[f]); c, d = eng.pair(int(target[f])); a, b = eng.pair(int(w[f])); R |= {a, b, c, d}
            R -= frozen
            if not R: continue
            target_stats["lp_calls"] += 1
            ok, newh = LP.realize_local(w2, h, sorted(R))
            if not ok:
                cnt = collections.Counter()
                for v in list(R):
                    for u in range(N):
                        if eng.adjacent(v, u) and u not in frozen: cnt[u] += 1
                for u, _ in cnt.most_common(args.formal_neighbourhood): R.add(u)
                target_stats["lp_calls"] += 1
                ok, newh = LP.realize_local(w2, h, sorted(R))
            if not ok: continue
            eng.set_heights(newh); st = eng.load()
            if st == 0 and eng.missing == 0 and np.array_equal(eng.winners().astype(np.int64), w2):
                target_stats["realized"] += 1
                s2 = int(obj.excess)
                if s2 <= s1:
                    target_stats["accepted"] += 1
                    for t, pv in pen.values.items(): eng.set_penalty(t, pv)
                    condition(1); refresh_hot(); tabu_add(eng.hash)
                    event("target_block", fibres=len(fs), score_before=s1, score=s2, distance=int(NF - eng.agree))
                    if s2 < best: best = s2; best_hash = eng.hash; last_improve_t = clock()
                    if int(eng.excess) < best_total: best_total = int(eng.excess)
                    return True
            eng.set_heights(h); eng.load()
            for t, pv in pen.values.items(): eng.set_penalty(t, pv)
        return False

    # ------------------------------------------------------------------ main loop
    stage = [-1]; mask_union = []
    solved_masks = []            # masks of the regions solved to 0 (kept at weight --repair-weight afterwards)
    tried_masks = set()          # masks of the regions attempted by this worker (solved or abandoned)
    auto_max = [args.auto_max]   # adaptive cap: halved after every region that could not be solved in time
    phase_A_start_masked = [0]
    obj_T = PROB.FVAL
    def reset_search_state():
        nonlocal best, best_hash, last_improve_t, energy_now
        for t in list(pen.values): eng.set_penalty(t, 0)
        pen.values.clear(); pen.obj = obj
        tabu.clear(); tabu_set.clear(); plateau_seen.clear()
        best = int(obj.excess); best_hash = eng.hash; last_improve_t = clock()
        refresh_hot(); energy_now = cur_energy()
    def set_frozen(vertices):
        nonlocal frozen, free_vertices
        frozen = set(int(v) for v in read_json(args.freeze_file)) if args.freeze_file else set()
        frozen |= set(range(N)) - set(vertices)
        free_vertices = [v for v in range(N) if v not in frozen]
    def enter_phase_A(k):
        """Solve region k (its mask joins the union; the objective is the union's masked excess, so regions solved
        earlier are kept), moving only region k's points. Private: no pool traffic until the region is solved."""
        nonlocal obj
        m, r = stages[k]; stage[0] = k
        # the union = the regions solved so far + this one (an abandoned region leaves the union again: weighting an
        # unsolved region's hundreds of defects by --repair-weight distorted the whole night of 2026-10-05/06)
        mask_union[:] = list(solved_masks)
        for x in m:
            if tuple(x) not in mask_union: mask_union.append(tuple(x))
            tried_masks.add(tuple(x))
        obj = Objective(eng, -1, list(mask_union), r, 0)
        set_frozen(obj.vertices); phase[0] = "A"; reset_search_state(); phase_start[0] = clock()
        phase_A_start_masked[0] = int(obj.excess)
        event("phase_A", stage=k, mask=[list(x) for x in mask_union], region=[list(x) for x in (r or [])], masked=int(obj.excess), total=int(eng.excess), free_vertices=len(free_vertices))
        status()
    def enter_phase_B():
        """Repair: the full objective, all points free with the union's defects weighted (repair_weight > 0), or the
        current region's points frozen (repair_weight 0)."""
        nonlocal obj
        if args.repair_weight > 0 and mask_union:
            obj = Objective(eng, -1, list(mask_union), None, args.repair_weight)
        else:
            obj = Objective(eng, -1, None, None, 0, args.allow_missing)
            if mask_union: eng.set_fmasks(PROB.rows(list(mask_union)))      # keep the mask set for reporting
            else: eng.clear_mask()
            if args.repair_weight == 0:                                       # hard freeze of the solved region
                r = stages[stage[0]][1] if 0 <= stage[0] < len(stages) else None
                if r: obj.vertices = [v for v in range(N) if not any(lo <= obj_T[v, c] <= hi for c, lo, hi in r)]
        set_frozen(obj.vertices); phase[0] = "B"; reset_search_state(); phase_start[0] = clock()
        event("phase_B", stage=stage[0], total=int(eng.excess), masked=int(eng.mexcess), moves=moves, free_vertices=len(free_vertices))
        status()
    def next_auto_region():
        """Pick the region (facet: targets on it; chimney top: targets with functional value >= 3*max - 3; wall slice)
        holding the most defects of the current state that is not yet in the mask union; None when nothing holds at
        least --auto-min defects."""
        d = eng.defects()
        if not d: return None
        have = set(mask_union) | tried_masks; bestc = None
        for name, cnt, mask, region in PROB.defect_table(d):
            if tuple(mask[0]) in have or cnt < args.auto_min or cnt > auto_max[0]: continue
            # a facet (a lower-dimensional problem of its own) is preferred to a chimney top of the same size: from a
            # 3,110 state the x13 facet (269 defects) was solved in 160 s and the repair beat the plain descent, while
            # the x13 chimney top (686 defects) of a 2,298 state crawled; the campaign's chimney solves (107–111
            # defects at the 125/180 states, tops outnumbering facets by ~2:1) still win under the 0.6 factor
            weight = cnt if name.endswith("=0") else args.top_weight * cnt
            if bestc is None or weight > bestc[0]: bestc = (weight, name, mask, region, cnt)
        if bestc is None: return None
        event("auto_region", name=bestc[1], defects=bestc[4], mask=PROB.range_str(bestc[2]), region=PROB.range_str(bestc[3]))
        return (bestc[2], bestc[3])
    window = [clock(), best]      # start of the current stall window and the best at that time
    rc_window = [clock(), best]   # the same for the position refresh (--stall-recentre)
    phase_start = [clock()]       # (both before the first phase change: enter_phase_A/B update them)
    if args.then_repair and stages:
        enter_phase_A(0)
        window[0] = clock(); window[1] = best
    elif args.mask:
        mask_union.extend(tuple(x) for x in parse_range(args.mask))
    refresh_hot()
    energy_now = cur_energy()
    def stalled():
        """no improvement for --stall-region seconds, or less than max(--stall-min-gain, 2 %) of the objective gained
        over the last --stall-region seconds: a descent that still improves every few seconds but at a trickle is
        stalled for the purpose of region-first (measured: from 3,110 a facet solved and repaired beat the plain
        descent that was still gaining 0.3 defects/s)"""
        now = clock()
        if now - last_improve_t > args.stall_region: return True
        if now - window[0] > args.stall_region:
            slow = (window[1] - best) < max(args.stall_min_gain, 0.02 * best)
            window[0] = now; window[1] = best
            return slow
        return False
    while not STOP and (time.monotonic() < deadline if args.clock == 'time' else iteration < args.max_iters) and (best > 0 or phase[0] == "A"):
        if phase[0] == "A" and (best == 0 or stalled() or (args.region_max_seconds and clock() - phase_start[0] > args.region_max_seconds)):
            m_cur, _ = stages[stage[0]]
            if best > 0:
                event("phase_A_abandoned", stage=stage[0], masked=int(obj.excess), seconds=round(clock() - phase_start[0]), auto_max=auto_max[0])
                mask_union[:] = list(solved_masks)                       # the unsolved region is not weighted
                auto_max[0] = max(args.auto_min, min(auto_max[0], phase_A_start_masked[0] // 2))
            else:
                for x in m_cur:
                    if tuple(x) not in solved_masks: solved_masks.append(tuple(x))
                event("region_solved", stage=stage[0], seconds=round(clock() - phase_start[0]))
            enter_phase_B(); window[0] = clock(); window[1] = best; continue
        if phase[0] == "B" and args.then_repair and stalled():
            nxt = stage[0] + 1
            if nxt >= len(stages) and args.auto_regions:
                r = next_auto_region()
                if r: stages.append(r)
            if nxt < len(stages):
                enter_phase_A(nxt); window[0] = clock(); window[1] = best; continue
            last_improve_t = clock(); window[0] = clock(); window[1] = best      # nothing left to solve: keep repairing
        iteration += 1
        if moves - hot_moves >= 24 or not hot: refresh_hot()
        if args.full_every and iteration % args.full_every == 0:
            dirs = [((v, s),) for v in free_vertices for s in (-1, 1)]; rng.shuffle(dirs); sweeps += 1
        else:
            dirs = make_directions(args.batch)
        energy_now = cur_energy()
        ceiling = best + args.escape
        _sc0 = scans
        choice = evaluate(dirs, energy_now, ceiling)
        if ST is not None: ST["h_rays"][_bucket(scans - _sc0)] += 1
        if choice is not None and not STOP:
            before = int(obj.excess)
            if commit(choice):
                tot = int(eng.excess)
                if ST is not None:
                    _w = eng.winners(); _fl = int((_w != ST["w_cur"]).sum()); ST["w_cur"] = _w; ST["path"] += _fl
                    ST["h_flip"][_bucket(_fl)] += 1; ST["h_rank"][_bucket(choice[2])] += 1
                    ST["kinds"]["lower" if obj.excess < before else "equal" if obj.excess == before else "higher"] += 1
                    if obj.excess < best:
                        _c = eng.counts()
                        ST["rows"].append(dict(it=iteration, mv=moves, e=int(obj.excess), de=int(best - obj.excess), cones=moves - ST["mv"], rays=scans - ST["sc"],
                                               evals=chambers - ST["ch"], its=iteration - ST["it"], rank=int(choice[2]), k=len(choice[0]), d2=int((_w != ST["w_best"]).sum()),
                                               path=ST["path"], c3=(int((_c != ST["c_best"]).sum()) if _c is not None else None)))
                        ST["w_best"] = _w.copy(); ST["c_best"] = _c; ST["mv"] = moves; ST["sc"] = scans; ST["ch"] = chambers; ST["it"] = iteration; ST["path"] = 0
                        ST["best_h"] = eng.heights()
                if obj.excess < best or (not pure_masked and tot < best_total):
                    if obj.excess < best: best = int(obj.excess); best_hash = eng.hash
                    if tot < best_total: best_total = tot
                    last_improve_t = clock()
                    # write the state at most every 15 s while improvements are frequent (thousands of defects), always
                    # below 300 (each write costs ~1 s: the 193,260 edges)
                    if best < 300 or (ST is None and time.monotonic() - last_write[0] > (15 if best <= args.bulk_threshold else 60)):
                        last_write[0] = time.monotonic()
                        rec = write_best(); checkpoint()
                        event("improved", score=best, total=tot, phase=phase[0], moves=moves, path=rec["path"] if rec else None, t_since_start=round(time.monotonic() - start, 1))
                elif args.verbose and moves % 50 == 0:
                    event("move", before=before, score=int(obj.excess), energy=choice[4], moves=moves, rank=choice[2], k=len(choice[0]))
                # height management
                if eng.height_bits > 100:
                    condition(0); event("compacted", bits=eng.height_bits)
                if args.recentre_every and moves % args.recentre_every == 0:
                    condition(1); recentres += 1
                    if ST is not None: ST["rows"].append(dict(ev="centre", it=iteration, mv=moves))
        if (choice is None or iteration % args.penalty_every == 0) and obj.excess <= args.bulk_threshold:
            n = pen.bump() if args.mode == "guided" else 0; bumps += 1
        # formal lane: exhaustive adjacent-improvement test every formal_every seconds
        now = clock()
        if args.formal_every and now - last_formal[0] > args.formal_every and eng.missing == 0 and obj.excess <= best + 2:
            last_formal[0] = now
            if formal_lane():
                moves += 1; tabu_add(eng.hash)
                if obj.excess < best:
                    best = int(obj.excess); best_hash = eng.hash; last_improve_t = clock(); best_total = min(best_total, int(eng.excess))
                    rec = write_best(); checkpoint()
                    event("improved", score=best, moves=moves, path=rec["path"] if rec else None, source="formal_lane")
        if target is not None and args.target_lane_every and now - last_target[0] > args.target_lane_every:
            last_target[0] = now
            if target_lane():
                moves += 1
                if obj.excess <= best:
                    rec = write_best(); checkpoint()
                    event("improved", score=best, total=int(eng.excess), moves=moves, path=rec["path"] if rec else None, source="target_lane")
        # adoption / stall handling
        if shared and now - last_adopt_check > 60:
            last_adopt_check = now
            if now - last_deposit[0] > args.deposit_every:
                last_deposit[0] = now; deposit()
            # position refresh: after --stall-recentre seconds without improvement, or with less than --stall-min-gain
            # defects gained in that time, continue from a re-centred position (own graph if the lane has it, else the
            # lowest re-centred pool state)
            slow = False
            if args.stall_recentre and now - rc_window[0] >= args.stall_recentre:
                slow = (rc_window[1] - best) < args.stall_min_gain
                rc_window[0] = now; rc_window[1] = best
            if args.stall_recentre and (slow or now - last_improve_t > args.stall_recentre) and (take_recentred() or maybe_adopt(force=True, prefer_recentred=True)):
                last_improve_t = clock(); rc_window[0] = clock(); rc_window[1] = best   # a new position: its own window
            else:
                maybe_adopt(force=(now - last_improve_t > args.stall_adopt))
        if args.stall_restart and now - max(last_improve_t, last_restart[0]) > args.stall_restart:
            # return to the incumbent (own best) from a fresh random position with decayed penalties
            src = best_path if best_path is not None else args.anchor
            rc = recentred_copy(f"{best_hash:016x}")
            if rc is not None: src = rc; used_recentred.add(str(rc))
            eng.set_heights(load_heights(src)); st = eng.load()
            if st != 0: raise RuntimeError("incumbent reload failed")
            for tt, pv in pen.values.items(): eng.set_penalty(tt, pv)
            condition(1); pen.decay(2); refresh_hot(); recentres += 1; last_restart[0] = now   # does not reset the adoption clock
            event("stall_restart", score=int(obj.excess), recentred=rc is not None)
        if now - last_ckpt > args.checkpoint_seconds: checkpoint(); last_ckpt = now
        if now - last_status > 30:
            status(); last_status = now
            for proc, path, vpath in list(verify_jobs):
                if proc.poll() is not None:
                    verify_jobs.remove((proc, path, vpath))
                    try: rep = read_json(vpath); st = rep.get("status")
                    except Exception: st = f"failed rc={proc.returncode}"
                    event("independent_verification", status=st, path=str(path))
    # finish
    for proc, path, vpath in verify_jobs:
        try: proc.wait(timeout=900)
        except Exception: proc.kill()
        try: rep = read_json(vpath); st = rep.get("status")
        except Exception: st = "failed"
        event("independent_verification", status=st, path=str(path))
    if ST is not None:
        # the state file of the best graph, written whatever the clock did (above 300 the improvements are not written one by one)
        if ST["best_h"] is not None and (best_path is None or f"SCORE{best}_" not in str(best_path)):
            eng.set_heights(ST["best_h"])
            if eng.load() != 0 or int(obj.excess) != best: raise RuntimeError("--stats: the best heights do not reload to the best graph")
            write_best()
        with (out / "stats.jsonl").open("w") as _f:
            for _r in ST["rows"]: _f.write(json.dumps(_r, separators=(",", ":")) + "\n")
        atomic_json(out / "STATS.json", {"start": int(anchor_info.get("score", -1)) if isinstance(anchor_info, dict) else None, "best": best, "iterations": iteration,
                                         "moves": moves, "rays": scans, "cones_evaluated": chambers, "sweeps": sweeps, "coordinate_centrings": recentres, "decreases": sum(1 for _r in ST["rows"] if "e" in _r),
                                         "moves_by_kind": dict(ST["kinds"]), "cones_along_ray": {str(k): v for k, v in sorted(ST["h_rank"].items())},
                                         "rays_per_iteration": {str(k): v for k, v in sorted(ST["h_rays"].items())},
                                         "fibres_changed_per_move": {str(k): v for k, v in sorted(ST["h_flip"].items())}})
    checkpoint(); status()
    chk = eng.check()
    event("finished", best=best, current=int(obj.excess), moves=moves, iterations=iteration, scans=scans, chambers=chambers, engine_check=chk,
          seconds=round(time.monotonic() - start, 1))
    atomic_json(out / "SUMMARY.json", {"best": best, "best_path": str(best_path) if best_path else None, "current": int(obj.excess), "moves": moves,
                                        "iterations": iteration, "scans": scans, "chambers": chambers, "engine_check": chk,
                                        "seconds": round(time.monotonic() - start, 1), "adopted": adopted, "label": args.label})
    log.close()

def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--problem", default=os.environ.get("QTN_PROBLEM"), help="problem JSON (points, facets, walls); default $QTN_PROBLEM")
    p.add_argument("--anchor", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--shared", default=None, help="shared directory for best-state exchange between workers")
    p.add_argument("--label", default="w0")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--seconds", type=float, default=3600)
    p.add_argument("--walls", type=int, default=64)
    p.add_argument("--batch", type=int, default=64)
    p.add_argument("--escape", type=int, default=12)
    p.add_argument("--penalty-every", type=int, default=8)
    p.add_argument("--full-every", type=int, default=48)
    p.add_argument("--single-prob", type=float, default=0.7)
    p.add_argument("--hot-prob", type=float, default=0.8)
    p.add_argument("--tabu", type=int, default=8192)
    p.add_argument("--recentre-every", type=int, default=200, help="random re-centring every k moves (0 off)")
    p.add_argument("--adopt-margin", type=int, default=2, help="(unused in pool adoption; kept for compatibility)")
    p.add_argument("--adopt-window", type=int, default=2, help="pool adoption draws from states within this many points of the global best")
    p.add_argument("--deposit-every", type=float, default=900, help="seconds between plateau deposits into the shared pool")
    p.add_argument("--deposit-window", type=int, default=2, help="deposit only states within this many points of the global best")
    p.add_argument("--pool-max", type=int, default=600, help="maximum number of PLATEAU files in the pool")
    p.add_argument("--stall-adopt", type=float, default=1800, help="after this many seconds without improvement adopt any strictly better shared best")
    p.add_argument("--stall-restart", type=float, default=0, help="after this many seconds without improvement return to own best (0 off)")
    p.add_argument("--stall-recentre", type=float, default=300, help="after this many seconds without improvement (or with fewer than --stall-min-gain defects gained) continue from a re-centred position: the incumbent's own, when the node lane has written it, else the lowest re-centred pool state within --recentre-window above the global best (0 off)")
    p.add_argument("--recentre-window", type=int, default=12, help="how far above the global best (beyond --adopt-window) a re-centred pool state may be to be taken as a new position")
    p.add_argument("--checkpoint-seconds", type=float, default=600)
    p.add_argument("--mode", choices=["guided", "plain"], default="guided")
    p.add_argument("--formal-every", type=float, default=120, help="seconds between exhaustive formal-flip + LP adjacent-improvement tests (0 off)")
    p.add_argument("--formal-neighbourhood", type=int, default=120, help="extra free vertices (most shared neighbours) in the second LP attempt")
    p.add_argument("--verifier", default=None, help="path to the project's independent verifier script")
    p.add_argument("--verify-async", action="store_true")
    p.add_argument("--verify-global-only", action="store_true", help="run the independent verifier only for improvements of the shared best")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--freeze-file", default=None, help="JSON list of vertices whose heights must not move")
    p.add_argument("--facet", default=-1, help="facet mode: functional label (F<i>, C<i>, W<i>); objective = defects of the targets with value 0, moves on the points with value 0")
    p.add_argument("--mask", default=None, help="masked objective LABEL:LO-HI: count only targets whose functional value (summed over the three points) lies in [LO,HI]")
    p.add_argument("--region", default=None, help="move only the points whose functional value lies in [LO,HI] (LABEL:LO-HI); default with --mask: all points")
    p.add_argument("--mask-weight", type=int, default=0, help="with --mask: objective = total excess + W * masked excess (soft freeze of a solved region); 0 = masked excess only")
    p.add_argument("--then-repair", action="store_true", help="region-first: after the masked objective reaches 0, switch to the full objective (phase B) in the same worker")
    p.add_argument("--repair-weight", type=int, default=0, help="phase B: 0 = region points frozen; W > 0 = all points free, objective total + W * masked")
    p.add_argument("--regions", default=None, help="region stages 'MASK/REGION;MASK/REGION;...' (each MASK/REGION a LABEL:LO-HI list); with --then-repair, solved one after another, each after the repair stalls --stall-region seconds")
    p.add_argument("--stall-region", type=float, default=2700, help="seconds without improvement (or with less than --stall-min-gain / 2 %% of the objective gained) before the next region stage (or before an unsolved region is abandoned)")
    p.add_argument("--stall-min-gain", type=float, default=10, help="a window of --stall-region seconds that gains fewer defects than this (and than 2 %% of the objective) counts as a stall")
    p.add_argument("--auto-regions", action="store_true", help="after the listed stages: pick the next region (facet, chimney top or wall slice with most defects) automatically")
    p.add_argument("--auto-min", type=int, default=3, help="minimum defects in a region for the automatic choice")
    p.add_argument("--auto-max", type=int, default=150, help="maximum defects in a region for the automatic choice (halved after every region the worker could not solve within --region-max-seconds): a 269-defect facet of a 3,110 state was solved in 160 s, but at 1,594 and below regions of 170-300 defects were never solved in 600 s and a 500+ one wrecks the rest; the campaign's chimney solves had 53-111 defects")
    p.add_argument("--top-weight", type=float, default=0.6, help="automatic choice: a chimney top's defect count is weighted by this against a facet's")
    p.add_argument("--region-max-seconds", type=float, default=600, help="abandon a region that is not solved within this many seconds and repair (0 = only the stall criterion)")
    p.add_argument("--stats", action="store_true", help="write stats.jsonl (one record per decrease of the best excess: cones entered, rays tried, cones evaluated, "
                   "distance to the previous best graph) and STATS.json; state files are then written without regard to the clock (with --clock iters the run repeats exactly)")
    p.add_argument("--clock", default="time", choices=["time", "iters"], help="stall clocks in wall-clock seconds (default) or iterations (deterministic single-worker runs)")
    p.add_argument("--max-iters", type=int, default=10**9, help="with --clock iters: stop after this many iterations")
    p.add_argument("--target", default=None, help="guidance graph (a file with selected_edges_by_offdiagonal_fiber, e.g. a certified flag triangulation): energy adds target-weight per disagreeing fibre and rays that flip disagreeing fibres to the target pair are proposed")
    p.add_argument("--target-weight", type=float, default=0.5, help="energy per disagreeing fibre, in defects (default 0.5)")
    p.add_argument("--target-prob", type=float, default=0.5, help="fraction of proposed rays aimed at a disagreeing fibre")
    p.add_argument("--target-lane-every", type=float, default=20, help="seconds between LP block moves towards the target (0 off)")
    p.add_argument("--target-block", type=int, default=6, help="maximum number of disagreeing fibres flipped in one LP block move")
    p.add_argument("--target-attempts", type=int, default=3, help="block attempts per lane call")
    p.add_argument("--bulk-threshold", type=int, default=100000, help="above this excess: uniform sampling and no penalties (bulk mode for ~2·10^5 random anchors; the guided mode now handles thousands of defects, since qt_defects is a single pass over the graph)")
    p.add_argument("--allow-missing", type=int, default=0, help="repair mode: accept an anchor with missing cubic targets and count each as this many defects in the objective (0 = off; the pool only ever receives states with missing 0)")
    return p

if __name__ == "__main__":
    run(parser().parse_args())
