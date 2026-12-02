#!/usr/bin/env python3
"""Which method lowers the cubic excess fastest, at which excess?   (T(3,5), from Berggren's triangulation)

Every trial starts from a state (integer height + its minimum height graph) that a descent from Berggren's
triangulation produced, runs ONE method on ONE core for the same wall-clock time, and records the best
excess reached.  No graph from the September campaign is used anywhere: the auxiliary graph of Algorithm
3.10 is built from the current G_h.

  collect   copy snapshots out of a run_node.py or repro_run.py run (one per excess level)      -> OUT/snapshots/
  run       run the trials (resumable: finished trials are skipped)               -> OUT/trials/, OUT/results.jsonl
  report    table of start -> end and excess removed per hour                     -> OUT/RESULTS.md

Methods (paper, version 10):
  rays        Section 3.4, rays only: src/height_search/search.py, one worker, no pool, no LP
  rays+lpN    the same, with the LP recentering of Section 3.4 every N minutes (the LP's time is counted)
  repair      the SAT proposals alone (no auxiliary graph):  search_on_pairs pairs --aux-max-excess -1
  alg310      Algorithm 3.11, auxiliary graph built from G_h at any excess:  search_on_pairs pairs --aux-max-excess 10^9

Typical use, from the repository root, with the Python that has numpy, scipy, highspy, python-sat:
  $QT_PYTHON transportation/t35/bench.py collect runs/t35_berggren --out runs/t35_bench
  $QT_PYTHON transportation/t35/bench.py run     --out runs/t35_bench --seconds 900 --jobs 6
  $QT_PYTHON transportation/t35/bench.py report  --out runs/t35_bench
"""
import argparse, glob, gzip, json, os, re, shutil, signal, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
QTN = ROOT / "src" / "height_search"
PAIR = ROOT / "src" / "search_on_pairs"
SCORE_RE = re.compile(r"SCORE(\d+)_")
DEFAULT_LEVELS = "16000,8000,4000,2000,1000,500,250,125,60,30"
DEFAULT_METHODS = "rays,rays+lp2,rays+lp5,rays+lp10,repair,alg310"
# variants of the ray search (options of src/height_search/search.py; its defaults: --escape 12 --single-prob 0.7 --hot-prob 0.8 --walls 64 --mode guided)
VARIANTS = {
    "rays-esc30": ["--escape", "30"],            # cones up to 30 above the best excess may be entered (default 12)
    "rays-esc60": ["--escape", "60"],
    "rays-esc120": ["--escape", "120"],
    "rays-multi": ["--single-prob", "0.3"],      # 70 % of the rays change several heights (default 30 %)
    "rays-cold": ["--hot-prob", "0.3"],          # 70 % of the rays start away from the duplicated cubic fibres (default 20 %)
    "rays-far": ["--walls", "256"],              # follow a ray through up to 256 cones (default 64)
    "rays-plain": ["--mode", "plain"],           # no penalties on revisited cubic fibres
}


def log(msg):
    print(time.strftime("%H:%M:%S ") + msg, flush=True)


def env():
    e = dict(os.environ)
    e["PYTHONPATH"] = os.pathsep.join([str(PAIR), str(QTN)] + ([e["PYTHONPATH"]] if e.get("PYTHONPATH") else []))
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        e[k] = "1"                                   # one core per trial
    return e


def file_score(path):
    """Excess recorded in a candidate file (falls back to the file name)."""
    try:
        with gzip.open(path, "rt") as f:
            d = json.load(f)
        for k in ("total_excess", "objective"):
            if isinstance(d.get(k), int):
                return d[k]
        d3 = d.get("degree_three") or {}
        for k in ("duplicate_excess", "excess"):
            if isinstance(d3.get(k), int):
                return d3[k]
    except Exception:
        pass
    m = SCORE_RE.search(Path(path).name)
    return int(m.group(1)) if m else None


# ---------------------------------------------------------------- collect
def pool_states(run):
    """(score, path) of every state a repro_run.py / run_node.py run left behind."""
    pats = ["round*/descent/shared/SCORE*.candidate.json.gz", "round*/descent/best/*SCORE*.candidate.json.gz",
            "round*/descent/w*/BEST_SCORE*.candidate.json.gz", "round*/endgame/STEP*_SCORE*.candidate.json.gz",
            "shared/SCORE*.candidate.json.gz", "seed/anchor.candidate.json.gz"]
    out = []
    for pat in pats:
        for p in glob.glob(str(Path(run) / pat)):
            if Path(p).name.startswith("._"):
                continue
            m = SCORE_RE.search(Path(p).name)
            s = int(m.group(1)) if m else file_score(p)
            if s is not None:
                out.append((s, p))
    return sorted(set(out))


def collect_once(run, levels, snap):
    states = pool_states(run)
    have = {int(SCORE_RE.search(p.name).group(1)) for p in snap.glob("SCORE*.candidate.json.gz")}
    new = []
    for lv in levels:
        below = [(s, p) for s, p in states if lv // 2 < s <= lv]      # the highest state at or below the level
        if not below:
            continue
        s, p = max(below)
        if any(lv // 2 < h <= lv for h in have):
            continue
        dst = snap / f"SCORE{s:05d}_L{lv}.candidate.json.gz"
        shutil.copyfile(p, dst)
        have.add(s); new.append((lv, s))
    return new, (min(s for s, _ in states) if states else None)


def cmd_collect(a):
    snap = Path(a.out) / "snapshots"; snap.mkdir(parents=True, exist_ok=True)
    levels = [int(x) for x in a.levels.split(",")]
    prob = Path(a.run) / "problem.json"
    if prob.exists() and not (Path(a.out) / "problem.json").exists():
        shutil.copyfile(prob, Path(a.out) / "problem.json")
    while True:
        new, best = collect_once(a.run, levels, snap)
        for lv, s in new:
            log(f"snapshot for level {lv}: excess {s}")
        if not a.watch:
            break
        if best is not None and best <= min(levels) // 2:
            break
        time.sleep(a.watch)
    names = sorted(p.name for p in snap.glob("SCORE*.candidate.json.gz"))
    log(f"{len(names)} snapshots in {snap}: " + ", ".join(n.split('_')[0] for n in names))


# ---------------------------------------------------------------- run
def rss_gb(pid):
    """Resident memory of a process group leader and its children, in GB (ps works on macOS and Linux)."""
    try:
        out = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True, text=True).stdout
        rows = [tuple(int(x) for x in ln.split()) for ln in out.splitlines() if len(ln.split()) == 3]
        kids = {pid}
        for _ in range(4):
            kids |= {p for p, pp, _ in rows if pp in kids}
        return sum(r for p, _, r in rows if p in kids) / 1048576.0
    except Exception:
        return 0.0


def run_proc(cmd, cwd, logf, seconds, max_gb, poll, on_poll):
    """Run cmd for at most `seconds` (hard), killing it above max_gb.  Returns (status, peak_gb)."""
    t0 = time.time(); peak = 0.0
    with open(logf, "ab") as lf:
        p = subprocess.Popen(cmd, cwd=cwd, env=env(), stdout=lf, stderr=subprocess.STDOUT, start_new_session=True)
        status = "ok"
        while p.poll() is None:
            time.sleep(poll)
            g = rss_gb(p.pid); peak = max(peak, g)
            on_poll()
            if g > max_gb:
                status = "memory"
            elif time.time() - t0 > seconds:
                status = "time"
            else:
                continue
            try: os.killpg(p.pid, signal.SIGTERM)
            except Exception: pass
            try: p.wait(20)
            except Exception:
                try: os.killpg(p.pid, signal.SIGKILL)
                except Exception: pass
                p.wait()
            break
        if status == "ok" and p.returncode not in (0, None):
            status = f"exit {p.returncode}"
    on_poll()
    return status, round(peak, 2)


def best_file(d, pattern):
    """(score, path) of the lowest-score file matching SCORE<digits> in directory d."""
    best = None
    for p in Path(d).glob(pattern):
        m = re.search(r"SCORE(\d+)", p.name)
        if m and (best is None or int(m.group(1)) < best[0]):
            best = (int(m.group(1)), p)
    return best


def trial(a, snap, method, seed):
    start = int(SCORE_RE.search(snap.name).group(1))
    tag = f"{snap.name.split('.')[0]}__{method}__s{seed}"
    tdir = Path(a.out) / "trials" / tag
    done = tdir / "RESULT.json"
    if done.exists():
        return json.loads(done.read_text())
    if tdir.exists():
        shutil.rmtree(tdir, ignore_errors=True)
    tdir.mkdir(parents=True, exist_ok=True)
    prob = str(Path(a.problem).resolve()); py = sys.executable; logf = tdir / "log.txt"
    T = a.seconds; t0 = time.time(); series = [(0.0, start)]; state = {"best": start, "path": str(snap.resolve()), "file_score": start}
    notes = {"lp_seconds": 0.0, "lp_calls": 0, "peak_gb": 0.0}

    def note(score, path=None):
        if score is not None and score < state["best"]:
            state["best"] = score; series.append((round(time.time() - t0, 1), score))
            if path: state["path"] = str(path)

    def rays(anchor, out, secs, sd=None):
        def poll():
            try: note(int(json.loads((out / "STATUS.json").read_text())["best"]))
            except Exception: pass
        cmd = [py, "search.py", "--problem", prob, "--anchor", str(anchor), "--output", str(out), "--seconds", str(int(secs)),
               "--seed", str(seed if sd is None else sd), "--formal-every", "0"] + VARIANTS.get(method.split("+lp")[0], [])
        st, pk = run_proc(cmd, str(QTN), logf, secs + 90, a.max_gb, a.poll, poll)
        notes["peak_gb"] = max(notes["peak_gb"], pk)
        b = best_file(out, "BEST_SCORE*.candidate.json.gz")
        if b:
            note(b[0], b[1])
            if b[0] < state["file_score"]:                  # the polls record scores only, and the worker writes its state
                state["file_score"] = b[0]; state["path"] = str(b[1])   # files a little behind them: keep the best file
        return st, (b[1] if b and b[0] <= state["best"] else None)

    def lp(anchor, out, secs):
        t = time.time()
        cmd = [py, "-m", "search_on_pairs", "recentre", prob, str(anchor), "--out", str(out), "--seconds", str(int(secs))]
        st, pk = run_proc(cmd, str(tdir), logf, secs + 120, a.max_gb, a.poll, lambda: None)
        notes["lp_seconds"] += time.time() - t; notes["lp_calls"] += 1; notes["peak_gb"] = max(notes["peak_gb"], pk)
        return st == "ok" and Path(out).exists()

    def pairsearch(aux_max):
        out = tdir / "pair"
        def poll():
            b = best_file(out, "STEP*_SCORE*.candidate.json.gz")
            if b: note(b[0], b[1])
        cmd = [py, "-m", "search_on_pairs", "pairs", prob, str(snap.resolve()), "--out", str(out), "--seconds", str(int(T)),
               "--aux-max-excess", str(aux_max), "--max-released", str(a.max_released),
               "--recentre-seconds", str(int(max(900, a.lp_seconds)))]
        if aux_max > 0:
            cmd += ["--aux-seconds", str(int(a.aux_seconds))]
        st, pk = run_proc(cmd, str(tdir), logf, T + 180, a.max_gb, a.poll, poll)
        notes["peak_gb"] = max(notes["peak_gb"], pk)
        try:
            s = json.loads((out / "SUMMARY.json").read_text())
            notes["pair_summary"] = {k: v for k, v in s.items() if isinstance(v, (int, float, str, bool)) or k in ("excess_history", "counts", "seconds")}
        except Exception:
            pass
        text = logf.read_text(errors="replace") if logf.exists() else ""
        m = re.findall(r"P3: auxiliary graph built from G_h, delta = (\d+)", text)
        notes["aux_built"] = len(m); notes["aux_delta"] = [int(x) for x in m][:8]
        m = re.search(r"P3: no auxiliary graph (.*)", text)
        notes["aux_failure"] = m.group(1)[:200] if m else None
        notes["repairs_tested"] = len(re.findall(r"P5 joint repair", text))
        notes["repairs_refuted"] = len(re.findall(r"P5 joint repair.*INFEASIBLE", text))
        notes["adoptions_tested"] = len(re.findall(r"P5 (?!joint repair)", text))
        return "ok" if st == "exit 2" else st       # pairsearch exits 2 when it ends without a certificate

    if method == "rays" or method in VARIANTS:
        status, _ = rays(snap.resolve(), tdir / "rays", T)
    elif "+lp" in method and method.split("+lp")[0] in (["rays"] + list(VARIANTS)):     # rays+lp10, rays-esc60+lp10, ...
        every = float(method.split("+lp")[1]) * 60.0
        status = "ok"; k = 0; anchor = snap.resolve(); centred = None
        while T - (time.time() - t0) > 45:
            k += 1; left = T - (time.time() - t0)
            if centred != state["path"]:                    # a new best graph (or the start): recentre it
                rc = tdir / f"recentred{k:03d}.candidate.json.gz"
                if lp(state["path"], rc, min(a.lp_seconds, max(30, left - 30))):
                    anchor = rc
                else:
                    anchor = state["path"]                  # LP failed or timed out: continue from the raw height
                centred = state["path"]
            # no better graph since the last LP: same recentred height, other rays (the LP would return the same point)
            left = T - (time.time() - t0)
            if left < 20: break
            st, _ = rays(anchor, tdir / f"rays{k:03d}", min(every, left), seed * 1000 + k)
            if st not in ("ok", "time"): status = st; break
    elif method == "repair":
        status = pairsearch(-1)
    elif method == "alg310":
        status = pairsearch(10**9)
    else:
        raise SystemExit(f"unknown method {method}")

    el = time.time() - t0
    res = dict(snapshot=snap.name, start=start, method=method, seed=seed, seconds=round(el, 1), budget=T, end=state["best"],
               removed=start - state["best"], per_hour=round((start - state["best"]) * 3600.0 / T, 1),
               status=status, series=series, best_path=state["path"], **notes)
    done.write_text(json.dumps(res, indent=1))
    with open(Path(a.out) / "results.jsonl", "a") as f:
        f.write(json.dumps(res) + "\n")
    log(f"{start:>6} {method:<10} s{seed}: -> {state['best']}  ({res['removed']} removed, {res['per_hour']}/h, {status}, peak {notes['peak_gb']} GB)")
    return res


def cmd_run(a):
    out = Path(a.out); snaps = sorted((out / "snapshots").glob("SCORE*.candidate.json.gz"), reverse=True)
    if a.problem is None:
        a.problem = str(out / "problem.json")
    if not Path(a.problem).exists():
        raise SystemExit(f"no problem file at {a.problem} (give --problem, or run `collect` on a run directory)")
    if not (QTN / "libqtn.so").exists():
        raise SystemExit("src/height_search/libqtn.so is missing: cd src/height_search && cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c")
    try:
        subprocess.run([sys.executable, "-c", "import numpy, scipy, highspy, pysat, search_on_pairs"], env=env(), check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        raise SystemExit("this Python lacks numpy/scipy/highspy/python-sat (run with $QT_PYTHON):\n" + e.stderr.decode()[-400:])
    methods = a.methods.split(",")
    if a.redo:
        old = [d for d in (out / "trials").glob("*") if d.name.split("__")[1].startswith(a.redo)]
        for d in old: shutil.rmtree(d, ignore_errors=True)
        log(f"--redo {a.redo}: {len(old)} finished trials discarded")
    lo, hi = a.min_excess, a.max_excess
    snaps = [s for s in snaps if lo <= int(SCORE_RE.search(s.name).group(1)) <= hi]
    jobs = []
    for s in snaps:
        e = int(SCORE_RE.search(s.name).group(1))
        for m in methods:
            if m in ("repair", "alg310") and e > a.pair_max_excess:
                continue
            for seed in range(1, a.seeds + 1):
                if seed > 1 and m in ("repair", "alg310"):
                    continue                             # deterministic given the state
                jobs.append((s, m, seed))
    log(f"{len(jobs)} trials of {a.seconds} s on {a.jobs} cores: about {len(jobs) * (a.seconds + 60) / a.jobs / 3600:.1f} h")
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        list(ex.map(lambda j: trial(a, *j), jobs))
    cmd_report(a)


# ---------------------------------------------------------------- report
def cmd_report(a):
    out = Path(a.out); res = [json.loads(p.read_text()) for p in sorted((out / "trials").glob("*/RESULT.json"))]
    if not res:
        log("no finished trials"); return
    methods = [m for m in DEFAULT_METHODS.split(",") if any(r["method"] == m for r in res)]
    methods += sorted({r["method"] for r in res} - set(methods))
    starts = sorted({r["start"] for r in res}, reverse=True)
    T = sorted({r["budget"] for r in res})
    lines = ["# T(3,5): excess removed by each method from states of a descent from Berggren's triangulation", "",
             f"One core per trial, {', '.join(str(int(t)) for t in T)} s each.  Entry: excess at the end (excess removed per hour); with several seeds, the mean.",
             "`mem` = stopped above the memory limit, `exit n` = the program failed (see the trial's log.txt).", "",
             "| start | " + " | ".join(methods) + " | best |", "|---:|" + "---:|" * (len(methods) + 1)]
    for s in starts:
        cells = []; rate = {}
        for m in methods:
            rs = [r for r in res if r["start"] == s and r["method"] == m]
            if not rs:
                cells.append("–"); continue
            end = sum(r["end"] for r in rs) / len(rs); ph = sum(r["per_hour"] for r in rs) / len(rs); rate[m] = ph
            flag = {"memory": " mem", "ok": "", "time": ""}.get(rs[0]["status"], " " + rs[0]["status"])
            cells.append(f"{end:.0f} ({ph:.0f}/h){flag}")
        best = max(rate, key=rate.get) if rate and max(rate.values()) > 0 else "none"
        lines.append(f"| {s} | " + " | ".join(cells) + f" | {best} |")
    pr = [r for r in res if r["method"] in ("repair", "alg310")]
    if pr:
        lines += ["", "## the SAT proposals and Algorithm 3.11 in detail", "",
                  "| start | method | end | status | peak GB | auxiliary graphs built (distance) | joint repairs tested | refuted by a dependence | adoption proposals tested |", "|---:|---|---:|---|---:|---|---:|---:|---:|"]
        for r in sorted(pr, key=lambda r: (-r["start"], r["method"])):
            lines.append(f"| {r['start']} | {r['method']} | {r['end']} | {r['status']} | {r['peak_gb']} | {r.get('aux_built', '')} {r.get('aux_delta') or ''} | {r.get('repairs_tested', '')} | {r.get('repairs_refuted', '')} | {r.get('adoptions_tested', '')} |")
    lp = [r for r in res if "+lp" in r["method"]]
    if lp:
        lines += ["", "## Cost of the recentering", "", "| start | method | LP calls | LP seconds | share of the trial |", "|---:|---|---:|---:|---:|"]
        for r in sorted(lp, key=lambda r: (-r["start"], r["method"], r["seed"])):
            lines.append(f"| {r['start']} | {r['method']} s{r['seed']} | {r['lp_calls']} | {r['lp_seconds']:.0f} | {100 * r['lp_seconds'] / max(r['seconds'], 1):.0f} % |")
    (out / "RESULTS.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines)); log(f"written: {out / 'RESULTS.md'}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("collect"); p.add_argument("run", help="a run directory"); p.add_argument("--out", required=True)
    p.add_argument("--levels", default=DEFAULT_LEVELS, help="one snapshot per level: the highest state with level/2 < excess <= level")
    p.add_argument("--watch", type=float, default=0, help="keep collecting every this many seconds while the run goes on")
    p.set_defaults(f=cmd_collect)
    p = sub.add_parser("run"); p.add_argument("--out", required=True); p.add_argument("--problem", default=None)
    p.add_argument("--seconds", type=float, default=900, help="wall-clock time of every trial")
    p.add_argument("--jobs", type=int, default=4, help="trials run at the same time (one core each)")
    p.add_argument("--methods", default=DEFAULT_METHODS); p.add_argument("--seeds", type=int, default=1, help="seeds per ray trial")
    p.add_argument("--min-excess", type=int, default=0); p.add_argument("--max-excess", type=int, default=10**9)
    p.add_argument("--pair-max-excess", type=int, default=2000, help="the SAT proposals and Algorithm 3.11 are tried only from snapshots at or below this excess")
    p.add_argument("--max-gb", type=float, default=12.0, help="a trial using more memory than this is stopped and marked `mem`")
    p.add_argument("--max-released", type=int, default=12000, help="largest SAT instance of the SAT proposals and Algorithm 3.11, in released fibres (program default 4000)")
    p.add_argument("--lp-seconds", type=float, default=600, help="time limit of one recentering LP")
    p.add_argument("--aux-seconds", type=float, default=2400, help="alg310: time limit of one SAT round of the search for an auxiliary graph "
                   "(at excess 80 it needed about 1,300 s on two cloud cores; give the trial at least twice this)")
    p.add_argument("--poll", type=float, default=5.0)
    p.add_argument("--redo", default=None, help="discard the finished trials whose method starts with this (e.g. rays+lp) and run them again")
    p.set_defaults(f=cmd_run)
    p = sub.add_parser("report"); p.add_argument("--out", required=True); p.set_defaults(f=cmd_report)
    a = ap.parse_args()
    a.out = str(Path(a.out).resolve())                 # the trials run in other working directories
    a.f(a)


if __name__ == "__main__":
    main()
