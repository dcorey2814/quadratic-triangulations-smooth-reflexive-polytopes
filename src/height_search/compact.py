#!/usr/bin/env python3
"""Small integer heights for a regular state: keep the winner graph, minimise the largest |height| (LP with cutting
planes over the fibre constraints), then scale and round until the engine reproduces the winners exactly with the
requested minimum gap.

    python3 compact.py --problem P.json --input CAND.json.gz --output SMALL.candidate.json.gz [--gap 2]
"""
import argparse, json, time
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
import qtn, problem, search, lp_realize as LP


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--problem", required=True); ap.add_argument("--input", required=True); ap.add_argument("--output", required=True)
    ap.add_argument("--gap", type=int, default=2, help="minimum gap between a winner and its runner-up (integer heights)")
    ap.add_argument("--rounds", type=int, default=40)
    args = ap.parse_args()
    PROB = search.setup(args.problem); eng = qtn.Engine()
    eng.set_heights(search.load_heights(args.input)); st = eng.load()
    assert st == 0, f"load status {st}"
    score, missing, hash0 = int(eng.excess), int(eng.missing), eng.hash
    w = eng.winners().astype(np.int64); N = qtn.N; NF = qtn.NF
    LP.static(); PA, PB, FS, PF = LP.PA, LP.PB, LP.FS, LP.PF
    print(f"{PROB.name}: score {score} missing {missing} height bits {eng.height_bits}", flush=True)
    # constraints: for every fibre f and every non-winner pair q in f: h[a_q]+h[b_q] - h[a_w]-h[b_w] >= 1   (unit gap; scaled later)
    active = set()
    h = np.array([float(x) for x in eng.heights()]); h /= max(1.0, np.abs(h).max())
    for rnd in range(args.rounds):
        slack, runner, single = LP.verify(h, w)
        viol = np.flatnonzero((~single) & (slack < 1 - 1e-9))
        if rnd > 0 and len(viol) == 0: break
        add = runner[~single] if rnd == 0 else runner[viol]
        active.update(int(x) for x in add)
        rows = np.fromiter(active, dtype=np.int64); m = len(rows); ww = w[PF[rows]]
        data = []; ri = []; ci = []
        for coef, idx in ((-1, PA[rows]), (-1, PB[rows]), (1, PA[ww]), (1, PB[ww])):
            data.append(np.full(m, coef, dtype=float)); ri.append(np.arange(m)); ci.append(idx)
        # rows: -(h_q - h_w) <= -1 ; plus |h_v| <= M  ->  h_v - M <= 0, -h_v - M <= 0
        A1 = sp.csr_matrix((np.concatenate(data), (np.concatenate(ri), np.concatenate(ci))), shape=(m, N + 1)); A1.sum_duplicates()
        I = sp.identity(N, format="csr"); Mcol = sp.csr_matrix(-np.ones((N, 1)))
        A2 = sp.hstack([I, Mcol]); A3 = sp.hstack([-I, Mcol])
        A = sp.vstack([A1, A2, A3]).tocsr(); b = np.concatenate([-np.ones(m), np.zeros(2 * N)])
        c = np.zeros(N + 1); c[N] = 1.0
        t0 = time.time()
        res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * N + [(0, None)], method="highs", options={"presolve": True, "time_limit": 900})
        print(f" round {rnd}: {m} fibre rows, violated {len(viol)}: LP status {res.status}, max|h| = {res.fun if res.status == 0 else None} ({time.time() - t0:.1f}s)", flush=True)
        if res.status != 0: raise SystemExit("LP failed")
        h = res.x[:N]
    # scale & round: the LP heights have unit gaps; integer heights need gap >= args.gap after rounding (rounding error <= 2)
    for scale in (args.gap + 2, 2 * args.gap + 4, 4 * args.gap + 8, 16, 64, 256, 1024, 4096):
        hi = [int(round(x * scale)) for x in h]
        eng.set_heights(hi); st = eng.load()
        gb, c4 = eng.min_gap_bits()
        ok = st == 0 and np.array_equal(eng.winners().astype(np.int64), w)
        # exact minimum gap
        if ok:
            hh = np.array(hi, dtype=np.int64); sl, runner, single = LP.verify(hh.astype(float), w); mg = int(sl[~single].min())
        else: mg = None
        print(f" scale {scale}: status {st} same winners {ok} min gap {mg} max|h| {max(abs(x) for x in hi)}", flush=True)
        if ok and mg >= args.gap: break
    else:
        raise SystemExit("could not round to integer heights with the requested gap")
    assert int(eng.excess) == score and int(eng.missing) == missing and eng.hash == hash0
    anchor = {"path": args.input, "sha256": search.sha256(args.input), "score": score, "method": "compact.py (LP min max|h|, gap %d)" % args.gap}
    search.atomic_json(args.output, search.candidate_payload(eng, anchor, {"min_gap": mg, "max_abs_height": max(abs(x) for x in hi)}))
    print(f"written {args.output}: max|h| {max(abs(x) for x in hi)}, min gap {mg}, score {score}", flush=True)


if __name__ == "__main__":
    main()
