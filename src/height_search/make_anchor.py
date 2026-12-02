#!/usr/bin/env python3
"""Starting states for qtn without any triangulation software: quadratic heights folded along the walls.

    python3 make_anchor.py --problem P.terminal.json --output ANCHOR_DIR [--count 8] [--seed 1]

qtn needs a starting height vector whose state loads with no ties, every square winning, and
missing = 0 (every lattice point of 3P has a cubic carrier and no winner crosses a wall).  It does
not need to be a unimodular triangulation: the search works on the score (the cubic duplicate
excess) and only score 0 certifies.  This script builds such states directly:

    h(x) = Q(x) * 2^44  +  M * sum_w |w(x)|  +  noise(x),

  * Q(x) = x^T A x with a random positive definite integer form A = B^T B + I (B entries in
    -3..3; --form euclid uses A = I).  Strict convexity makes every square win, and the fibre
    winners are the "shortest" decompositions in the metric A (a Delaunay-type subdivision);
  * the fold M * |w(x)| (M above the whole range of the other terms) makes a pair whose ends lie
    strictly on opposite sides of a wall lose against any pair of its fibre that does not cross it;
  * noise: 40 random bits per point, far below 2^44, breaks every tie.

Every state is loaded into the exact engine; those with missing > 0 (or ties) are skipped, and each
anchor written is the lowest-score state of --pick draws.  On the
dimension-6 terminals of F.9D.f16.0624421 / 0094856 / 0094268 every draw had missing = 0, with
starting scores 3,300-12,000 (the regular unimodular triangulations recorded with the chains: 283-8,473).  Each draw is an independent
starting triangulation, so runs from them explore basins unrelated to the RUT lineage; and states
that have no RUT at all (the package's own dimension-6 projected states of the last two cases) can be searched.

Files: <output>/qf<seed>-<k>_S<score>.anchor.json (qtn candidate schema, gzip-free JSON).
"""
import argparse, json, random, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import qtn, search  # noqa: E402


def quadratic_fold_heights(points, walls, rng, form="random"):
    D = len(points[0])
    if form == "euclid":
        A = [[1 if i == j else 0 for j in range(D)] for i in range(D)]
    else:
        B = [[rng.randint(-3, 3) for _ in range(D)] for _ in range(D)]
        A = [[sum(B[k][i] * B[k][j] for k in range(D)) + (1 if i == j else 0) for j in range(D)] for i in range(D)]
    q = [sum(A[i][j] * x[i] * x[j] for i in range(D) for j in range(D)) for x in points]
    fold = [sum(abs(w[0] + sum(w[i + 1] * x[i] for i in range(D))) for w in walls) for x in points]
    base = [qi * 2 ** 44 + rng.getrandbits(40) for qi in q]
    M = 4 * (max(base) - min(base) + 1)
    return [base[i] + M * fold[i] for i in range(len(points))], A


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--problem", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--count", type=int, default=8)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--form", choices=("random", "euclid"), default="random")
    ap.add_argument("--pick", type=int, default=8, help="each anchor is the lowest-score valid state of this many draws")
    ap.add_argument("--max-tries", type=int, default=0, help="give up after this many draws (default 4 * count * pick)")
    args = ap.parse_args(argv)
    PROB = search.setup(args.problem)
    eng = qtn.Engine()
    points = [[int(v) for v in r] for r in PROB.points]
    walls = [[int(v) for v in w] for w in PROB.walls]
    out = Path(args.output); out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    written, tries = [], 0
    limit = args.max_tries or 4 * args.count * args.pick
    while len(written) < args.count and tries < limit:
        best = None
        for _ in range(args.pick):
            if tries >= limit: break
            tries += 1
            h, A = quadratic_fold_heights(points, walls, rng, args.form)
            eng.set_heights(h); st = eng.load()
            if st != 0 or eng.missing != 0:
                print(f"draw {tries}: status {st} missing {eng.missing if st == 0 else '-'} (skipped)", flush=True)
                continue
            if best is None or int(eng.excess) < best[0]:
                best = (int(eng.excess), h, A, tries)
        if best is None:
            continue
        score, h, A, draw = best
        eng.set_heights(h); assert eng.load() == 0 and int(eng.excess) == score
        path = out / f"qf{args.seed}-{len(written)}_S{score}.anchor.json"
        anchor = {"method": "make_anchor.py quadratic+wall fold", "form": A, "seed": args.seed, "draw": draw,
                  "pick": args.pick}
        search.atomic_json(path, search.candidate_payload(eng, anchor))
        written.append((score, str(path)))
        print(f"anchor {len(written)}: score {score} (best of {args.pick} draws) -> {path.name}", flush=True)
    print(json.dumps({"problem": PROB.name, "points": qtn.N, "walls": len(walls), "written": len(written),
                      "draws": tries, "scores": sorted(s for s, _ in written)}), flush=True)
    return 0 if written else 1


if __name__ == "__main__":
    sys.exit(main())
