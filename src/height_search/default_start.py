#!/usr/bin/env python3
"""The default starting height of Section 3.3 (Lemma 3.7), as integer heights.

    python3 src/height_search/default_start.py PROBLEM.json --out START.candidate.json

The starting graph G_h is computed exactly as src/projection/CarrierSAT.jl (`seed_carriers`) computes it: in every degree-two
fibre, among the pairs crossing no imposed hyperplane, the pair of least

        primary(a) + primary(b),     primary(a) = L * sum_j |H_j(a)| + |a|^2,   L = 1 + 2 (max |a|^2 - min |a|^2),

ties broken by the secondary heights -2^i (i the index of the point in the problem file), i.e. by the pair
whose larger index is largest.  Lemma 3.7 says that a small generic perturbation of `primary` realizes this
selection; here the perturbation is found by a small linear programme over the tied pairs only:

        heights  h = K * primary + x,   x >= 0 integral,   x(q) - x(selected) >= 1 for every tied pair q,

with K larger than twice the largest x, and the result is replayed exactly (every fibre's unique least pair is
the seed's).  The output is a candidate file of src/height_search (`regular_height_vector`, the seed's edges) with the
number of tied fibres; it fails (exit 2) if some fibre has only crossing pairs — then no unimodular
triangulation refines the imposed subdivision.
"""
import argparse, gzip, json, sys, time
from pathlib import Path
import numpy as np
from scipy import sparse


def read_json(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def seed36(points, walls):
    P = np.asarray(points, dtype=np.int64)
    N, d = P.shape
    lo = P.min(axis=0); base = 2 * (P.max(axis=0) - lo) + 1
    place = np.cumprod(np.r_[1, base[:-1]].astype(object)).astype(np.int64)
    key = ((P - lo) * place).sum(axis=1)
    quad = (P * P).sum(axis=1)
    wall = np.zeros(N, dtype=np.int64)
    cross = None
    ia, ib = np.triu_indices(N)
    cross = np.zeros(len(ia), dtype=bool)
    for w in walls:
        val = w[0] + P @ np.asarray(w[1:], dtype=np.int64)
        wall += np.abs(val)
        cross |= ((val[ia] > 0) & (val[ib] < 0)) | ((val[ia] < 0) & (val[ib] > 0))
    L = 1 + 2 * int(quad.max() - quad.min())
    primary = L * wall + quad
    tk = key[ia] + key[ib]
    ps = primary[ia] + primary[ib]
    # order: fibre, crossing last, primary sum, then larger index descending (ib >= ia)
    order = np.lexsort((-ia, -ib, ps, cross, tk))
    tk_s = tk[order]
    first = np.flatnonzero(np.r_[True, tk_s[1:] != tk_s[:-1]])
    ends = np.r_[first[1:], len(order)]
    win = order[first]
    if cross[win].any():
        return None
    # tied competitors: same fibre, not crossing, same primary sum as the winner
    fib_of_sorted = np.repeat(np.arange(len(first)), ends - first)
    tied_sorted = (~cross[order]) & (ps[order] == ps[win][fib_of_sorted])
    tied_sorted[first] = False
    tied = order[tied_sorted]
    tied_win = win[fib_of_sorted[tied_sorted]]
    x = np.zeros(N, dtype=np.int64)
    info = {"L": int(L), "fibres": int(len(first)), "tied_fibres": int(len(np.unique(fib_of_sorted[tied_sorted]))), "tied_pairs": int(len(tied))}
    if len(tied):
        m = len(tied)
        rows = np.repeat(np.arange(m), 4)
        cols = np.stack([ia[tied], ib[tied], ia[tied_win], ib[tied_win]], axis=1).ravel()
        vals = np.tile([1.0, 1.0, -1.0, -1.0], m)
        A = sparse.coo_matrix((vals, (rows, cols)), shape=(m, N + 1)).tocsr()
        # minimise t subject to 0 <= x <= t and A x >= 1  (interior point, no crossover: the solution only has to
        # be strictly feasible; it is then scaled, rounded and checked in integers)
        import highspy
        hp = highspy.Highs()
        hp.setOptionValue("output_flag", False); hp.setOptionValue("threads", 1)
        hp.setOptionValue("solver", "ipm"); hp.setOptionValue("run_crossover", "off")
        inf = highspy.kHighsInf
        hp.addVars(N + 1, np.zeros(N + 1), np.full(N + 1, inf))
        hp.changeColsCost(N + 1, np.arange(N + 1, dtype=np.int32), np.r_[np.zeros(N), 1.0])
        hp.addRows(m, np.ones(m), np.full(m, inf), A.nnz, A.indptr.astype(np.int32), A.indices.astype(np.int32), A.data)
        ub = sparse.hstack([sparse.identity(N, format="csr"), -np.ones((N, 1))], format="csr")
        hp.addRows(N, np.full(N, -inf), np.zeros(N), ub.nnz, ub.indptr.astype(np.int32), ub.indices.astype(np.int32), ub.data)
        hp.run()
        if hp.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise RuntimeError("tie-breaking LP failed: " + str(hp.getModelStatus()))
        xf = np.maximum(np.asarray(hp.getSolution().col_value)[:N], 0.0)
        Ai = sparse.coo_matrix((vals.astype(np.int64), (rows, cols)), shape=(m, N)).tocsr()
        for scale in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64, 128, 256, 1024, 4096):
            xi = np.rint(xf * scale).astype(np.int64)
            if (Ai @ xi >= 1).all():
                x = xi; info["tie_scale"] = scale
                break
        else:
            raise RuntimeError("tie-breaking heights could not be rounded")
    K = 2 * int(x.max()) + 2
    h = K * primary + x
    h -= h.min()
    # exact replay
    hs = h[ia] + h[ib]
    order2 = np.lexsort((hs, tk))
    win2 = order2[first]
    second = order2[np.minimum(first + 1, len(order2) - 1)]
    multi = (ends - first) > 1
    assert np.array_equal(np.sort(win2), np.sort(win)) and (win2 == win).all(), "replay: the heights select another graph"
    assert (hs[second[multi]] > hs[win2[multi]]).all(), "replay: a tie remains"
    sq = ia[win] == ib[win]
    assert (tk[win][sq] == 2 * key[ia[win][sq]]).all()
    assert int(sq.sum()) == N, "a square is not selected"
    E = np.stack([ia[win], ib[win]], axis=1)[~sq]
    info.update(K=int(K), max_height=int(h.max()), edges=int(len(E)))
    return h, E, info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("problem"); ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    pr = read_json(args.problem)
    t0 = time.time()
    res = seed36(pr["points"], pr.get("walls", []))
    if res is None:
        print("a degree-two fibre has only pairs crossing an imposed hyperplane: no seed"); return 2
    h, E, info = res
    info["seconds"] = round(time.time() - t0, 2)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps({"schema": "default_start.v1", "problem": pr.get("name"), "kind": "default starting height (Lemma 3.7)",
                                          "regular_height_vector": [int(v) for v in h.tolist()],
                                          "selected_edges_by_offdiagonal_fiber": E.tolist(), "start": info}, separators=(",", ":")))
    print(json.dumps(info))
    return 0


if __name__ == "__main__":
    sys.exit(main())
