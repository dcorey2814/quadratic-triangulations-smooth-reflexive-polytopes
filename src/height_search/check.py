#!/usr/bin/env python3
"""Independent check of a regular candidate for the generic problem: NumPy only, shares no code with the engine.

    python3 check.py --problem P.json --input CAND.json.gz [--output REPORT.json] [--certificate OUT.rut_certificate.json.gz]

Given the heights h it recomputes, from scratch,
  (1) the degree-two winners: for every lattice point t of P+P the pair {a,b}, a+b=t, minimising h(a)+h(b) must be unique,
      and t = 2a must be won by {a,a}; the winners form the graph G;
  (2) that no edge of G crosses a wall strictly (the triangulation refines every wall hyperplane);
  (3) the standard cubic carriers of G (cubes a+a+a, pairs 2a+b with ab an edge, triangles a+b+c with three edges) and
      that every lattice point of P+P+P has exactly one carrier, and that |P+P+P| = |3P cap Z^d| (from the facets);
      by the Section 5 argument this makes the regular subdivision of h a unimodular flag triangulation;
  (4) (optional, --certificate) the maximal simplices = the (d+1)-cliques of G, each checked directly: |det| = 1,
      a strict lower facet of the lifted points, wall-compatible; all points used; total volume = normalized volume.
      They are written in the `regular_unimodular_hpps_v1` schema of the dimension-9 chain records (plus flag
      fields), the schema that src/projection/Convert.jl reads.
The report says QUADRATIC_TRIANGULATION_CERTIFICATE: YES/NO.
"""
import argparse, gzip, hashlib, json, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np


def read_json(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def keys_of(X, lo, base):
    """mixed-radix key of integer rows X (n x d) with digit ranges lo..lo+base-1"""
    k = np.zeros(len(X), dtype=np.int64); place = 1
    for i in range(X.shape[1]):
        k += (X[:, i] - lo[i]) * place; place *= int(base[i])
    return k


def count_3P(facets, lo3, hi3, d):
    """|3P cap Z^d| by direct enumeration of the box [lo3, hi3] with the inequalities 3*b + a.x >= 0 (vectorised over
    the last two coordinates)."""
    F = np.asarray(facets, dtype=np.int64); b = 3 * F[:, 0]; A = F[:, 1:]
    if d == 1:
        xs = np.arange(lo3[0], hi3[0] + 1); return int(((b[None, :] + xs[:, None] * A[:, 0][None, :]) >= 0).all(axis=1).sum())
    g1 = np.arange(lo3[d - 2], hi3[d - 2] + 1); g2 = np.arange(lo3[d - 1], hi3[d - 1] + 1)
    G1, G2 = np.meshgrid(g1, g2, indexing="ij"); G1 = G1.ravel(); G2 = G2.ravel()
    tail = b[None, :] + G1[:, None] * A[:, d - 2][None, :] + G2[:, None] * A[:, d - 1][None, :]     # box x facets
    total = 0
    import itertools
    ranges = [range(lo3[i], hi3[i] + 1) for i in range(d - 2)]
    for prefix in itertools.product(*ranges):
        v = tail.copy()
        for i, xi in enumerate(prefix): v += xi * A[:, i][None, :]
        total += int((v >= 0).all(axis=1).sum())
    return total


def det_int(M):
    """exact integer determinant (Bareiss)"""
    M = [[int(x) for x in row] for row in M]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if sw is None: return 0
            M[k], M[sw] = M[sw], M[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--problem", required=True); ap.add_argument("--input", required=True)
    ap.add_argument("--output", default=None); ap.add_argument("--certificate", default=None, help="write the simplices in the RUT schema here")
    ap.add_argument("--no-3P", action="store_true", help="skip the |3P| enumeration (large boxes)")
    # note: --certificate enumerates every maximal clique and solves its supporting plane in exact rationals in pure
    # Python; fine for terminals with up to ~10^5 simplices, hours for T(3,5)'s 5,128,095 (use the Julia criterion there)
    args = ap.parse_args()
    t0 = time.time()
    pr = read_json(args.problem); cand = read_json(args.input)
    P = np.asarray(pr["points"], dtype=np.int64); N, d = P.shape
    # a problem given in ambient coordinates (e.g. the 15 entries of a 3x5 table for the 8-dimensional
    # T(3,5)) names the coordinates that identify aff(P) ∩ Z^d with Z^dim; the simplex audit uses them
    affine = pr.get("affine_lattice_coordinates")
    Pf = P[:, [int(i) for i in affine]] if affine else P
    facets = pr.get("facets", []); walls = pr.get("walls", [])
    h = cand.get("regular_height_vector") or cand.get("heights")
    h = np.array([int(x) for x in h], dtype=object)
    rep = {"problem": pr.get("name") or pr.get("polydb_id"), "problem_sha256": hashlib.sha256(Path(args.problem).read_bytes()).hexdigest(),
           "input": str(args.input), "input_sha256": hashlib.sha256(Path(args.input).read_bytes()).hexdigest(), "points": int(N), "dimension": int(d)}
    if len(h) != N: rep["status"] = f"FAIL: {len(h)} heights for {N} points"; print(rep); sys.exit(1)
    hmax = max(abs(int(x)) for x in h)
    hi64 = hmax < 2 ** 61
    hf = h.astype(np.int64) if hi64 else None
    lo = P.min(axis=0); hi = P.max(axis=0); base = 3 * (hi - lo) + 1
    if np.prod(base.astype(object)) >= 2 ** 62: raise SystemExit("coordinate ranges too large for 64-bit keys")
    key = keys_of(P, lo, base)
    if len(np.unique(key)) != N: raise SystemExit("duplicate points")
    # (1) fibres and winners
    ia, ib = np.triu_indices(N)
    tk = key[ia] + key[ib]
    if hi64: ps = hf[ia] + hf[ib]
    else:
        ps = np.array([int(h[a]) + int(h[b]) for a, b in zip(ia, ib)], dtype=object)
    order = np.lexsort((ps, tk)) if hi64 else np.array(sorted(range(len(tk)), key=lambda i: (tk[i], ps[i])))
    tk_s = tk[order]; ps_s = ps[order]
    first = np.flatnonzero(np.r_[True, tk_s[1:] != tk_s[:-1]])
    NF = len(first)
    sizes = np.diff(np.r_[first, len(tk_s)])
    win = order[first]                                    # minimal pair per fibre
    multi = sizes > 1
    second = order[first[multi] + 1]
    gaps = ps[second] - ps[win[multi]]
    ties = int((gaps == 0).sum()); mingap = int(min(gaps)) if len(gaps) else None
    wa, wb = ia[win], ib[win]
    sq_ok = int(((wa == wb) | (tk[win] != 2 * key[wa])).sum())          # fibres 2a must be won by {a,a}
    square_fail = int(sum(1 for a, b, t in zip(wa, wb, tk[win]) if a != b and (t % 2 == 0) and (t // 2 in set(key.tolist()))))
    # exact: a fibre t = 2a (a a point) must have winner (a,a)
    keyset = {int(k): i for i, k in enumerate(key.tolist())}
    square_fail = 0
    for a, b, t in zip(wa.tolist(), wb.tolist(), tk[win].tolist()):
        if a != b and t % 2 == 0 and (t // 2) in keyset and 2 * key[keyset[t // 2]] == t: square_fail += 1
    E = np.stack([wa, wb], axis=1); E = E[E[:, 0] != E[:, 1]]
    rep["degree_two"] = {"pair_sum_fibers": int(NF), "offdiagonal_fibers": int(len(E)), "ties": ties, "square_failures": square_fail, "min_gap": mingap, "max_abs_height": int(hmax)}
    # (2) walls
    illegal = 0
    for w in walls:
        val = w[0] + P @ np.asarray(w[1:], dtype=np.int64)
        illegal += int(((val[E[:, 0]] > 0) & (val[E[:, 1]] < 0)).sum() + ((val[E[:, 0]] < 0) & (val[E[:, 1]] > 0)).sum())
    rep["degree_two"]["edges_crossing_a_wall"] = illegal
    # (3) carriers
    adj = [set() for _ in range(N)]
    for a, b in E.tolist(): adj[a].add(b); adj[b].add(a)
    tri = []
    for a in range(N):
        for b in adj[a]:
            if b <= a: continue
            for c in adj[a] & adj[b]:
                if c > b: tri.append((a, b, c))
    tri = np.array(tri, dtype=np.int64).reshape(-1, 3)
    C = np.concatenate([3 * key, 2 * key[E[:, 0]] + key[E[:, 1]], key[E[:, 0]] + 2 * key[E[:, 1]], key[tri[:, 0]] + key[tri[:, 1]] + key[tri[:, 2]]])
    Cu, Cc = np.unique(C, return_counts=True)
    duplicates = int((Cc - 1).sum())
    # the sumset P+P+P: fibre keys + point keys, in chunks
    fk = np.unique(tk)
    S = set()
    step = max(1, 20_000_000 // N)
    for s in range(0, len(fk), step):
        S.update(np.unique((fk[s:s + step][:, None] + key[None, :]).ravel()).tolist())
    S = np.array(sorted(S), dtype=np.int64)
    missing = int(len(S) - len(np.intersect1d(S, Cu, assume_unique=True)))
    extra = int(len(Cu) - len(np.intersect1d(S, Cu, assume_unique=True)))
    n3 = None
    if facets and not args.no_3P:
        n3 = count_3P(facets, (3 * lo).tolist(), (3 * hi).tolist(), d)
    rep["degree_three"] = {"expected_targets": int(len(S)), "lattice_points_of_3P": n3, "standard_carriers": int(len(C)),
                           "cubes": int(N), "pairs": int(2 * len(E)), "triangles": int(len(tri)), "duplicate_excess": duplicates, "missing": missing, "carriers_outside_sumset": extra}
    ok = ties == 0 and square_fail == 0 and illegal == 0 and duplicates == 0 and missing == 0 and extra == 0 and (n3 is None or n3 == len(S))
    # (4) simplices
    if args.certificate:
        D1 = Pf.shape[1] + 1
        bits = [0] * N
        for a in range(N):
            for b in adj[a]: bits[a] |= 1 << b
        cliques = []
        def extend(cl, cand_bits):
            if len(cl) == D1: cliques.append(tuple(cl)); return
            while cand_bits:
                v = cand_bits.bit_length() - 1; cand_bits ^= 1 << v
                extend(cl + [v], cand_bits & bits[v])
        for a in range(N):
            extend([a], bits[a] & ((1 << a) - 1))       # vertices smaller than a: each clique once
        X = np.concatenate([np.ones((N, 1), dtype=np.int64), Pf], axis=1)
        vol = 0; used = set(); minslack = None; bad_det = 0; bad_wall = 0; bad_lower = 0
        wall_vals = [w[0] + P @ np.asarray(w[1:], dtype=np.int64) for w in walls]
        for cl in cliques:
            M = X[list(cl)]
            dt = det_int(M)
            if abs(dt) != 1: bad_det += 1; continue
            vol += 1; used.update(cl)
            for wv in wall_vals:
                if min(wv[list(cl)]) < 0 < max(wv[list(cl)]): bad_wall += 1
            # supporting plane: solve M * plane = h[cl] exactly (Fractions), then gaps
            n = D1; A = [[Fraction(int(M[i][j])) for j in range(n)] + [Fraction(int(h[cl[i]]))] for i in range(n)]
            for c in range(n):
                piv = next(r for r in range(c, n) if A[r][c] != 0); A[c], A[piv] = A[piv], A[c]
                A[c] = [x / A[c][c] for x in A[c]]
                for r in range(n):
                    if r != c and A[r][c] != 0: A[r] = [x - A[r][c] * y for x, y in zip(A[r], A[c])]
            plane = [A[i][n] for i in range(n)]
            den = 1
            for x in plane: den = den * x.denominator // np.gcd(den, x.denominator)
            pl = np.array([int(x * den) for x in plane], dtype=object)
            gap = h * den - (X.astype(object) @ pl)
            inside = np.zeros(N, dtype=bool); inside[list(cl)] = True
            if any(int(g) != 0 for g in gap[inside]) or any(int(g) <= 0 for g in gap[~inside]): bad_lower += 1; continue
            g = min(int(x) for x in gap[~inside]) if N > D1 else None
            if g is not None: minslack = g if minslack is None else min(minslack, g)
        nv = pr.get("normalized_volume")
        rep["simplices"] = {"cliques": len(cliques), "unimodular_volume": vol, "normalized_volume": nv, "bad_determinant": bad_det, "not_strict_lower_facet": bad_lower, "wall_crossing": bad_wall, "all_points_used": len(used) == N, "minimum_slack": minslack}
        ok_s = bad_det == 0 and bad_lower == 0 and bad_wall == 0 and len(used) == N and (nv is None or vol == nv)
        ok = ok and ok_s
        if ok_s:
            cert = {"schema": "regular_unimodular_hpps_v1", "flag_schema": "regular_unimodular_flag_qtn_v1", "polydb_id": rep["problem"], "point_indices_zero_based": True,
                    "terminal_file": pr.get("terminal_file") or Path(args.problem).name, "terminal_sha256": rep["problem_sha256"],
                    "points": P.tolist(), "affine_lattice_coordinates": affine, "maximal_simplices": [list(c) for c in cliques], "normalized_volume": vol,
                    "heights": [int(x) for x in h], "wall_rows": walls, "minimum_strict_lower_hull_slack": minslack,
                    "flag": bool(ok), "cubic_cover": rep["degree_three"], "degree_two": rep["degree_two"],
                    "exact_checks": {"unimodular": True, "all_points_used": True, "strict_global_lower_facets": True, "volume_coverage": nv is None or vol == nv, "wall_compatible": True, "flagness_required": True, "flag": bool(ok)},
                    "source_candidate": str(args.input), "source_candidate_sha256": rep["input_sha256"], "method": "qtn region-first exact local search (cubic duplicate excess), checked by check.py"}
            raw = json.dumps(cert, separators=(",", ":")).encode()
            Path(args.certificate).write_bytes(gzip.compress(raw, mtime=0) if str(args.certificate).endswith(".gz") else raw)
            rep["certificate"] = str(args.certificate); rep["certificate_sha256"] = hashlib.sha256(Path(args.certificate).read_bytes()).hexdigest()
    rep["status"] = "QUADRATIC_TRIANGULATION_CERTIFICATE: " + ("YES" if ok else "NO")
    rep["seconds"] = round(time.time() - t0, 2)
    print(json.dumps(rep, indent=1))
    if args.output: Path(args.output).write_text(json.dumps(rep, indent=1) + "\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
