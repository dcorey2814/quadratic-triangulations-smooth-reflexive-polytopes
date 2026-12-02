"""Algorithm 3.9 of the paper (nearby graph search): move a 3-consistent auxiliary graph F closer to G_h.

Version 2.  Differences from the September 2026 program qtflag (not included):
  * imposed hyperplanes: F and G_h must select no crossing pair, and no domain contains one (the paper's
    "every domain ... excludes pairs crossing an imposed hyperplane"); version 1 ignored the walls;
  * the final check is carried out here: the result is recounted (3-consistency), (3.1) and the hyperplanes are
    checked, and on any failure the input graph F is returned unchanged (version 1 left this to its callers);
  * the returned dict says which of the two forms of N2 ran (`descent`: "cardinality" = the exact loop of N2,
    "neighbourhood" = the large-instance replacement described after the algorithm).
In the notes below "seed" is F, "reference"/R is G_h, "D" is Dis(F, G_h) and "distance" is delta(F, G_h).


Inputs: a D3-clean seed graph, a reference graph R, and its realizing height h. The software
calls the stored pair (h,R) an anchor. Neither D3 cleanliness nor strict realization alone
certifies a triangulation. Let D be the fibres where the seed and reference graphs differ.
Switching a D fibre from its seed pair {a, b} to the pair {c, d} selected by R moves the carrier
of every target a + b + x from the triangle {a, b, x} to {c, d, x}, which needs the pairs (c, x),
(d, x) to be edges, and creates {c, d, x} for every common neighbour x of c and d, which may
double-cover. So the ring released around D is the fibres of (a, x), (b, x), (c, x), (d, x) for
x in N(a) intersect N(b), and of (c, x), (d, x) for x in N(c) intersect N(d) (seed graph).
The demand pairs (c, x), (d, x) join those fibres' domains; levels >= 2 also releases the fibres
whose seed carriers cover the targets touched by the active domains.

Domains: D fibres use seed pairs, R's pairs, donor pairs, top-k pairs ranked by h, and demand
pairs. Ring fibres use the common seed/R pair, donor pairs, top-k pairs, and demand pairs.
Hard constraints: every affected cubic target is carried exactly once. The objective counts
active fibres not choosing R's pair. Small disagreement sets use cardinality descent with an
incremental totalizer; UNSAT at K proves optimality only within this move set. Large sets use
bounded large-neighbourhood descent. The output is recounted for D3 cleanliness and distance;
callers decide whether to retain it. A strict distance improvement is not guaranteed, and no
geometric certificate is produced. Distance counts differing free degree-two fibres, not cubic
excess. See docs/SEARCH_ON_PAIRS.md for how this update fits the alternating search; the endgame
keeps its donor fixed.
"""
from __future__ import annotations

import threading
import time

import numpy as np
from pysat.card import ITotalizer
from pysat.solvers import Solver

from .model import Geometry
from .satutil import timed_solve, now as _now

__all__ = ["nearby_search"]


def nearby_search(G: Geometry, seed_rows, ref_rows, ref_heights, *, donors=(), topk=4, ring_topk=0, use_ring=True, levels=1,
             max_active=60_000, budget=600.0, solver_name="cadical195", totalizer_limit=1024, lns_batch=64, seed=1, log=None):
    """Returns dict(rows=new seed rows, cost, history, optimal_for_move_set, d3, hamming_to_ref, ...)."""
    T0 = _now()
    say = log or (lambda *a, **k: None)
    n, NF = G.N, G.NF
    pa, pb, fid, K = G.pa, G.pb, G.fid, G.key
    free = ~G.square_forced
    seedR = np.asarray(seed_rows, dtype=np.int64)
    refR = np.asarray(ref_rows, dtype=np.int64)
    stats = G.d3(seedR)
    say(f"seed: excess {stats['excess']}, missing {stats['missing']}")
    if stats["excess"] or stats["missing"]:
        raise ValueError("the auxiliary graph must be 3-consistent in degree three (m = e = 0)")
    if not G.admissible(seedR):
        raise ValueError("the auxiliary graph must satisfy (3.1) and select no pair crossing an imposed hyperplane")
    if not G.admissible(refR):
        raise ValueError("the height graph must satisfy (3.1) and select no pair crossing an imposed hyperplane")
    crossing = G.crossing
    HS = G.pair_sums(np.asarray(ref_heights, dtype=np.int64))
    E = G.edges_from_rows(seedR)
    Bc = G._bits(E[:, 0], E[:, 1])
    # the seed's carriers (unique by cleanliness) with their rows
    ckeys, crows = [], []
    for i, x in G.common_neighbours(Bc, E[:, 0], E[:, 1]):
        keep = x > E[i, 1]
        a_, b_, x_ = E[i[keep], 0], E[i[keep], 1], x[keep]
        ckeys.append(K[a_] + K[b_] + K[x_])
        crows.append(np.stack([G.row_of(a_, b_), G.row_of(a_, x_), G.row_of(b_, x_)], 1))
    re_ = G.row_of(E[:, 0], E[:, 1])
    m1 = np.full(len(E), -1, dtype=np.int64)
    ckeys += [2 * K[E[:, 0]] + K[E[:, 1]], K[E[:, 0]] + 2 * K[E[:, 1]]]
    crows += [np.stack([re_, m1, m1], 1)] * 2
    ckey = np.concatenate(ckeys)
    crow = np.concatenate(crows)
    o_ = np.argsort(ckey, kind="stable")
    ckey, crow = ckey[o_], crow[o_]
    Dfib = np.flatnonzero(free & (seedR != refR))
    say(f"D (seed ≠ reference) = {len(Dfib)} fibres")
    demand = {}
    ring = set()

    def add_pairs(u, v, want):
        ok = u != v
        u, v = u[ok], v[ok]
        r = G.row_of(u, v)
        f = fid[r]
        fr = free[f]
        for rr, ff in zip(r[fr].tolist(), f[fr].tolist()):
            ring.add(ff)
            if want and not crossing[rr]:
                demand.setdefault(ff, set()).add(rr)

    if use_ring and len(Dfib):
        a, b = pa[seedR[Dfib]], pb[seedR[Dfib]]
        c, d = pa[refR[Dfib]], pb[refR[Dfib]]
        for i, x in G.common_neighbours(Bc, a, b):
            add_pairs(a[i], x, False); add_pairs(b[i], x, False); add_pairs(c[i], x, True); add_pairs(d[i], x, True)
        for i, x in G.common_neighbours(Bc, c, d):
            add_pairs(c[i], x, False); add_pairs(d[i], x, False)
    Aset = sorted(set(Dfib.tolist()) | ring)
    donR = [np.asarray(x, dtype=np.int64) for x in donors]

    def domains(Afib, inD):
        vl = []
        for g, isd in zip(Afib.tolist(), inD.tolist()):
            v = [seedR[g], refR[g]] + [xr[g] for xr in donR] + sorted(demand.get(g, ()))
            k = topk if isd else ring_topk
            if k:
                rr = G.fibre_rows(g)
                rr = rr[(pa[rr] != pb[rr]) & ~crossing[rr]]
                v += list(rr[np.argsort(HS[rr], kind="stable")[:k]])
            vv = []
            for x in v:
                if x >= 0 and x not in vv and not crossing[x]:
                    vv.append(int(x))
            vl.append(np.array(vv, dtype=np.int64))
        return vl

    for lev in range(2, levels + 1):
        Af = np.array(Aset, dtype=np.int64)
        vr = np.concatenate(domains(Af, np.isin(Af, Dfib)))
        mA_ = np.zeros(NF, dtype=bool)
        mA_[Af] = True
        fr = E[~mA_[fid[seedR[free]]]]
        Bq = G._bits(np.r_[fr[:, 0], pa[vr]], np.r_[fr[:, 1], pb[vr]])
        keys = [2 * K[pa[vr]] + K[pb[vr]], K[pa[vr]] + 2 * K[pb[vr]]]
        for i, x in G.common_neighbours(Bq, pa[vr], pb[vr]):
            keys.append(K[pa[vr][i]] + K[pb[vr][i]] + K[x])
        keys = np.unique(np.concatenate(keys))
        j = np.searchsorted(ckey, keys)
        ok = j < len(ckey)
        j, kk = j[ok], keys[ok]
        j = j[ckey[j] == kk]
        rows = crow[j].ravel()
        rows = rows[rows >= 0]
        ff = np.unique(fid[rows])
        ff = ff[free[ff] & ~mA_[ff]]
        if len(Aset) + len(ff) > max_active:
            say(f"level {lev}: would add {len(ff)} fibres (> {max_active}); stopping the expansion")
            break
        Aset = sorted(set(Aset) | set(ff.tolist()))
        say(f"level {lev}: +{len(ff)} frozen-carrier fibres -> active {len(Aset)}")
    Afib = np.array(Aset, dtype=np.int64)
    inD = np.isin(Afib, Dfib)
    vlist = domains(Afib, inD)
    vrows = np.concatenate(vlist)
    dom = np.array([len(v) for v in vlist])
    nvar = len(vrows)
    rowvar = np.zeros(G.M, dtype=np.int64)
    rowvar[vrows] = np.arange(1, nvar + 1)
    mA = np.zeros(NF, dtype=bool)
    mA[Afib] = True
    seed_free = seedR[free]
    act_edge = mA[fid[seed_free]]
    isfixed = np.zeros(G.M, dtype=bool)
    isfixed[seed_free[~act_edge]] = True
    cur = np.zeros(nvar + 1, dtype=bool)
    cur[rowvar[seedR[Afib]]] = True
    refvar = rowvar[refR[Afib]]
    say(f"active fibres {len(Afib)} (D {int(inD.sum())}, ring {int((~inD).sum())}), variable pairs {nvar}, mean domain {dom.mean():.2f}, demand rows {sum(len(s) for s in demand.values())}")
    va, vb = pa[vrows], pb[vrows]
    FE = E[~act_edge]
    Bp = G._bits(np.r_[FE[:, 0], va], np.r_[FE[:, 1], vb])
    codes = []
    for i, x in G.common_neighbours(Bp, va, vb):
        tri = np.sort(np.stack([va[i], vb[i], x], 1), axis=1)
        codes.append((tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2])
    codes = np.unique(np.concatenate(codes)) if codes else np.zeros(0, dtype=np.int64)
    t0_, t1_, t2_ = codes // (n * n), (codes // n) % n, codes % n
    r01, r02, r12 = G.row_of(t0_, t1_), G.row_of(t0_, t2_), G.row_of(t1_, t2_)
    L = np.stack([rowvar[r01], rowvar[r02], rowvar[r12]], 1)
    okf = np.all((L > 0) | np.stack([isfixed[r01], isfixed[r02], isfixed[r12]], 1), axis=1)
    t0_, t1_, t2_, L = t0_[okf], t1_[okf], t2_[okf], L[okf]
    nv = (L > 0).sum(1)
    ntri = len(L)
    say(f"triangles with an active edge {ntri}")
    Ls = -np.sort(-L, axis=1)
    lit = Ls[:, 0].copy()
    multi = np.flatnonzero(nv >= 2)
    top = nvar
    aux = np.arange(top + 1, top + 1 + len(multi))
    top += len(multi)
    lit[multi] = aux
    S = Solver(name=solver_name)
    for j in range(3):
        sel = multi[Ls[multi, j] > 0]
        if len(sel):
            S.append_formula(np.stack([-lit[sel], Ls[sel, j]], 1).tolist())
    m2 = multi[nv[multi] == 2]
    m3 = multi[nv[multi] == 3]
    if len(m2):
        S.append_formula(np.stack([lit[m2], -Ls[m2, 0], -Ls[m2, 1]], 1).tolist())
    if len(m3):
        S.append_formula(np.stack([lit[m3], -Ls[m3, 0], -Ls[m3, 1], -Ls[m3, 2]], 1).tolist())
    tri_cur = np.all((Ls == 0) | cur[Ls], axis=1)
    offs = np.r_[0, np.cumsum(dom)]
    for g in range(len(Afib)):
        ids = list(range(offs[g] + 1, offs[g + 1] + 1))
        S.add_clause(ids)
        for p in range(len(ids)):
            for q in range(p + 1, len(ids)):
                S.add_clause([-ids[p], -ids[q]])
    ck = np.concatenate([K[t0_] + K[t1_] + K[t2_], 2 * K[va] + K[vb], K[va] + 2 * K[vb]])
    cl_lit = np.concatenate([lit, np.arange(1, nvar + 1), np.arange(1, nvar + 1)])
    cl_cur = np.concatenate([tri_cur, cur[1:], cur[1:]])
    o = np.argsort(ck, kind="stable")
    ck, cl_lit, cl_cur = ck[o], cl_lit[o], cl_cur[o]
    tk_u, ts = np.unique(ck, return_index=True)
    te = np.r_[ts[1:], len(ck)]
    _, uq, uc = G.d3(seedR, with_targets=True)
    pos = np.minimum(np.searchsorted(uq, tk_u), len(uq) - 1)
    cnt = np.where(uq[pos] == tk_u, uc[pos], 0)
    fixed = cnt - np.add.reduceat(cl_cur.astype(np.int64), ts)
    if not ((fixed >= 0).all() and (fixed <= 1).all()):
        raise RuntimeError("inconsistent fixed carrier counts")
    f1 = np.flatnonzero(fixed == 1)
    if len(f1):
        idx1 = np.concatenate([np.arange(ts[t], te[t]) for t in f1])
        S.append_formula([[-int(x)] for x in cl_lit[idx1]])
    nf0 = 0
    for t in np.flatnonzero(fixed == 0):
        ls = cl_lit[ts[t]:te[t]].tolist()
        m = len(ls)
        S.add_clause(ls)
        nf0 += 1
        if m <= 6:
            for p in range(m):
                for q in range(p + 1, m):
                    S.add_clause([-ls[p], -ls[q]])
        else:
            s = list(range(top + 1, top + m))
            top += m - 1
            S.add_clause([-ls[0], s[0]])
            for q in range(1, m - 1):
                S.add_clause([-ls[q], s[q]]); S.add_clause([-s[q - 1], s[q]]); S.add_clause([-ls[q], -s[q - 1]])
            S.add_clause([-ls[m - 1], -s[m - 2]])
    say(f"affected targets {len(tk_u)} (fixed {len(f1)}, open {nf0}); variables {top}")
    ph = -np.arange(1, nvar + 1)
    ph[refvar - 1] = refvar
    try:
        S.set_phases(ph.tolist())
    except Exception:
        pass

    def solve(asm, sec):
        return timed_solve(S, asm, sec)

    def cost(model):
        return int((~model[refvar - 1]).sum())

    best = (int(inD.sum()), cur[1:].copy())
    hist = []
    optimal = False
    nD = int(inD.sum())
    if nD <= totalizer_limit:
        # exact cardinality descent with an incremental totalizer
        tot = ITotalizer(lits=[-int(v) for v in refvar], ubound=nD + 1, top_id=top)
        S.append_formula(tot.cnf.clauses)
        top = tot.top_id
        while _now() - T0 < budget:
            Kb = best[0] - 1
            if Kb < 0:
                optimal = True
                break
            ok = solve([-tot.rhs[Kb]], budget - (_now() - T0))
            if ok is None:
                say("budget reached")
                break
            if not ok:
                optimal = True
                say(f"UNSAT at ≤ {Kb}: {best[0]} is optimal for this move set")
                break
            model = np.array(S.get_model()[:nvar]) > 0
            c_ = cost(model)
            best = (c_, model.copy())
            hist.append({"bound": Kb, "cost": c_, "t": round(_now() - T0, 1)})
            say(f"cost {c_} (bound {Kb})")
    else:
        # large D: phase-biased first model, then a large-neighbourhood descent (batches of active fibres
        # forced onto their reference pair; UNSAT cores shrink the batch)
        ok = solve([], budget - (_now() - T0))
        if ok:
            model = np.array(S.get_model()[:nvar]) > 0
            best = (cost(model), model.copy())
            hist.append({"bound": None, "cost": best[0], "t": round(_now() - T0, 1)})
            say(f"first model: cost {best[0]}")
            rng = np.random.default_rng(seed)
            stall = 0
            while _now() - T0 < budget and best[0] > 0 and stall < 20:
                model = best[1]
                offref = np.flatnonzero(~model[refvar - 1])
                onref = [int(refvar[i]) for i in np.flatnonzero(model[refvar - 1])]
                batch = [int(refvar[i]) for i in rng.permutation(offref)[:lns_batch]]
                moved = False
                while batch and _now() - T0 < budget:
                    ok = solve(onref + batch, min(30.0, budget - (_now() - T0)))
                    if ok:
                        model = np.array(S.get_model()[:nvar]) > 0
                        c_ = cost(model)
                        if c_ < best[0]:
                            best = (c_, model.copy())
                            hist.append({"bound": None, "cost": c_, "t": round(_now() - T0, 1)})
                            say(f"cost {c_} (batch {len(batch)})")
                            moved = True
                        break
                    if ok is None:
                        batch = batch[: len(batch) // 2]
                        continue
                    core = set(S.get_core() or [])
                    nb = [v for v in batch if v not in core]
                    batch = nb if len(nb) < len(batch) else batch[: len(batch) // 2]
                stall = 0 if moved else stall + 1
        else:
            say(f"no model within the budget ({ok})")
    S.delete()
    c_, model = best
    chosen = vrows[model]
    newR = seedR.copy()
    newR[Afib] = chosen
    # final check: verify 3-consistency, (3.1) and the imposed hyperplanes; on failure return F itself
    st = G.d3(newR)
    d_in = int(((seedR != refR) & free).sum())
    d_out = int(((newR != refR) & free).sum())
    verified = st["excess"] == 0 and st["missing"] == 0 and G.admissible(newR) and d_out <= d_in
    if not verified:
        say(f"final check: verification failed (excess {st['excess']}, missing {st['missing']}, crossings {G.wall_crossings(newR)}, "
            f"distance {d_out} vs {d_in}); returning the input graph")
        newR = seedR.copy()
        st = stats
        d_out = d_in
    res = {"D": int(inD.sum()), "ring": int((~inD).sum()), "nvar": int(nvar), "triangles": int(ntri), "targets": int(len(tk_u)),
           "history": hist, "optimal_for_move_set": optimal, "best_cost": int(c_), "d3": st, "verified": bool(verified),
           "descent": "cardinality" if nD <= totalizer_limit else "neighbourhood",
           "distance_in": d_in, "hamming_to_ref": d_out, "seconds": round(_now() - T0, 1), "rows": newR}
    say(f"result: cost {c_}, excess {st['excess']}, missing {st['missing']}, distance to the height graph {d_in} -> {d_out}")
    return res
