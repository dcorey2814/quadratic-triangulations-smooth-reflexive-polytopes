"""Joint repair (paper, Section 3.4, last paragraph): a SAT proposal for simultaneous changes in several fibres.

Version 2.  Differences from the September 2026 program qtflag (not included):
  * no domain contains a pair crossing an imposed hyperplane (version 1 ignored the walls);
  * `release`: fibres named by exact dependences (3.5) found against the current graph are released in the
    next searches ("identifies fibers to release in later searches"); version 1 only turned a dependence into
    a clause and never widened the released set;
  * `max_vars`, `max_triangles`: an instance with more variable pairs or variable triangles than these is
    reported `too_large` instead of being built (version 1 could exhaust the memory of an 8 GB machine at an excess of ~100 on 500 points).
"Anchor"/R below is the height graph G_h with its height h; the "flag" graph is the auxiliary graph F.


Given a regular anchor R (heights h, winners rows_R, some duplicate cubic targets) the SAT asks for a
new winner graph that differs from R on a small *released* set of fibres and carries every coupled
cubic target the right number of times:

* the target dup set D' — the duplicates coupled to a coupling block of (R, flag), or chosen by index,
  or all — must be carried exactly once; every non-duplicate target exactly once; the other duplicates
  of R at most as often as in R (with `allow_partial` they may stay, and indicators count how many
  duplicates got fixed);
* released fibres are the block's Δ fibres plus every fibre whose R winner has both endpoints among
  the vertices V' of the block's R/F rows and of the D' carriers (`touch`: either endpoint; `ring`
  grows V' by the R neighbours);
* the domain of a released fibre is its R row, the flag row(s), and the top-k rows by h-sum whose
  *lift* (h-sum above the winner, in units of the smallest margin μ) is at most `lcap` — so every
  model is a cheap deformation of R, which is what makes its regularity gate likely to pass;
* exact Farkas certificates from earlier gates are no-good clauses: NOT(all the winners they name).

Every model has missing = 0 and excess ≤ excess(R) − |D' fixed|.  Stages: a first model, an L∞ scan
(binary search on the largest lift used), then a large-neighbourhood descent returning fibres to R.
The result is a proposal (rows), NOT a regular graph until the gate says so.
"""
from __future__ import annotations

import threading
import time

import numpy as np
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

from .blocks import coupling_blocks, duplicates
from .model import Geometry
from .satutil import timed_solve, now as _now

__all__ = ["block_sat"]


def _certificate_clause(G: Geometry, cert, rows_R, released, rowvar):
    """Clause of a certificate (list of {winner: [a,b], ...}) in the current domain, or None (vacuous),
    or [] (the certificate's pattern is forced true: the context is infeasible)."""
    lits = set()
    for item in cert:
        a, b = int(item["winner"][0]), int(item["winner"][1])
        if a == b:
            continue
        r = int(G.row_of(a, b))
        g = int(G.fid[r])
        if released[g]:
            v = int(rowvar[r])
            if v:
                lits.add(-v)
            else:
                return None            # that winner is not available: the pattern cannot occur
        elif rows_R[g] != r:
            return None                # a fixed fibre carries a different winner
    return sorted(lits)


def block_sat(G: Geometry, h, rows_R, *, rows_F=None, extras=(), block="all", dups=None, topk=20, lcap=300.0,
              touch=False, ring=0, no_flag_rows=False, allow_partial=False, min_fix=0, max_fix=0,
              certificates=(), keep=(), forbid=(), release=(), base_seconds=120.0, scan_seconds=240.0, lns_seconds=60.0,
              solver_name="cadical195", seed=1, max_released=20_000, max_triangles=300_000, max_vars=12_000, log=None):
    """See the module docstring.  Returns a dict with `rows` (the proposal; None when unsatisfiable),
    `changes` [(fibre, row, lift)], `d3`, the stage statistics and the released/domain sizes."""
    T0 = _now()
    say = log or (lambda *a, **k: None)
    h = np.asarray(h, dtype=np.int64)
    rows_R = np.asarray(rows_R, dtype=np.int64)
    n, NF = G.N, G.NF
    free = ~G.square_forced
    pa, pb, fid = G.pa, G.pb, G.fid
    K = G.key
    H = G.pair_sums(h)
    win_h, _, _ = G.winners(h)
    if not np.array_equal(win_h, rows_R):
        raise ValueError("the heights do not induce the anchor's winners")
    if not G.admissible(rows_R):
        raise ValueError("the height graph must satisfy (3.1) and select no pair crossing an imposed hyperplane")
    crossing = G.crossing
    mu, rowlift = G.lifts(h, rows_R)
    dup_keys, dup_counts, statsR = duplicates(G, rows_R)
    _, uqR, ucR = G.d3(rows_R, with_targets=True)
    say(f"anchor excess {statsR['excess']} ({len(dup_keys)} duplicate targets), mu {mu}")
    # ----- which duplicates (D') and which Δ fibres (Dsel)
    Dsel = np.zeros(NF, dtype=bool)
    if dups is not None:
        Dprime = dup_keys[np.asarray(list(dups), dtype=np.int64)] if dups != "all" else dup_keys
        blocks = []
    elif rows_F is not None:
        blocks = coupling_blocks(G, rows_R, rows_F, dup_keys)
        for b in blocks:
            say(f"block {b['name']}: {len(b['fibres'])} fibres, {len(b['dups'])} dups")
        chosen = blocks if block == "all" else [b for b in blocks if b["name"] in block.split(",")]
        Dprime = dup_keys[sorted({i for b in chosen for i in b["dups"]})] if chosen else dup_keys[:0]
        for b in chosen:
            Dsel[b["fibres"]] = True
    else:
        Dprime = dup_keys
        blocks = []
    say(f"target dups |D'| {len(Dprime)}, block fibres {int(Dsel.sum())}")
    # ----- released fibres
    V = np.zeros(n, dtype=bool)
    bf = np.flatnonzero(Dsel)
    for rr in ([rows_R[bf]] + ([rows_F[bf]] if rows_F is not None else [])):
        V[pa[rr]] = True
        V[pb[rr]] = True
    keysR, triplesR = G.carriers(rows_R)
    hit = np.isin(keysR, Dprime)
    for col in range(3):
        V[triplesR[hit, col]] = True
    for _ in range(ring):
        touched = free & (V[pa[rows_R]] | V[pb[rows_R]])
        V2 = V.copy()
        V2[pa[rows_R[touched]]] = True
        V2[pb[rows_R[touched]]] = True
        V = V2
    both = V[pa[rows_R]] & V[pb[rows_R]]
    either = V[pa[rows_R]] | V[pb[rows_R]]
    rel = free & (either if touch else both)
    rel |= Dsel
    if len(release):
        extra_rel = np.zeros(NF, dtype=bool)
        extra_rel[np.asarray(sorted(release), dtype=np.int64)] = True
        rel |= extra_rel & free
    Dl = np.flatnonzero(rel)
    m = len(Dl)
    say(f"|V'| {int(V.sum())}, released fibres {m}")
    if m > max_released:
        return {"rows": None, "status": "too_large", "released": int(m), "vars": 0, "targets": 0, "Dprime": int(len(Dprime)),
                "mu": int(mu), "anchor_excess": statsR["excess"], "certificate_clauses": 0, "blocks": []}
    # ----- domains
    extraR = list(extras)
    dom = []
    for g in Dl.tolist():
        d = [int(rows_R[g])]
        if rows_F is not None and not no_flag_rows and not crossing[rows_F[g]]:
            d.append(int(rows_F[g]))
        for x in extraR:
            if not crossing[x[g]]:
                d.append(int(x[g]))
        if topk > 1:
            grp = G.fibre_rows(g)
            grp = grp[~crossing[grp]]
            grp = grp[np.argsort(H[grp], kind="stable")][:topk]
            d += [int(r) for r in grp if lcap is None or rowlift[r] <= lcap]
        dom.append(np.array(list(dict.fromkeys(d)), dtype=np.int64))
    sizes = np.array([len(d) for d in dom], dtype=np.int64)
    off = np.r_[0, np.cumsum(sizes)]
    vrows = np.concatenate(dom) if m else np.zeros(0, dtype=np.int64)
    nvar = len(vrows)
    rowvar = np.zeros(G.M, dtype=np.int64)
    rowvar[vrows] = np.arange(1, nvar + 1)
    fixrows = rows_R[free & ~rel]
    say(f"variables {nvar}, domain sizes (10/50/90 %) {np.quantile(sizes, [.1, .5, .9]).tolist() if m else []}")
    if nvar > max_vars:
        return {"rows": None, "status": "too_large", "released": int(m), "vars": int(nvar), "targets": 0, "Dprime": int(len(Dprime)),
                "mu": int(mu), "anchor_excess": statsR["excess"], "certificate_clauses": 0, "blocks": []}
    # ----- variable carriers: triangles with ≥ 1 variable edge in the graph fixed ∪ variable rows
    allrows = np.r_[fixrows, vrows]
    B = G._bits(pa[allrows], pb[allrows])
    va, vb = pa[vrows], pb[vrows]
    codes = []
    for i, x in G.common_neighbours(B, va, vb):
        tri = np.sort(np.stack([va[i], vb[i], x], axis=1), axis=1)
        codes.append((tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2])
    codes = np.unique(np.concatenate(codes)) if codes else np.zeros(0, dtype=np.int64)
    if len(codes) > max_triangles:
        # version 2: the clause set is built from Python lists; an instance of this size needs gigabytes
        say(f"variable triangles {len(codes)} > {max_triangles}: skipped")
        return {"rows": None, "status": "too_large", "released": int(m), "vars": int(nvar), "targets": 0, "Dprime": int(len(Dprime)),
                "mu": int(mu), "anchor_excess": statsR["excess"], "certificate_clauses": 0, "blocks": [], "triangles": int(len(codes))}
    t0_, t1_, t2_ = codes // (n * n), (codes // n) % n, codes % n
    L = np.stack([rowvar[G.row_of(t0_, t1_)], rowvar[G.row_of(t0_, t2_)], rowvar[G.row_of(t1_, t2_)]], axis=1)
    tk = K[t0_] + K[t1_] + K[t2_]
    say(f"variable triangles {len(L)}")
    one = np.arange(1, nvar + 1)
    z = np.zeros(nvar, dtype=np.int64)
    ck = np.concatenate([tk, 2 * K[va] + K[vb], K[va] + 2 * K[vb]])
    Lc = np.concatenate([L, np.stack([one, z, z], 1), np.stack([one, z, z], 1)])
    isR = np.zeros(nvar + 1, dtype=bool)
    isR[off[:-1] + 1] = True            # the first domain entry of every fibre is its R row
    isR[0] = True
    Rpresent = np.all(isR[Lc], axis=1)  # carriers made of R rows only (present in R, now variable)
    uy, yi = np.unique(ck, return_inverse=True)
    pos = np.minimum(np.searchsorted(uqR, uy), len(uqR) - 1)
    inR = uqR[pos] == uy
    if not inR.all():
        raise RuntimeError("a coupled target is not carried by the anchor (the anchor has missing targets?)")
    Rcnt = ucR[pos]
    fixed = Rcnt - np.bincount(yi, weights=Rpresent, minlength=len(uy)).astype(np.int64)
    isD = np.isin(uy, Dprime)
    isdup = Rcnt >= 2
    uncoupled = int(len(Dprime) - isD.sum())
    say(f"coupled targets {len(uy)}, duplicates among them {int(isdup.sum())}, D' coupled {int(isD.sum())}" +
        (f" (uncoupled {uncoupled}: cannot be fixed)" if uncoupled else ""))
    lo = np.ones(len(uy), dtype=np.int64)
    hi = np.where(isdup & ~isD, Rcnt, 1)
    if allow_partial:
        hi = np.where(isdup, Rcnt, 1)
    # ----- clauses (vectorised where the counts are large)
    cls = []
    top = nvar
    for size in np.unique(sizes):
        fs = np.flatnonzero(sizes == size)
        ids = off[fs][:, None] + np.arange(1, size + 1)[None, :]
        cls.extend(ids.tolist())
        for p_ in range(size):
            for q_ in range(p_ + 1, size):
                cls.extend(np.stack([-ids[:, p_], -ids[:, q_]], 1).tolist())
    # carrier literals: a one-variable carrier is its variable; a multi-variable carrier gets t <-> (v1 & v2 [& v3])
    nvars_car = (Lc > 0).sum(1)
    multi = np.flatnonzero(nvars_car >= 2)
    aux = np.arange(top + 1, top + 1 + len(multi))
    top += len(multi)
    carrier_lit = Lc.max(axis=1)
    carrier_lit[multi] = aux
    Lm = -np.sort(-Lc[multi], axis=1)
    for col in range(3):
        sel_ = Lm[:, col] > 0
        if sel_.any():
            cls.extend(np.stack([-aux[sel_], Lm[sel_, col]], 1).tolist())
    for k in (2, 3):
        sel_ = nvars_car[multi] == k
        if sel_.any():
            cls.extend(np.concatenate([aux[sel_][:, None], -Lm[sel_][:, :k]], axis=1).tolist())
    fixind = []
    ordr = np.argsort(yi, kind="stable")
    ys_ = yi[ordr]
    bnd = np.r_[0, np.flatnonzero(np.diff(ys_)) + 1, len(ys_)]
    lits_sorted = carrier_lit[ordr]
    for s, e in zip(bnd[:-1], bnd[1:]):
        y = ys_[s]
        tl = lits_sorted[s:e].tolist()
        vlo = int(lo[y] - fixed[y])
        vhi = int(hi[y] - fixed[y])
        if vhi < 0:
            raise RuntimeError("fixed carriers exceed the allowed count")
        if vhi == 0:
            cls.extend([[-t] for t in tl])
            continue
        if vlo >= 1:
            cls.append(tl)
        if len(tl) > vhi:
            if vhi == 1:
                cls += [[-tl[p], -tl[q]] for p in range(len(tl)) for q in range(p + 1, len(tl))]
            else:
                enc = CardEnc.atmost(lits=tl, bound=vhi, top_id=top, encoding=EncType.seqcounter)
                cls += enc.clauses
                top = max(top, enc.nv)
        if allow_partial and isdup[y] and fixed[y] < Rcnt[y]:
            top += 1
            fy = top
            fixind.append(fy)
            vb2 = int(Rcnt[y] - 1 - fixed[y])
            if vb2 < 0:
                cls.append([-fy])
            else:
                if vb2 == 0:
                    cls += [[-fy, -t] for t in tl]
                else:
                    enc = CardEnc.atmost(lits=tl, bound=vb2, top_id=top, encoding=EncType.seqcounter)
                    cls += [[-fy] + c for c in enc.clauses]
                    top = max(top, enc.nv)
            if max_fix > 0:
                vlo2 = int(Rcnt[y] - fixed[y])
                if vlo2 >= 1:
                    enc = CardEnc.atleast(lits=tl, bound=vlo2, top_id=top, encoding=EncType.seqcounter)
                    cls += [[fy] + c for c in enc.clauses]
                    top = max(top, enc.nv)
    if allow_partial and max_fix > 0 and fixind:
        enc = CardEnc.atmost(lits=fixind, bound=max_fix, top_id=top, encoding=EncType.seqcounter)
        cls += enc.clauses
        top = max(top, enc.nv)
    if allow_partial and min_fix > 0 and fixind:
        enc = CardEnc.atleast(lits=fixind, bound=min_fix, top_id=top, encoding=EncType.seqcounter)
        cls += enc.clauses
        top = max(top, enc.nv)
    ncert = 0
    for cert in certificates:
        clause = _certificate_clause(G, cert, rows_R, rel, rowvar)
        if clause is None:
            continue
        cls.append(clause)
        ncert += 1
        if not clause:
            say("a certificate's winner pattern is forced in this context: unsatisfiable")
    say(f"clauses {len(cls)}, variables {top}, certificate clauses {ncert}")
    result = {"released": int(m), "vars": int(nvar), "targets": int(len(uy)), "Dprime": int(len(Dprime)),
              "mu": int(mu), "anchor_excess": statsR["excess"], "certificate_clauses": ncert,
              "blocks": [{"name": b["name"], "fibres": len(b["fibres"]), "dups": len(b["dups"])} for b in blocks]}
    if m == 0:
        result.update(rows=None, status="nothing_released")
        return result
    vl = rowlift[vrows]
    Rl = (off[:-1] + 1).astype(int).tolist()
    S = Solver(name=solver_name, bootstrap_with=cls)
    del cls
    try:
        S.set_phases(Rl)
    except Exception:
        pass
    hint = []
    for g, r in forbid:
        v = int(rowvar[int(r)])
        if v and not isR[v]:
            hint.append(-v)
    keepl = []
    for g, r in keep:
        v = int(rowvar[int(r)])
        if v:
            keepl.append(v)
    hint = sorted(set(keepl + hint))

    def solve(asm, sec):
        return timed_solve(S, asm, sec)

    def decode(model):
        mv = np.array(model[:nvar]) > 0
        X = rows_R.copy()
        for i in range(m):
            on = np.flatnonzero(mv[off[i]:off[i + 1]])
            X[Dl[i]] = dom[i][on[0]]
        return X

    def stats(X, tag):
        nr = Dl[X[Dl] != rows_R[Dl]]
        lf = rowlift[X[nr]]
        st = G.d3(X)
        r = {"tag": tag, "changes": int(len(nr)), "d3": st, "lift_sum": float(lf.sum()),
             "lift_max": float(lf.max()) if len(lf) else 0.0,
             "from_flag": int((X[nr] == rows_F[nr]).sum()) if rows_F is not None else 0}
        say(f"{tag}: {r['changes']} changes, excess {st['excess']}, missing {st['missing']}, lift max {r['lift_max']:.1f}")
        return r

    ok = solve(hint, base_seconds)
    if not ok and hint:
        say(f"with hints: {ok}; dropping the forbid hints")
        hint = keepl
        ok = solve(hint, base_seconds)
    result["base_status"] = str(ok)
    if not ok:
        say(f"base solve: {ok}")
        result.update(rows=None, status="unsat" if ok is False else "timeout", seconds=round(_now() - T0, 1))
        S.delete()
        return result
    X = decode(S.get_model())
    result["phase_R"] = stats(X, "first model")
    best = X
    # L∞ scan over lift thresholds
    cand_t = np.unique(np.round(vl[~isR[1:]], 3))
    tstart = _now()
    cur_max = result["phase_R"]["lift_max"]
    lo_i, hi_i = 0, int(np.searchsorted(cand_t, cur_max + 1e-6))
    while lo_i < hi_i and _now() - tstart < scan_seconds:
        mid = (lo_i + hi_i) // 2
        tau = cand_t[mid]
        forb = [-(int(j) + 1) for j in np.flatnonzero((vl > tau + 1e-9) & ~isR[1:])]
        ok = solve(hint + forb, min(60.0, scan_seconds - (_now() - tstart)))
        if ok:
            X = decode(S.get_model())
            best = X
            moved = X[Dl] != rows_R[Dl]
            mx = float(rowlift[X[Dl][moved]].max()) if moved.any() else 0.0
            hi_i = min(int(np.searchsorted(cand_t, mx + 1e-6)), mid)
        else:
            lo_i = mid + 1
    moved = best[Dl] != rows_R[Dl]
    tau = float(rowlift[best[Dl][moved]].max()) if moved.any() else 0.0
    result["tau"] = tau
    result["scan"] = stats(best, f"lift scan (tau {tau:.1f})")
    forb = [-(int(j) + 1) for j in np.flatnonzero((vl > tau + 1e-9) & ~isR[1:])]
    # LNS: return fibres to R
    rng = np.random.default_rng(seed)
    tl_end = _now() + lns_seconds
    X = best
    while _now() < tl_end:
        nr = [i for i in range(m) if X[Dl[i]] != rows_R[Dl[i]]]
        if not nr:
            break
        keepR = [Rl[i] for i in range(m) if X[Dl[i]] == rows_R[Dl[i]]]
        w = np.array([rowlift[X[Dl[i]]] for i in nr]) + 1.0
        Bset = [int(v) for v in np.array(nr)[np.argsort(-w * rng.random(len(nr)))[:64]]]
        moved_any = False
        while Bset and _now() < tl_end:
            ok = solve(hint + forb + keepR + [Rl[i] for i in Bset], min(20.0, tl_end - _now()))
            if ok:
                X = decode(S.get_model())
                moved_any = True
                break
            if ok is None:
                Bset = Bset[: len(Bset) // 2]
                continue
            core = set(S.get_core() or [])
            Bn = [i for i in Bset if Rl[i] not in core]
            Bset = Bn if len(Bn) < len(Bset) else Bset[: len(Bset) // 2]
        if not moved_any:
            break
    result["lns"] = stats(X, "after LNS")
    S.delete()
    chg = np.flatnonzero(free & (X != rows_R))
    result.update(rows=X, status="proposal", changes=[(int(g), int(X[g]), float(rowlift[X[g]])) for g in chg],
                  d3=G.d3(X), seconds=round(_now() - T0, 1))
    return result
