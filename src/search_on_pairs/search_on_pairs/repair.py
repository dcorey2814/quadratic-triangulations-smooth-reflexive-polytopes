"""An initial auxiliary graph: a 3-consistent graph near a height graph G_h, by core-guided exact-cover repair.

Version 2.  The paper's Algorithm 3.9 starts from a given auxiliary graph F; when none is supplied this module
makes one from G_h itself.  Difference from the September 2026 program qtflag (not included): the domains exclude pairs crossing an
imposed hyperplane and the result is checked for (3.1) and the hyperplanes, so that it is a legal input of
Algorithms 3.9 and 3.11 (version 1 ignored the walls).  "Anchor"/R below is G_h with its height h.


The campaign's first flag triangulations came from a framing seed and a carrier-repair walk, and the
later ones from boxing an existing flag towards the current anchor.  This module needs no seed: it
releases the fibres around the anchor's duplicate targets, lets each released fibre choose among its
cheapest rows (by the anchor's height sums, no lift cap), and asks the SAT solver for an exact-once
cubic cover.  Targets already carried by a *frozen* fibre (one not released) get a selector literal
guarding "no second carrier here"; when the instance is unsatisfiable, the selectors in the solver's
core name the frozen carriers that block every repair, and their fibres are released for the next
round (the mechanism of `nbhd_core.py`).  A model is a D3-clean graph — a flag-triangulation
candidate — close to the anchor; a large-neighbourhood descent then returns released fibres to the
anchor's rows where possible, so the result is as near the anchor as this neighbourhood allows.

The result is a donor graph for the endgame (its coupling blocks are gated there), not a certificate;
it need not be regular, and it is not geometrically audited here.
"""
from __future__ import annotations

import threading
import time

import numpy as np
from pysat.solvers import Solver

from .blocks import duplicates
from .model import Geometry
from .satutil import timed_solve, now as _now

__all__ = ["flag_find"]


def flag_find(G: Geometry, h, rows_R, *, topk=20, ring=0, touch=False, rounds=8, round_seconds=300.0, lns_seconds=120.0,
              max_active=40_000, solver_name="cadical195", seed=1, log=None):
    """Returns dict(rows=D3-clean graph or None, changes, released, rounds, d3, seconds)."""
    T0 = _now()
    say = log or (lambda *a, **k: None)
    h = np.asarray(h, dtype=np.int64)
    rows_R = np.asarray(rows_R, dtype=np.int64)
    n, NF = G.N, G.NF
    free = ~G.square_forced
    pa, pb, fid, K = G.pa, G.pb, G.fid, G.key
    H = G.pair_sums(h)
    dup_keys, dup_counts, statsR = duplicates(G, rows_R)
    _, uqR, ucR = G.d3(rows_R, with_targets=True)
    keysR, triplesR = G.carriers(rows_R)
    say(f"anchor excess {statsR['excess']} ({len(dup_keys)} duplicate targets)")
    if statsR["missing"]:
        raise ValueError("the anchor has missing targets")
    if not G.admissible(rows_R):
        raise ValueError("the height graph must satisfy (3.1) and select no pair crossing an imposed hyperplane")
    crossing = G.crossing
    # initial release: fibres whose R winner has both endpoints among the duplicate carriers' vertices
    V = np.zeros(n, dtype=bool)
    hit = np.isin(keysR, dup_keys)
    for col in range(3):
        V[triplesR[hit, col]] = True
    for _ in range(ring):
        touched = free & (V[pa[rows_R]] | V[pb[rows_R]])
        V2 = V.copy()
        V2[pa[rows_R[touched]]] = True
        V2[pb[rows_R[touched]]] = True
        V = V2
    rel = free & ((V[pa[rows_R]] | V[pb[rows_R]]) if touch else (V[pa[rows_R]] & V[pb[rows_R]]))
    # fibres of the duplicate carriers themselves are always released
    for col_pair in ((0, 1), (0, 2), (1, 2)):
        u, v = triplesR[hit, col_pair[0]], triplesR[hit, col_pair[1]]
        ok = u != v
        rel[fid[G.row_of(u[ok], v[ok])]] = True
    rel &= free
    result = {"rows": None, "rounds": 0}
    rng = np.random.default_rng(seed)
    for rnd in range(rounds):
        Dl = np.flatnonzero(rel)
        m = len(Dl)
        if m > max_active:
            say(f"round {rnd}: {m} released fibres exceed max_active {max_active}; stopping")
            break
        # domains: R row first, then the cheapest rows by H
        dom = []
        for g in Dl.tolist():
            grp = G.fibre_rows(g)
            grp = grp[~crossing[grp]]
            grp = grp[np.argsort(H[grp], kind="stable")][:topk]
            d = [int(rows_R[g])] + [int(r) for r in grp if r != rows_R[g]]
            dom.append(np.array(d, dtype=np.int64))
        sizes = np.array([len(d) for d in dom], dtype=np.int64)
        off = np.r_[0, np.cumsum(sizes)]
        vrows = np.concatenate(dom)
        nvar = len(vrows)
        rowvar = np.zeros(G.M, dtype=np.int64)
        rowvar[vrows] = np.arange(1, nvar + 1)
        fixrows = rows_R[free & ~rel]
        allrows = np.r_[fixrows, vrows]
        B = G._bits(pa[allrows], pb[allrows])
        va, vb = pa[vrows], pb[vrows]
        codes = []
        for i, x in G.common_neighbours(B, va, vb):
            tri = np.sort(np.stack([va[i], vb[i], x], axis=1), axis=1)
            codes.append((tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2])
        codes = np.unique(np.concatenate(codes)) if codes else np.zeros(0, dtype=np.int64)
        t0_, t1_, t2_ = codes // (n * n), (codes // n) % n, codes % n
        L = np.stack([rowvar[G.row_of(t0_, t1_)], rowvar[G.row_of(t0_, t2_)], rowvar[G.row_of(t1_, t2_)]], axis=1)
        tk = K[t0_] + K[t1_] + K[t2_]
        one = np.arange(1, nvar + 1)
        z = np.zeros(nvar, dtype=np.int64)
        ck = np.concatenate([tk, 2 * K[va] + K[vb], K[va] + 2 * K[vb]])
        Lc = np.concatenate([L, np.stack([one, z, z], 1), np.stack([one, z, z], 1)])
        isR = np.zeros(nvar + 1, dtype=bool)
        isR[off[:-1] + 1] = True
        isR[0] = True
        Rpresent = np.all(isR[Lc], axis=1)
        uy, yi = np.unique(ck, return_inverse=True)
        pos = np.minimum(np.searchsorted(uqR, uy), len(uqR) - 1)
        Rcnt = np.where(uqR[pos] == uy, ucR[pos], 0)
        fixed = Rcnt - np.bincount(yi, weights=Rpresent, minlength=len(uy)).astype(np.int64)
        say(f"round {rnd}: released {m}, variables {nvar}, coupled targets {len(uy)}, variable triangles {len(L)}")
        S = Solver(name=solver_name)
        # fibre exactly-one (vectorised by domain size)
        for size in np.unique(sizes):
            fs = np.flatnonzero(sizes == size)
            ids = off[fs][:, None] + np.arange(1, size + 1)[None, :]
            S.append_formula(ids.tolist())
            for p_ in range(size):
                for q_ in range(p_ + 1, size):
                    S.append_formula(np.stack([-ids[:, p_], -ids[:, q_]], 1).tolist())
        # carrier literals: single-variable carriers are their variable; multi-variable carriers get an
        # auxiliary t with t <-> (v1 & v2 [& v3])
        nvars_car = (Lc > 0).sum(1)
        multi = np.flatnonzero(nvars_car >= 2)
        top = nvar
        aux = np.arange(top + 1, top + 1 + len(multi))
        top += len(multi)
        lit = Lc.max(axis=1)                      # the single variable of a one-variable carrier
        lit[multi] = aux
        Lm = -np.sort(-Lc[multi], axis=1)          # nonzero variables first
        for col in range(3):
            sel_ = Lm[:, col] > 0
            if sel_.any():
                S.append_formula(np.stack([-aux[sel_], Lm[sel_, col]], 1).tolist())
        for k in (2, 3):
            sel_ = nvars_car[multi] == k
            if sel_.any():
                block = np.concatenate([aux[sel_][:, None], -Lm[sel_][:, :k]], axis=1)
                S.append_formula(block.tolist())
        # per-target constraints
        selectors = {}
        ordr = np.argsort(yi, kind="stable")
        ys_ = yi[ordr]
        bnd = np.r_[0, np.flatnonzero(np.diff(ys_)) + 1, len(ys_)]
        lits_sorted = lit[ordr]
        counts = bnd[1:] - bnd[:-1]
        tgt = ys_[bnd[:-1]]
        fx_t = fixed[tgt]
        # targets with a frozen carrier: guarded "no variable carrier"
        guarded = np.flatnonzero(fx_t >= 1)
        if len(guarded):
            sel_ids = np.arange(top + 1, top + 1 + len(guarded))
            top += len(guarded)
            for sid, j in zip(sel_ids.tolist(), guarded.tolist()):
                selectors[sid] = int(tgt[j])
            reps = np.repeat(sel_ids, counts[guarded])
            lit_g = np.concatenate([lits_sorted[bnd[j]:bnd[j + 1]] for j in guarded])
            S.append_formula(np.stack([-reps, -lit_g], 1).tolist())
        # open targets: exactly one variable carrier
        open_t = np.flatnonzero(fx_t == 0)
        for j in open_t.tolist():
            tl = lits_sorted[bnd[j]:bnd[j + 1]].tolist()
            S.add_clause(tl)
            k = len(tl)
            if k <= 6:
                for p_ in range(k):
                    for q_ in range(p_ + 1, k):
                        S.add_clause([-tl[p_], -tl[q_]])
            else:
                sq = list(range(top + 1, top + k))
                top += k - 1
                S.add_clause([-tl[0], sq[0]])
                for q_ in range(1, k - 1):
                    S.add_clause([-tl[q_], sq[q_]]); S.add_clause([-sq[q_ - 1], sq[q_]]); S.add_clause([-tl[q_], -sq[q_ - 1]])
                S.add_clause([-tl[k - 1], -sq[k - 2]])
        frozen_dups = int(((fixed >= 2)).sum())
        Rl = (off[:-1] + 1).astype(int).tolist()
        try:
            S.set_phases(Rl)
        except Exception:
            pass

        def solve(asm, sec):
            return timed_solve(S, asm, sec)

        def decode(model):
            mv = np.array(model[:nvar]) > 0
            X = rows_R.copy()
            for i in range(m):
                on = np.flatnonzero(mv[off[i]:off[i + 1]])
                X[Dl[i]] = dom[i][on[0]]
            return X

        sels = sorted(selectors)
        t_round = _now()
        ok = solve(sels, round_seconds) if frozen_dups == 0 else False
        say(f"  frozen duplicates {frozen_dups}; solve: {ok} ({_now() - t_round:.0f} s)")
        if ok:
            X = decode(S.get_model())
            # LNS: return fibres to R
            tl_end = _now() + lns_seconds
            while _now() < tl_end:
                nr = [i for i in range(m) if X[Dl[i]] != rows_R[Dl[i]]]
                if not nr:
                    break
                keepR = [Rl[i] for i in range(m) if X[Dl[i]] == rows_R[Dl[i]]]
                batch = [int(v) for v in rng.permutation(nr)[:64]]
                moved = False
                while batch and _now() < tl_end:
                    ok2 = solve(sels + keepR + [Rl[i] for i in batch], min(20.0, tl_end - _now()))
                    if ok2:
                        X = decode(S.get_model())
                        moved = True
                        break
                    if ok2 is None:
                        batch = batch[: len(batch) // 2]
                        continue
                    core = set(S.get_core() or [])
                    nb = [i for i in batch if Rl[i] not in core]
                    batch = nb if len(nb) < len(batch) else batch[: len(batch) // 2]
                if not moved:
                    break
            S.delete()
            st = G.d3(X)
            chg = np.flatnonzero(free & (X != rows_R))
            if st["excess"] or st["missing"] or not G.admissible(X):
                raise RuntimeError("internal error: the repaired graph is not an admissible 3-consistent graph")
            result.update(rows=X, changes=[int(g) for g in chg.tolist()], released=int(m), rounds=rnd + 1, d3=st,
                          seconds=round(_now() - T0, 1))
            say(f"  D3-clean graph at distance {len(chg)} from the anchor (excess {st['excess']}, missing {st['missing']})")
            return result
        # UNSAT (or frozen duplicates): release the frozen carriers named by the core, or of the frozen duplicates
        if ok is False and frozen_dups == 0:
            core = [x for x in (S.get_core() or []) if x in selectors]
            targets = [selectors[x] for x in core]
            say(f"  unsat; core names {len(targets)} frozen-carrier targets")
        else:
            targets = [int(y) for y in np.flatnonzero(fixed >= 2)]
            if ok is None:
                say("  round budget exhausted before a verdict; releasing around the frozen duplicates")
        S.delete()
        if not targets:
            say("  no selector in the core: cannot extend the neighbourhood")
            break
        tkeys = uy[np.array(targets, dtype=np.int64)]
        hitT = np.isin(keysR, tkeys)
        newly = np.zeros(NF, dtype=bool)
        for col_pair in ((0, 1), (0, 2), (1, 2)):
            u, v = triplesR[hitT, col_pair[0]], triplesR[hitT, col_pair[1]]
            okp = u != v
            newly[fid[G.row_of(u[okp], v[okp])]] = True
        newly &= free & ~rel
        if not newly.any():
            say("  nothing new to release")
            break
        rel |= newly
        say(f"  released {int(newly.sum())} more fibres")
    result.update(seconds=round(_now() - T0, 1))
    return result
