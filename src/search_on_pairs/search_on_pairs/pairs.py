"""Algorithm 3.11 of the paper (search on pairs).

The loop below has six internal steps, Q1-Q6; they correspond to the steps of Algorithm 3.11 as follows.

    Q1  h = h0.
    Q2  if e(G_h) = 0 go to Q6.                                                        (P4, first half)
    Q3  move the auxiliary graph: Algorithm 3.9 (`nearby.nearby_search`) applied to G' and G_h.     (P1)
    Q4  proposals: G_h with the selections of G' adopted on a union of connected components of
        B(G', G_h) (Lemma 3.10), and SAT proposals of changes in a few quadratic fibres that lower the
        cubic excess (`blocksat.block_sat`, the further SAT search of Section 4.4); proposals with m > 0
        or e >= e(G_h) are dropped.                                                     (P2)
    Q5  for each proposal decide realizability exactly (`gate.gate`: a height satisfying (3.2), or a
        dependence (3.5)); the first one with a height h' replaces h (recentred) and the run returns to Q2;
        if none has one, return h; the caller (src/height_search) then runs Algorithm 3.8.    (P2, P3)
    Q6  check Proposition 3.6 for G_h and h (`certify.certify`); return the certificate.   (P4)

How this differs from version 1's `endgame` (the September 2026 program qtflag (not included)), which implemented Q4-Q5 only:

  * Q3 is inside the loop: the auxiliary graph is moved towards every new G_h (version 1 kept one fixed donor;
    the refresh lived in the September 2026 driver (not included)).  If no auxiliary graph is supplied, one is made from G_h by
    `repair.flag_find` and then passed through Algorithm 3.9.
  * Q4 tests the individual components first and then their unions (the paper's order; version 1 tried the
    full union first and then adopted single components cumulatively, so most unions were never tested).
    The first union tested is that of the components that have a height individually; if it has none, the
    best single component is adopted.  When no single component has a height, the full union and then the
    unions by increasing size are tested, up to `union_cap`.
    By Lemma 3.10 the excess of a union is e(G_h) minus the sum of its components' gains, so unions are ranked
    and filtered without recounting; a recount still confirms every accepted graph.
  * Imposed hyperplanes: G_h0 and F must select no crossing pair, no proposal may, and the gate refuses one
    that does (version 1 ignored the walls and could return heights whose graph crosses them).
  * Exact dependences (3.5) are kept as patterns: a later proposal containing a refuted pattern is dropped
    without a linear programme, and the fibres a dependence names are released in the following joint
    repairs (version 1 used dependences only as SAT clauses).
  * Q6 is part of the run.
  * Q5's third outcome: when the gate can neither produce a height nor an exact dependence within its limits
    the proposal is set aside and counted (`inconclusive`); the summary says so, since Algorithm 3.11 as stated
    assumes an exact decision.

After every accepted step the height is re-centred in its cone (Section 3.4), which keeps the heights small and
makes "pairs of small height" meaningful for the next domains.  This is not part of Algorithm 3.11;
`recentre_heights=False` (`--no-recentre`) runs the algorithm without it (on four-dimensional terminals of a
few hundred points the re-centring LP is about four fifths of the run time).
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

from .blocks import coupling_blocks, duplicates, splice
from .blocksat import block_sat
from .certify import certify
from .nearby import nearby_search
from .gate import gate
from .model import Geometry, write_json
from .recentre import centre
from .repair import flag_find

__all__ = ["search_on_pairs", "DEFAULT_SCHEDULE"]

# the "fixed finite set" of joint-repair domains of Q4 (the schedule of version 1)
DEFAULT_SCHEDULE = [
    dict(dups="all", topk=12, lcap=300.0, ring=0),
    dict(block="each", topk=12, lcap=300.0, ring=0),
    dict(dups="all", topk=12, lcap=300.0, ring=1),            # added 2026-11-22: at excess 5 on T(3,5) the entries with ring 0 have no solution
    dict(dups="each", topk=20, lcap=1000.0, ring=0, touch=True, allow_partial=True, min_fix=1),
    dict(dups="all", topk=12, lcap=300.0, ring=0, touch=True),
    dict(dups="all", topk=20, lcap=1000.0, ring=0, touch=True, allow_partial=True, min_fix=1),
    dict(block="each", topk=12, lcap=300.0, ring=1),
    dict(dups="each", topk=20, lcap=1000.0, ring=1, allow_partial=True, min_fix=1),
    dict(dups="all", topk=20, lcap=3000.0, ring=0, touch=True, allow_partial=True, min_fix=1),
]


def _contains_pattern(G: Geometry, cert, rows):
    """does the graph `rows` select every winner the dependence names? (then it has no height)"""
    for item in cert:
        a, b = int(item["winner"][0]), int(item["winner"][1])
        if a == b:
            continue
        r = int(G.row_of(a, b))
        if rows[G.fid[r]] != r:
            return False
    return True


def _cert_fibres(G: Geometry, cert):
    out = set()
    for item in cert:
        for key in ("winner", "alternative"):
            a, b = int(item[key][0]), int(item[key][1])
            if a != b:
                out.add(int(G.fid[int(G.row_of(a, b))]))
    return out


def search_on_pairs(G: Geometry, h0, *, aux_rows=None, out_dir, seconds=3600.0, gate_seconds=300.0, recentre_seconds=300.0,
                nearby_seconds=120.0, aux_seconds=120.0, union_cap=64, sat_schedule=None, sat_seconds=60.0,
                aux_max_excess=80, max_released=4000, recentre_heights=True, certificates=None, log=print,
                repair_retries=0, max_vars=12_000, max_triangles=300_000, certify_final=True):
    """Run Algorithm 3.11 from the heights h0.  Returns a summary dict (also written to out_dir/SUMMARY.json);
    the accepted graphs are written as STEPnnn_SCOREeeee.candidate.json.gz and a certificate, when Q6 succeeds,
    as CERTIFICATE.json.gz."""
    T0 = time.time()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    certs = list(certificates or [])
    count = {"nearby_calls": 0, "auxiliary_built": 0, "gates": 0, "strict": 0, "dependences": 0, "inconclusive": 0,
             "dropped_by_pattern": 0, "dropped_by_excess": 0, "joint_repairs": 0, "joint_repair_proposals": 0,
             "component_proposals": 0, "union_proposals": 0}
    spent = {"nearby": 0.0, "auxiliary": 0.0, "gate": 0.0, "joint_repair": 0.0, "recentre": 0.0}
    remaining = lambda: seconds - (time.time() - T0)
    import json as _json
    def ev(_ev, **kw):
        """one line of events.jsonl (statistics; `t` is wall-clock seconds and is not part of the deterministic record)"""
        try:
            with open(out / "events.jsonl", "a") as f:
                f.write(_json.dumps({"ev": _ev, "step": locals_["step"], "t": round(time.time() - T0, 1), **kw}, separators=(",", ":"), default=str) + "\n")
        except Exception:
            pass
    locals_ = {"step": 0}

    # ----- Q1
    h = np.asarray(h0, dtype=np.int64)
    rows, min_gap, _ = G.winners(h)
    if not G.admissible(rows):
        raise ValueError("G_h0 must satisfy (3.1) and select no pair crossing an imposed hyperplane")
    stats = G.d3(rows)
    if stats["missing"]:
        raise ValueError("m(G_h0) > 0: the point configuration is not what Lemma 3.3 assumes (is P integrally closed in degree 3?)")
    e0 = stats["excess"]
    log(f"Q1: e(G_h0) = {e0}, {G.N} points, {len(G.walls)} imposed hyperplanes ({G.n_crossing_rows} crossing pairs excluded)")

    def recentre(why, force=False):
        nonlocal h
        if not recentre_heights and not force:
            return
        t = time.time()
        hz, rep = centre(G, h, seconds=max(10.0, min(recentre_seconds, remaining())), log=None)
        spent["recentre"] += time.time() - t
        ev("recentre", why=why, ok=hz is not None, seconds=round(time.time() - t, 1), min_gap_before=rep.get("min_gap_before"), min_gap_after=rep.get("min_gap_after"),
           max_abs_after=rep.get("max_abs_after"), lp_rounds=rep.get("rounds"), lp_rows=rep.get("active_rows"), fallback=rep.get("fallback"), outcome=rep.get("outcome"))
        if hz is not None:
            h = hz
            log(f"  re-centred ({why}): min gap {rep['min_gap_before']} -> {rep['min_gap_after']}, max |h| {rep['max_abs_after']}"
                + (" (random first rows)" if rep.get("fallback") else ""))
        else:
            log(f"  re-centring ({why}) gave no height in {time.time() - t:.0f} s ({rep.get('outcome')}); the height is kept")

    if e0 > 0 and (np.abs(h).max() >= 2 ** 30 or (min_gap is not None and min_gap < 8)):
        recentre("start")
    step = 0
    ev("start", excess=int(e0), duplicated_cubic_fibres=int(stats.get("duplicate_targets", -1)))
    write_json(out / f"STEP{step:03d}_SCORE{e0:04d}.candidate.json.gz", G.candidate(h, rows, provenance="pair search start"))
    F = None
    if aux_rows is not None:
        F = np.asarray(aux_rows, dtype=np.int64)
        sF = G.d3(F)
        if sF["excess"] or sF["missing"] or not G.admissible(F):
            log("the supplied auxiliary graph is not an admissible 3-consistent graph; ignored")
            F = None
    status = None
    history = [e0]

    def test_proposal(X, label):
        """Q5 for one proposal: None, or (heights, recount) when (3.2) has an exact solution for it."""
        sx = G.d3(X)
        _chg = (X != rows) & ~G.square_forced
        _info = dict(label=label, kind=("component" if label.startswith("component") else "union" if label.startswith("union") else "joint repair"),
                     e_from=int(stats["excess"]), e_proposed=int(sx["excess"]), fibres_changed=int(_chg.sum()),
                     changed_to_auxiliary=(int((_chg & (X == F)).sum()) if F is not None else None))
        if sx["missing"] or sx["excess"] >= stats["excess"]:
            count["dropped_by_excess"] += 1
            ev("proposal", outcome="dropped: excess not lower", **_info)
            return None
        if any(_contains_pattern(G, c, X) for c in certs):
            count["dropped_by_pattern"] += 1
            ev("proposal", outcome="dropped: contains a refuted pattern", **_info)
            return None
        t = time.time()
        res = gate(G, h, X, seconds=max(5.0, min(gate_seconds, remaining())), log=None)
        spent["gate"] += time.time() - t
        count["gates"] += 1
        cls = res["classification"]
        ev("proposal", outcome={"STRICT_CANDIDATE": "height", "EXACT_GLOBAL_INFEASIBLE": "dependence"}.get(cls, cls), lp_rounds=res.get("rounds"), lp_rows=res.get("rows"),
           lp_seconds=res.get("seconds"), dependence_terms=(len(res["obstruction"]) if res.get("obstruction") else None), **_info)
        log(f"  Q5 {label}: e = {sx['excess']}, {cls} ({res['rounds']} rounds, {res['rows']} rows, {res['seconds']} s)")
        if cls == "STRICT_CANDIDATE":
            hz = np.array(res["heights"], dtype=np.int64)
            rz, _, _ = G.winners(hz)
            if not np.array_equal(rz, X) or not G.admissible(rz):
                raise RuntimeError("internal error: the gate's heights do not select the proposal")
            count["strict"] += 1
            return hz, sx
        if cls == "EXACT_GLOBAL_INFEASIBLE":
            certs.append(res["obstruction"])
            release_now.update(_cert_fibres(G, res["obstruction"]))
            count["dependences"] += 1
            write_json(out / "dependences.json", certs, indent=1)
        elif cls == "INCONCLUSIVE":
            count["inconclusive"] += 1
        return None

    def accept(X, found, label):
        nonlocal h, rows, stats, step
        _e_before = int(stats["excess"]); _d2 = int(((X != rows) & ~G.square_forced).sum()); _c3, _mono = G.cubic_difference(rows, X)
        _toF = int((((X != rows) & ~G.square_forced) & (X == F)).sum()) if F is not None else None
        h, stats = found
        rows = X.copy()
        step += 1
        locals_["step"] = step
        ev("step", source=label, e_from=_e_before, e_to=int(stats["excess"]), fibres_changed=_d2, changed_to_auxiliary=_toF, cubic_fibres_changed=_c3, standard_monomials_changed=_mono)
        history.append(stats["excess"])
        write_json(out / f"STEP{step:03d}_SCORE{stats['excess']:04d}.candidate.json.gz", G.candidate(h, rows, provenance=label))

    def gate_proposal(X, label):
        found = test_proposal(X, label)
        if found is None:
            return False
        accept(X, found, label)
        return True

    while True:
        # ----- Q2
        if stats["excess"] == 0:
            break
        if remaining() <= 0:
            status = "time limit"
            break
        release_now = set()            # fibres named by dependences against the current G_h
        # ----- Q3
        t = time.time()
        if F is None and stats["excess"] > aux_max_excess:
            log(f"Q3: e(G_h) = {stats['excess']} > {aux_max_excess}: no auxiliary graph is built at this excess (joint repairs only)")
        elif F is None:
            try:
                res = flag_find(G, h, rows, topk=6, touch=True, rounds=6, round_seconds=max(2.0, min(aux_seconds, remaining() / 2)),
                                lns_seconds=max(2.0, min(aux_seconds / 2, remaining() / 12)), max_active=4 * max_released, log=None)
                F = res.get("rows")
            except Exception as exc:                       # an instance too large for the repair: no auxiliary graph this round
                log(f"Q3: no auxiliary graph ({exc})")
                F = None
            spent["auxiliary"] += time.time() - t
            if F is not None:
                count["auxiliary_built"] += 1
                log(f"Q3: auxiliary graph built from G_h, delta = {int(((F != rows) & ~G.square_forced).sum())}, {time.time() - t:.0f} s")
                ev("auxiliary", built=True, delta=int(((F != rows) & ~G.square_forced).sum()), seconds=round(time.time() - t, 1), e=int(stats["excess"]))
                write_json(out / f"AUXILIARY_step{step:03d}.json.gz", {"schema": "qtflag.graph.v1", "problem": G.name, "problem_sha256": G.problem_sha256,
                           "selected_edges_by_offdiagonal_fiber": G.edges_from_rows(F).tolist(), "provenance": "pair search Q3: auxiliary graph built from G_h"})
            else:
                log(f"Q3: no auxiliary graph found in {time.time() - t:.0f} s (time limit of a round: {max(2.0, min(aux_seconds, remaining() / 2)):.0f} s)")
                ev("auxiliary", built=False, seconds=round(time.time() - t, 1), e=int(stats["excess"]))
        if F is not None:
            t = time.time()
            for levels in (1, 2):
                if remaining() <= 0:
                    break
                box = nearby_search(G, F, rows, h, topk=4, levels=levels, budget=max(2.0, min(nearby_seconds, remaining() / 8)),
                               max_active=4 * max_released, log=None)
                count["nearby_calls"] += 1
                ev("nearby", level=levels, delta_in=int(box["distance_in"]), delta_out=int(box["hamming_to_ref"]), e=int(stats["excess"]))
                if box["hamming_to_ref"] < box["distance_in"]:
                    log(f"Q3: Algorithm 3.9 (levels {levels}): delta {box['distance_in']} -> {box['hamming_to_ref']}")
                F = box["rows"]
            spent["nearby"] += time.time() - t
        # ----- Q4 / Q5
        accepted = False
        if F is not None:
            blocks = coupling_blocks(G, rows, F)
            gains = []
            for b in blocks:
                sx = G.d3(splice(G, rows, F, b["fibres"]))
                gains.append(stats["excess"] - sx["excess"])
            log("Q4: components of B(F, G_h): " + (", ".join(f"{b['name']}({len(b['fibres'])} fibres, gain {g})" for b, g in zip(blocks, gains)) or "none"))
            ev("components", e=int(stats["excess"]), delta=int(sum(len(b["fibres"]) for b in blocks)), components=[[len(b["fibres"]), int(g)] for b, g in zip(blocks, gains)])
            order = sorted(range(len(blocks)), key=lambda i: (-gains[i], len(blocks[i]["fibres"])))
            # individual components first: every component with positive gain is tested on its own
            good = []
            for i in order:
                if gains[i] <= 0 or remaining() <= 0:
                    continue
                count["component_proposals"] += 1
                X = splice(G, rows, F, blocks[i]["fibres"])
                found = test_proposal(X, f"component {blocks[i]['name']}")
                if found is not None:
                    good.append((i, X, found))
            # then the union of the components that have a height individually (it needs its own test); if that
            # union has none, the best single component is adopted and the run returns to Q2
            if len(good) >= 2 and remaining() > 0:
                count["union_proposals"] += 1
                fibres = [f for i, _, _ in good for f in blocks[i]["fibres"]]
                label = "union " + "+".join(blocks[i]["name"] for i, _, _ in good)
                accepted = gate_proposal(splice(G, rows, F, fibres), label)
            if not accepted and good:
                i, X, found = good[0]
                accept(X, found, f"component {blocks[i]['name']}")
                accepted = True
            # then unions: the full union, then by increasing size (Lemma 3.10: gains add)
            if not accepted and len(blocks) >= 2:
                def unions():
                    yield tuple(range(len(blocks)))
                    for size in range(2, len(blocks)):
                        for comb in itertools.combinations(order, size):
                            yield comb
                tried = 0
                for comb in unions():
                    if tried >= union_cap or remaining() <= 0:
                        break
                    if sum(gains[i] for i in comb) <= 0:
                        continue
                    tried += 1
                    count["union_proposals"] += 1
                    fibres = [f for i in comb for f in blocks[i]["fibres"]]
                    if gate_proposal(splice(G, rows, F, fibres), "union " + "+".join(blocks[i]["name"] for i in comb)):
                        accepted = True
                        break
        # joint repairs (Section 3.4) with the fixed schedule of domains
        if not accepted:
            for cfg in (sat_schedule or DEFAULT_SCHEDULE):
                if accepted or remaining() <= 0:
                    break
                cfg = dict(cfg)
                if cfg.get("dups") == "each":
                    cfg.pop("dups")
                    targets = [dict(dups=[i]) for i in range(len(duplicates(G, rows)[0]))]
                elif cfg.get("block") == "each":
                    cfg.pop("block")
                    if F is None:
                        continue
                    targets = [dict(block=b["name"]) for b in coupling_blocks(G, rows, F)]
                else:
                    targets = [dict()]
                for tgt in targets:
                    if remaining() <= 0:
                        break
                    opts = {**cfg, **tgt}
                    too_large = False
                    # J5: a refuted proposal adds its dependence to the list, and the same search is run again with it
                    # (repair_retries times; 0 = one proposal per domain, as before 2026-11-22)
                    for attempt in range(1 + repair_retries):
                        if remaining() <= 0:
                            break
                        t = time.time()
                        res = block_sat(G, h, rows, rows_F=F, certificates=certs, release=release_now, log=None, max_released=max_released,
                                        max_vars=max_vars, max_triangles=max_triangles,
                                        base_seconds=max(2.0, min(sat_seconds, remaining())), scan_seconds=max(2.0, min(sat_seconds, remaining())),
                                        lns_seconds=max(2.0, min(sat_seconds / 2, remaining())), **opts)
                        spent["joint_repair"] += time.time() - t
                        count["joint_repairs"] += 1
                        if res.get("rows") is None:
                            if res.get("status") == "too_large":
                                count["joint_repairs_too_large"] = count.get("joint_repairs_too_large", 0) + 1
                                too_large = True
                            break
                        count["joint_repair_proposals"] += 1
                        label = "joint repair [" + ", ".join(f"{k}={v}" for k, v in opts.items()) + "]" + (f" (retry {attempt})" if attempt else "")
                        deps_before = count["dependences"]
                        if gate_proposal(res["rows"], label):
                            accepted = True
                            break
                        if count["dependences"] == deps_before:      # dropped or inconclusive: the same search would return the same proposal
                            break
                    if accepted or too_large:
                        break
        if not accepted:
            status = "time limit" if remaining() <= 0 else "no proposal admits a height"
            break
        log(f"Q2: e(G_h) = {stats['excess']} after step {step}")
        if stats["excess"] > 0:
            recentre("after an accepted step")

    summary = {"schema": "search_on_pairs.v1", "problem": G.name, "start_excess": e0, "excess": stats["excess"], "steps": step,
               "excess_history": history, "counts": count, "seconds_by_phase": {k: round(v, 2) for k, v in spent.items()},
               "dependences": len(certs)}
    # ----- Q6
    if stats["excess"] == 0 and not certify_final:
        status = "zero excess (Proposition 3.6 not checked here)"       # T(3,5): 5,128,095 simplices are for the Julia checker
    elif stats["excess"] == 0:
        if np.abs(h).max() >= 2 ** 40:
            recentre("before Q6: heights too large for the 64-bit check", force=True)
        t_cert = time.time()
        cert = certify(G, h, with_simplices=True, log=None)
        summary["certificate"] = cert["status"]
        summary["certify_seconds"] = round(time.time() - t_cert, 3)
        if cert["status"] == "CERTIFIED":
            write_json(out / "CERTIFICATE.json.gz", cert)
            status = "certified"
        else:
            summary["certificate_reason"] = cert.get("reason")
            status = "zero excess but Proposition 3.6 fails"
        log(f"Q6: {cert['status']}" + (f" ({cert.get('reason')})" if cert["status"] != "CERTIFIED" else f", {cert['maximal_cliques']['count']} simplices"))
    summary["status"] = status
    from . import satutil as _su
    summary["deterministic"] = bool(_su.DET); summary["sat"] = dict(_su.TOTAL)
    ev("end", status=status, e_from=int(e0), e_to=int(stats["excess"]), steps=step, counts=count, sat=dict(_su.TOTAL), seconds_by_phase={k: round(v, 1) for k, v in spent.items()})
    summary["seconds"] = round(time.time() - T0, 2)
    write_json(out / "SUMMARY.json", summary, indent=1)
    write_json(out / "FINAL.candidate.json.gz", G.candidate(h, rows, provenance=f"pair search: {status}"))
    log(f"end: {status}; e {e0} -> {stats['excess']} in {step} steps, {count['gates']} gates "
        f"({count['strict']} heights, {count['dependences']} dependences, {count['inconclusive']} inconclusive), {summary['seconds']} s")
    return summary
