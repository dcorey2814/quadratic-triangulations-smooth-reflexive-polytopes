#!/usr/bin/env python3
"""ROUTE.md: what a repro_run.py run looked like.   route_report.py RUN_DIR"""
import json, sys, statistics as S
from pathlib import Path

BANDS = [(8000, 10**9), (4000, 8000), (2000, 4000), (1000, 2000), (500, 1000), (250, 500), (125, 250), (60, 125), (30, 60), (0, 30)]


def med(x): return S.median(x) if x else None
def fmt(x, nd=0):
    if x is None: return "–"
    return f"{x:,.{nd}f}" if isinstance(x, float) else f"{x:,}"
def pct(x, q):
    if not x: return None
    y = sorted(x); return y[min(len(y) - 1, int(q * len(y)))]


def main():
    run = Path(sys.argv[1]).resolve()
    recs = {}
    for l in (run / "ROUTE.jsonl").read_text().splitlines():
        if l.strip():
            r = json.loads(l); recs[(r.get("ev"), r.get("phase"), r.get("round"))] = r        # a redone round or phase replaces its first record
    R = list(recs.values())
    L = ["# The route of this run", ""]
    st = next((r for r in R if r["ev"] == "start"), None)
    if st: L += [f"Start: {st['origin']}; cubic excess {st['excess']:,}. Seed {st['seed']}, {st['workers']} ray workers, {st['round_iters']:,} iterations per worker and round.", ""]
    # ---------------- 1. phases
    L += ["## 1. Phases", "", "| phase | method | excess | rounds / steps | fibres changed | cubic fibres changed | wall time |", "|---:|---|---|---:|---:|---:|---:|"]
    phases = {}
    for r in R:
        if r["ev"] in ("rays", "pair"): phases.setdefault(r["phase"], []).append(r)
    for n in sorted(phases):
        rs = phases[n]
        if rs[0]["ev"] == "rays":
            d2 = [r["fibres_changed"] for r in rs if r.get("fibres_changed") is not None]; c3 = [r["cubic_fibres_changed"] for r in rs if r.get("cubic_fibres_changed") is not None]
            lp = sum(1 for r in rs if r.get("recentred"))
            L.append(f"| {n} | rays{' + LP recentering' if lp else ''} | {rs[0]['e_from']:,} → {rs[-1]['e_to']:,} | {len(rs)} rounds | {fmt(sum(d2)) if d2 else '–'} | {fmt(sum(c3)) if c3 else '–'} | {sum(r['wall_seconds'] for r in rs) / 60:.0f} min |")
        else:
            r = rs[0]
            L.append(f"| {n} | Algorithm 3.11{' (wide joint repair)' if r.get('endgame') else ''} | {r['e_from']:,} → {r['e_to']:,} | {r.get('steps')} steps | {fmt(r.get('fibres_changed'))} | {fmt(r.get('cubic_fibres_changed'))} | {r['wall_seconds'] / 60:.0f} min |")
    L += ["", "*Fibres changed*: degree-two fibres whose selected pair differs between the state at the start and at the end (for a ray phase, summed over its rounds). "
          "*Cubic fibres changed*: cubic fibres whose sets of standard monomials differ (exact).", ""]
    # ---------------- 2. ray rounds
    L += ["## 2. Ray rounds", "", "| phase.round | excess | LP recentering | best of each worker | winner | fibres changed | cubic fibres changed | min |", "|---|---|---|---|---:|---:|---:|---:|"]
    for r in R:
        if r["ev"] != "rays": continue
        rc = r.get("recentred")
        L.append(f"| {r['phase']}.{r['round']} | {r['e_from']:,} → {r['e_to']:,} | {('reused' if rc.get('reused') else '%.0f s' % rc['seconds']) if rc else '–'} | {', '.join('–' if x is None else str(x) for x in r['workers'])} | "
                 f"{'–' if r.get('winner') is None else r['winner']} | {fmt(r.get('fibres_changed'))} | {fmt(r.get('cubic_fibres_changed'))} | {r['wall_seconds'] / 60:.0f} |")
    L.append("")
    # ---------------- 3. what a decrease looks like (all workers)
    rows = []; tot = dict(iterations=0, moves=0, rays=0, cones_evaluated=0, centrings=0); kinds = {}; hr = {}; hf = {}; hrank = {}
    for r in R:
        if r["ev"] != "rays": continue
        for w in range(len(r["workers"])):
            wd = run / r["dir"] / f"w{w:03d}"
            try:
                s = json.loads((wd / "STATS.json").read_text())
            except Exception:
                continue
            tot["iterations"] += s["iterations"]; tot["moves"] += s["moves"]; tot["rays"] += s["rays"]; tot["cones_evaluated"] += s["cones_evaluated"]; tot["centrings"] += s["coordinate_centrings"]
            for k, v in s["moves_by_kind"].items(): kinds[k] = kinds.get(k, 0) + v
            for h, key in ((hr, "rays_per_iteration"), (hf, "fibres_changed_per_move"), (hrank, "cones_along_ray")):
                for k, v in s[key].items(): h[int(k)] = h.get(int(k), 0) + v
            prev = r["e_from"]
            for l in (wd / "stats.jsonl").read_text().splitlines():
                x = json.loads(l)
                if "e" in x:
                    x["from"] = x["e"] + x["de"]; rows.append(x)
    L += ["## 3. The ray search: what one decrease of the excess costs", "",
          "All workers of all rounds. A *decrease* is a new lowest excess of a worker. *Cones entered* counts the cones the height was moved into since the previous decrease "
          "(moves to equal or higher excess included); *rays tried* the directions followed from those cones; *cones evaluated* the cones whose excess was computed along those rays; "
          "*fibres* the degree-two fibres whose selection differs between the two successive best graphs; *path* the selections changed along the way, move by move; "
          "*cubic fibres* those whose number of standard monomials differs between the two graphs (a lower bound for the cubic fibres that differ).", "",
          "| excess before | decreases | mean drop | cones entered (median / 90 % / max) | rays tried (median / 90 %) | cones evaluated (median) | fibres (median / max) | path (median) | cubic fibres (median) | coordinates in the last ray (median) | cones along the last ray (median) |",
          "|---|---:|---:|---|---|---:|---|---:|---:|---:|---:|"]
    for lo, hi in BANDS:
        b = [x for x in rows if lo < x["from"] <= hi]
        if not b: continue
        g = lambda k: [x[k] for x in b if x.get(k) is not None]
        L.append(f"| {('> %s' % format(lo, ',')) if hi > 10**8 else '%s – %s' % (format(lo + 1, ','), format(hi, ','))} | {len(b):,} | {S.mean(g('de')):.2f} | {fmt(med(g('cones')))} / {fmt(pct(g('cones'), .9))} / {fmt(max(g('cones')))} | "
                 f"{fmt(med(g('rays')))} / {fmt(pct(g('rays'), .9))} | {fmt(med(g('evals')))} | {fmt(med(g('d2')))} / {fmt(max(g('d2')))} | {fmt(med(g('path')))} | {fmt(med(g('c3')))} | {fmt(med(g('k')))} | {fmt(med(g('rank')))} |")
    if tot["moves"]:
        L += ["", f"Totals: {tot['iterations']:,} iterations, {tot['moves']:,} moves into another cone ({', '.join(f'{v:,} to {k} excess' for k, v in sorted(kinds.items()))}), "
              f"{tot['rays']:,} rays ({tot['rays'] / max(tot['iterations'], 1):.1f} per iteration), {tot['cones_evaluated']:,} cones evaluated ({tot['cones_evaluated'] / max(tot['rays'], 1):.1f} per ray), "
              f"{tot['centrings']:,} coordinate-wise centrings inside the workers (every 200 moves).", ""]
        def hist(h, title):
            ks = sorted(h); n = sum(h.values())
            lab = lambda k: str(k) if k <= 8 else {16: "9–16", 32: "17–32", 64: "33–64", 128: "65–128", 256: "129–256", 1024: "257–1024", 99999: "> 1024"}.get(k, str(k))
            return [f"**{title}**", "", "| " + " | ".join(lab(k) for k in ks) + " |", "|" + "---:|" * len(ks), "| " + " | ".join(f"{100 * h[k] / n:.0f} %" for k in ks) + " |", ""]
        L += hist(hr, "Rays tried in one iteration (from one cone)") + hist(hrank, "Cones along the chosen ray (1 = the neighbouring cone)") + hist(hf, "Degree-two fibres whose selection changes in one move")
    # ---------------- 4. Algorithm 3.11
    L += ["## 4. Algorithm 3.11, phase by phase", ""]
    recs = []
    for r in R:
        if r["ev"] != "pair": continue
        evs = []
        try: evs = [json.loads(l) for l in (run / r["dir"] / "events.jsonl").read_text().splitlines() if l.strip()]
        except Exception: pass
        L += [f"### Phase {r['phase']}: {r['e_from']} → {r['e_to']}{' (wide joint repair)' if r.get('endgame') else ''} — {r.get('status')}", ""]
        for e in evs:
            k = e["ev"]
            if k == "recentre":
                recs.append((f"phase {r['phase']}, step {e['step']}", e)); L.append(f"- recentering ({e['why']}): {'ok' if e['ok'] else 'no height'}, {e['seconds']} s, smallest gap {e.get('min_gap_before')} → {e.get('min_gap_after')}")
            elif k == "auxiliary":
                L.append(f"- auxiliary graph from G_h at excess {e['e']}: " + (f"built, distance {e['delta']}" if e["built"] else "none found") + f" ({e['seconds']} s)")
            elif k == "nearby":
                L.append(f"- Algorithm 3.7 (level {e['level']}): distance {e['delta_in']} → {e['delta_out']}")
            elif k == "components":
                L.append(f"- components of B(F, G_h) at excess {e['e']} (distance {e['delta']}): " + ", ".join(f"{f} fibres / gain {g}" for f, g in e["components"]))
            elif k == "step":
                aux = e.get("changed_to_auxiliary")
                L.append(f"- **step {e['step']}: {e['e_from']} → {e['e_to']}** by {e['source'].split(' [')[0]}: {e['fibres_changed']} fibres changed"
                         + (f" ({aux} of them to the auxiliary graph's selection)" if aux is not None else "") + f", {e['cubic_fibres_changed']} cubic fibres changed")
        props = [e for e in evs if e["ev"] == "proposal"]
        if props:
            L += ["", "| proposals | tested | with a height | refuted by a dependence | dropped | fibres changed (median) | to the auxiliary graph's selection (median) | dependence terms (median) |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
            for kind in ("component", "union", "joint repair"):
                p = [e for e in props if e["kind"] == kind]
                if not p: continue
                g = lambda k, q=p: [x[k] for x in q if x.get(k) is not None]
                L.append(f"| {kind} | {len(p)} | {sum(1 for x in p if x['outcome'] == 'height')} | {sum(1 for x in p if x['outcome'] == 'dependence')} | {sum(1 for x in p if x['outcome'].startswith('dropped'))} | "
                         f"{fmt(med(g('fibres_changed')))} | {fmt(med(g('changed_to_auxiliary')))} | {fmt(med(g('dependence_terms')))} |")
        if r.get("sat"): L += ["", f"SAT: {r['sat'].get('calls')} solver calls, {r['sat'].get('conflicts'):,} conflicts, {r['sat'].get('limit')} stopped by their conflict budget."]
        L.append("")
    # ---------------- 5. recentering
    L += ["## 5. When recentering happened", "", "| where | excess | seconds | result |", "|---|---:|---:|---|"]
    for r in R:
        if r["ev"] == "rays" and r.get("recentred") and not r["recentred"].get("reused"):
            L.append(f"| before ray round {r['phase']}.{r['round']} | {r['e_from']} | {r['recentred']['seconds']:.0f} | {'ok' if r['recentred']['ok'] else 'no height'} |")
    for where, e in recs:
        L.append(f"| Algorithm 3.11, {where} ({e['why']}) | | {e['seconds']} | {'ok' if e['ok'] else 'no height'} |")
    L += ["", "Inside every ray worker each height is also moved to a random point of its own interval every 200 moves (no LP); the count is in section 3.", ""]
    v = next((r for r in R if r["ev"] == "verified"), None)
    if v: L += ["## 6. Verification", "", v["message"], ""]
    (run / "ROUTE.md").write_text("\n".join(L) + "\n")
    print("\n".join(L[:40]))


if __name__ == "__main__":
    main()
