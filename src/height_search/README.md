# height_search — the height search of the paper (Algorithm 3.8): engine, workers, node driver, checkers

This folder is the height search of Section 3.4 (Algorithm 3.8): an exact C engine that moves integer heights along
rays through the cones of minimum height graphs and keeps the cubic excess up to date, two search workers built on
it, a node driver, the default starting height (Lemma 3.7, `default_start.py`), and two independent checkers of
Proposition 3.6. The engine is called `qtn` (`qtncore.c`, `qtn.py`, `libqtn.so`), and projection certificates label
terminals found by it `qtn_height_search`. Files written before 2026-11-30 may name this folder `src/qtn` or
`src/qtn2` (docs/PROVENANCE.md).

| program | what it is | used for |
|---|---|---|
| `qtncore.c` → `libqtn.so`, `qtn.py` | the exact engine and its ctypes wrapper (one copy, shared by both workers) | everything below |
| `search.py` | version 1 worker: rays with the penalty-guided move rule, coordinate-wise random re-centring, region-first phases, shared pool, `--clock iters`/`--stats` for repeatable runs | the 36 searched dimension-9 hard cases, the last four dimension-8 cases, every T(3,5) descent (September and November) |
| `run_node.py` | node driver: many `search.py` workers with a shared pool, an LP re-centring lane and a block lane (both need `src/search_on_pairs`) | the cluster and laptop runs of the above |
| `height_search.py` | version 2 worker: the version 1 rays plus, at stalls, LP re-centring (`src/search_on_pairs` recentre) and the pair search / joint repair of Sections 3.5–3.6; `--no-escalation` = rays only | every height-search certificate rewritten in November 2026 (19,000-odd projection certificates of dimensions 8 and 9, F.7D.010348, T(3,4), F.8D.151696, F.8D.196522) |
| `make_anchor.py`, `compact.py`, `check.py`, `flag_check.py`, `tools.py`, `sweep.py`, `finalize.py`, `qtn_anchor_check.py`, `make_f8d_problem.py`, `selftest.py`, `pbs/` | random quadratic starts, small integer heights, the from-scratch checker, utilities, the engine's self-test, PBS job templates | as described below |

Build once: `cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c` (NumPy; SciPy, `highspy` and
`python-sat` for the LP and SAT steps of version 2).

## Version 1: the engine, `search.py`, `run_node.py` and the tools

`qtn` is the generalisation of the F.8D.196523 search program (its first, T(3,5)-specific version) to an arbitrary lattice point set. It takes a
*problem file* (the lattice points of a polytope P, its facets, and optionally *walls* — hyperplanes the triangulation
must refine), starts from any height vector (for the dimension-9 terminals: the regular unimodular
triangulation recorded with the chain), and searches for integer heights whose regular subdivision is a unimodular **flag** triangulation of P
refining the walls. A state's score is its cubic duplicate excess; 0 is the certificate. Everything that was specific
to the 3×5 transportation polytope is gone; the engine, the region-first search, the pool and the deterministic mode
are the same code.

### The criterion (Proposition 3.6 of the paper)

For heights h on the lattice points of P: for every lattice point t of P+P the pair {a,b}, a+b = t, minimising
h(a)+h(b) is the *winner* (it must be unique, and t = 2a must be won by {a,a}); the winners form the graph G. Every
lattice point of 3P must have **exactly one** standard cubic carrier in G (a cube 3a, a pair 2a+b with ab an edge, or a
triangle a+b+c with three edges). Then the regular subdivision of h is a unimodular flag triangulation. *Walls*: a
winner whose endpoints lie strictly on opposite sides of a wall hyperplane is forbidden (the engine counts it as a
missing target), so a score-0 state refines every wall; the (d+1)-cliques of G are then its maximal simplices, and
`check.py` verifies them directly as well (|det| = 1, strict lower facets, wall compatibility, volume).

For a unimodular triangulation the cubic duplicate excess equals its number of *empty triangles* (three edges, not a
face): the flag-defect counts of the recorded triangulations (283 … 8,473) are exactly the starting scores of the terminals.

### Files

| file | role |
|---|---|
| `qtncore.c` → `libqtn.so` | exact engine: 128-bit integer heights, winners and carrier counts kept incrementally, wall-crossing scans along integer rays through the chambers of the degree-two arrangement, masks by affine functionals, illegal (wall-crossing) pairs, formal flips |
| `qtn.py` | ctypes wrapper; `init(points, walls, facets)`, `Engine` |
| `problem.py` | problem files; region functionals `F<i>` (facet i), `C<i>` (coordinate i), `W<i>` (wall i); region specs `LABEL:LO-HI` joined by `+`; automatic candidate regions (facet, chimney top, wall slice) |
| `search.py` | one search worker (penalty-guided exact local search; region-first phases A/B; `--auto-regions`; deterministic `--clock iters`; pool; `--allow-missing W` repair mode for regular anchors with missing targets) |
| `run_node.py` | whole-node supervisor: W workers, shared pool, progress table, export; `--attach POOL` joins another run's shared pool (e.g. from a second node), `--stop-glob` stops on a file (the case's certificate); the **re-centring lane** (`--recentre-every`, needs `qtflag` on PYTHONPATH): the pool's lowest states are moved to the Chebyshev centre of their height cone by the exact LP and written back as `RECENTRED…` states, which stalled workers take as a new position (`--stall-recentre`) |
| `make_anchor.py` | starting states without any triangulation: a random positive definite quadratic, folded along the walls, plus random noise (missing = 0, no ties, squares win); `--count`, `--pick` (best of k draws).  For a flow polytope a far better start is a framing triangulation realised by `search_on_pairs realize` (Berggren's graph, `transportation/berggren.py`: excess ~10⁴ instead of ~2·10⁵) |
| `tools.py` | `report` (score + defects per region), `regions`, `freeze`, `distance` |
| `check.py` | **independent from-scratch check** (NumPy only): winners, squares, walls, exact-once cubic cover, \|3P\| from the facets; `--certificate` writes the simplices in the `regular_unimodular_hpps_v1` schema |
| `compact.py` | small integer heights for a state (LP: min max\|h\|, gap ≥ 2) |
| `sweep.py`, `finalize.py` | all cases of a case directory from their RUT heights; compact + check |
| `make_f8d_problem.py` | the F8D polytope as a problem file (regression: NF 196,651, NT 2,883,031, the 141 state scores 141, the certificate 0) |

Build: `cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c` (Python 3, NumPy; SciPy for the LP tools).

### Problem file

```json
{"name": "...", "dimension": d, "points": [[x_1..x_d], ...],
 "facets": [[b, a_1..a_d], ...],        // b + a.x >= 0 on P (used to enumerate 3P and as region functionals)
 "walls":  [[c_0, c_1..c_d], ...]}      // hyperplanes the triangulation must refine (may be empty)
```
The `*.terminal.json` chain terminals (schema `hpps_coordinate_terminal_v1`) have exactly these keys and are used unchanged. Cubic targets are the lattice
points of 3P (enumerated in the box of 3P when it has ≤ 2^28 cells, otherwise the sumset P+P+P); if P is not IDP some
targets are never coverable and the search refuses the anchor with a non-zero missing count.

### Typical run (one case, one core)

```bash
P=proofs/F.9D.f16.0836174
python3 tools.py report $P.terminal.json $P.rut_certificate.json.gz
python3 search.py --problem $P.terminal.json --anchor $P.rut_certificate.json.gz --output run \
        --seconds 1800 --then-repair --auto-regions --stall-region 120 --formal-every 0
python3 check.py --problem $P.terminal.json --input run/BEST_SCORE0_*.candidate.json.gz \
        --certificate F.9D.f16.0836174.rut_certificate.json.gz
python3 compact.py --problem $P.terminal.json --input run/BEST_SCORE0_*.candidate.json.gz --output small.candidate.json.gz
```
`tools.py report` prints the cubic excess of the start (283 here) and the regions its defects lie in; `check.py
--certificate` checks the result from scratch and writes the simplices. The files of `proofs/` belong to the runs of
2026 and are not in this repository: any problem file with a starting height takes their place (for instance
`discovery/R/README.md`).
`--then-repair --auto-regions` is the region-first iteration: the full objective until it stalls `--stall-region`
seconds, then the region (facet, chimney top or wall slice) holding the most defects is solved in isolation (masked
objective, moves on its points only), then repair with the full objective and the solved regions' defects weighted
(`--repair-weight`, default 0 = the region's points frozen during repair), and so on; `--regions MASK/REGION` names
the first region explicitly (a difficult facet first).  Since 2026-10-05 a stall is also a window of `--stall-region`
seconds that gains less than `--stall-min-gain` (10) defects and 2 % of the objective; the automatic choice takes
regions of at most `--auto-max` (300) defects, weighs a chimney top's count by `--top-weight` (0.6) against a facet's,
and a region not solved within `--region-max-seconds` (600) is abandoned for the repair — the T(3,5) measurements
behind these numbers are in `transportation/t35/README.md`.  On a cluster node:
`run_node.py --problem ... --anchors DIR --workers 176 --then-repair --auto-regions --repair-weight 10`.

The guided mode (penalties, hot vertices) is the default at every score since 2026-10-05: the engine's defect
enumeration (`qt_defects`) is a single pass over the graph's cubes, edges and triangles (0.17 s at 5,600 defects on
T(3,5); the previous per-defect search took 6 s there), so the search no longer needs the uniform "bulk" sampling
above `--bulk-threshold` (now 100,000) — from the T(3,5) framing seed one core goes 10,114 → 3,114 in 14 minutes
in guided mode against 11,949 → 5,579 in bulk mode.  `--allow-missing W` accepts a regular anchor whose cubic
cover has missing targets (a seed with released fibres), counts each as W defects and drives them out; states with
missing targets never enter the shared pool.

**Position matters** (the campaign's lesson of the 650 → 642 and 302 → 274 episodes, measured again on a 1,594
state of T(3,5)): the same winner graph gives a worker 2 defects in 8 minutes from the heights the search left it
at and 39 from the Chebyshev centre of its height cone (`search_on_pairs recentre`, ~2 min).  `run_node.py` therefore runs
a re-centring lane beside the workers (one exact re-centring at a time, lowest pool state first), and a worker whose
gain over `--stall-recentre` seconds is below `--stall-min-gain` continues from the re-centred copy of its own graph
when the lane has written it, else from the lowest re-centred state within `--recentre-window` of the global best
(each copy once per worker, drawn with the usual preference for better and less crowded graphs).  Two container
workers from the 1,594 state: 1,594 → 1,581 in 10 minutes without the lane, 1,594 → 1,540 in 19 minutes with it.

**Repeatable runs and statistics (2026-11-22).**  `search.py --clock iters --max-iters N` measures every stall in
iterations instead of seconds, so a single worker with a given `--seed` follows the same route on every run, and the
best state is written at the end whatever the clock did; `--stats` writes `stats.jsonl` (one record per decrease of the
best excess: cones entered, rays tried, cones evaluated, the last ray, fibres and cubic fibres changed) and `STATS.json`
(moves to lower, equal and higher excess; histograms) at no measurable cost.  `--escape E` (default 12) is the largest
increase of the excess a move may accept; the T(3,5) runs from Berggren's triangulation used 120 or 240
(`transportation/t35/repro_run.py`).  The engine gained `qt_get_counts` (standard monomials per cubic fibre, read by the
statistics); a `libqtn.so` built before then still works without `--stats`.  The pool of `run_node.py` accepts scores of
five or more digits.  Version 2 of the search, with LP re-centring and joint repair in the worker, is
`src/height_search`.

### Certificates

`check.py --certificate` writes `<case>.rut_certificate.json.gz` with the keys of the RUT schema `regular_unimodular_hpps_v1`
(`points`, `maximal_simplices`, `heights`, `wall_rows`, `normalized_volume`, `terminal_file`, `terminal_sha256`,
`exact_checks`) plus `flag: true` and the cubic-cover counts; `src/projection/Convert.jl` turns the chain and this file into a
projection certificate of the package, which `verify` replays.

## Version 2: `height_search.py`

`height_search.py` is a second version of the worker `search.py`, written beside it on 2026-11-17 (in its own folder until 2026-11-30). It is the program of
every height-search certificate rewritten in November 2026 (`discovery_metadata.program` of 19,000-odd projection
certificates of dimensions 8 and 9, F.7D.010348, and T(3,4); `docs/DISCOVERY.md`). It exists because `search.py`, the program behind
the "height search of Section 3.4" in the paper, implements only the first of that section's three
ingredients in its worker. The other two were elsewhere (the LP re-centring in a lane of
`run_node.py`, the SAT repair in a separate program). `height_search.py` puts the three in one loop.

| Algorithm 3.8 | `height_search.py` |
|---|---|
| H1: if e(G_h) = 0, clear denominators and apply the checks of Proposition 3.6 | a score-0 state is written as `BEST_SCORE0_*.candidate.json.gz`; `compact.py` gives small integer heights, `check.py --certificate` (or `search_on_pairs certify`) applies the checks |
| H2: random directions changing the heights of at most four points; successive intervals along each ray; intervals whose graph is 2-consistent and compatible with Σ; recount only the triples meeting a changed edge | the engine: sparse integer rays (one to four coordinates), the cones of the minimum height graphs crossed by the ray, pairs crossing a hyperplane rejected, incremental recount of the cubic fibres |
| H3: move to the first interval of lower excess; otherwise to an interval not visited recently whose excess is at most k above the least found | `--moves guided` (default): a strictly better cone if one is found, otherwise the cone of least "energy" not visited recently (a tabu list), at most `--escape` = k above the best excess; `--moves lower`: strictly lower excess only |
| H4: a new round from a height of least excess, optionally recentered (LP: heights in [−1, 1] realizing G_h, maximizing the least difference in (3.2)) | at a stall the best graph is recentered by the LP (`search_on_pairs.recentre.centre_graph`); at its next stall, at excess ≤ `--sat-max-excess`, the search on pairs, Algorithm 3.11 (`search_on_pairs.pairs`), runs, and the rays continue from its height; `--no-escalation` turns both off |

A stall is `--stall-rays` rays (default max(3000, 12 N)) without a better graph. The first stall of a
graph triggers the LP, the second the joint repair (only at excess ≤ `--sat-max-excess`, default 60, and
only if the SAT instance releases at most `--sat-max-released` fibres). With `--moves lower` a sweep of
all single-coordinate rays plus a batch of sparse rays that finds nothing is a stall, and the run stops
when re-centring and repair are both exhausted — that is the algorithm of Section 3.4 with nothing
added.

Other changes: the state file is written every `--write-every` seconds and at the end instead of at
every improvement; with `--compact-max-points N` a solved state of a problem with at most N points is
written with small re-centred heights (one more LP; the exact check of Proposition 3.6 then runs in 64-bit
arithmetic); `SUMMARY.json` reports rays, cones evaluated, LP
re-centrings, joint repairs and dependences. The exact engine `qtncore.c` and its wrapper `qtn.py` are
shared with `search.py`; the one copy in this folder includes the read-only statistics function `qt_get_counts`
(2026-11-22), which `height_search.py` does not use. `--no-escalation` (rays only, no LP, no joint
repair) is how F.8D.151696 and F.8D.196522 were re-recorded.

### Use

```bash
cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c
pip install numpy scipy highspy python-sat
python3 height_search.py --problem P.json --anchor START.json --output run --seconds 300 \
        --then-repair --auto-regions --stall-region 120 --formal-every 0
```

The LP and the SAT repair need highspy and python-sat. These options are those of version 1's typical run; adding
`--moves lower` gives the paper's rule only, and `--no-escalation` the rays only (version 1's worker).

`START.json` is any candidate file with integer heights (`regular_height_vector` or `heights`) whose
minimum height graph is 2-consistent and crosses no imposed hyperplane: `make_anchor.py` writes
random quadratic ones, `default_start.py` the default starting height of Lemma 3.7. `search_on_pairs` must be
importable (it is found in `../search_on_pairs`). The solved state is `run/BEST_SCORE0_*.candidate.json.gz`;
check it with `python3 -m search_on_pairs certify P.json run/BEST_SCORE0_*.candidate.json.gz` (Proposition 3.6)
or with `check.py --certificate`.

`run_node.py` (the multi-worker supervisor and pool) drives `search.py`, not `height_search.py`; `make_anchor.py`,
`compact.py`, `check.py` and `sweep.py` work with the states of either worker.

