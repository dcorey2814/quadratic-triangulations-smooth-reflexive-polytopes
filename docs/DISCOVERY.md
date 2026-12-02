# Discovery: how the certificates were found, and how to find them again

The certificates in `certificates/` were found by one pipeline, `QuadraticTriangulations.discover`
(`src/Discover.jl`; command line `discovery/discover.jl`). It runs four stages in order and stops at the first that
succeeds: the structural constructions of Section 2.1, projection with a terminal triangulation (Section 2.2), a
second terminal strategy on the lowest states, and, for the hardest cases, problem files for the height search of
Section 3.4 (`src/height_search`). T(3,4) and T(3,5) are not searched by the pipeline (`transportation/`).
Sections 1–5 describe how the cases were found; §6 and §7 how to rerun the discovery; §8 what the certificates
hold now.

## 0. Rerunning the discovery

| what | command | needs |
|---|---|---|
| the terminal searches of every projection certificate, from the projections it records | `python3 discovery/rerun_terminals.py --dims 8 9 --out runs/terminals --jobs 16` | Python, NumPy, SciPy; `libqtn.so` |
| R by projection (Section 4.2) | `python3 discovery/R/r_projection.py`, then `discovery/R/README.md` | as above |
| the whole pipeline for given polytopes, from their facets | `python3 discovery/facets.py ID ... --out runs/facets`, then `julia --project=. discovery/discover.jl --facets runs/facets/ID.json --output runs/out` | Julia ≥ 1.11, OSCAR |
| a whole dimension | `julia --project=. discovery/discover.jl --dimension 9 --output runs/dim9 --shard k/n` | Julia, OSCAR, polyDB access |
| T(3,4), T(3,5) | `transportation/README.md` | Python |

`rerun_terminals.py` replays the projections recorded in each certificate exactly, then runs the default starting
height of Lemma 3.7, the height search (Algorithm 3.8) from it, and the height search from random heights of the
form (3.4), in this order, and checks every result by Proposition 3.6. The heights it finds need not be the
recorded ones. Tested on 2026-12-01 on all projection certificates of dimension 7 and random samples of
dimensions 8 and 9: every case settled, most by the default starting height and the rest by the height search
in a few moves (F.7D.010348: 7 moves, as in the paper).

## 1. Stage 1 — structural constructions (paper §"Structural constructions")

`prove(system; options=discovery_options(d; fallback=false))` tries, in this order: type A
facet systems, interval products `Q × [−1,1]`, Cartesian products, unit chimneys (iterated to a
smaller smooth reflexive base, an interval, or a quadratic polygon), unimodular simplex fibers,
and one noncoordinate unit-chimney direction.  Children are handled recursively; a base that is
smooth reflexive of dimension < d is a leaf (the staged assumption).  Cost: about a millisecond
per polytope.  This stage settles 688,883 of the 749,892 eight-dimensional and 7,430,924 of
the 8,229,721 nine-dimensional polytopes.

| dimension 9 | type A | interval product | Cartesian product | unit chimney | simplex fiber | chimney direction |
|---|---:|---:|---:|---:|---:|---:|
| cases | 5,376 | 747,042 | 399,782 | 4,565,792 | 1,712,850 | 82 |

(2,850 interval products whose base is type A are counted as type A by the recognizer order.)

## 2. Stage 2 — projection and a terminal triangulation (paper §"Projection and lifting", §"The direct search methods")

`prove(system; options=discovery_options(d; fallback=true, fallback_options=…))` hands the
polytope to the HPPS engine:

* **chains.**  Depth-first over HPPS-admissible coordinate deletions in the given coordinates;
  then in the facet-normal coordinates at each smooth vertex; then admissible lattice
  directions (Proposition 2.2: the primitive points of `{w : |⟨w,a_i⟩| ≤ 1,
  |⟨w,b_k⟩| ≤ 1}`), recursively at every state in the escalation pass; finally facet-matroid
  bases.  Every step's push-forward arrangement is audited exactly; a fractional vertex kills
  the step.
* **terminals** (every state of dimension ≤ the pass's terminal dimension,
  `find_terminal_triangulation`): carrier SAT (De Loera–Ferroni–Morales–Rambau lazy clauses
  with exact Farkas coherence cuts); Oscar/polymake regular triangulation of the point set,
  audited; the deterministic height recipe `L·Σ|wall| + |x|² + noise` (24 trials × 9 scales).
* **three passes** (`PROJECTION_PASSES`), each stopping at its budget so that the next can
  start — the campaign's lanes, in the order that hindsight recommends:

  | pass | caps | budget | origin |
  |---|---|---|---|
  | `MAIN_LANE_3` | terminals of dimension ≤ 3 and ≤ 250 points; 1,000 search states; 2,000,000 arrangement subsets; SAT 500 rounds / 60 s | 120 s | the 2026 dimension-8 run (the engine's defaults): it settled all 60,993 nonquick cases, median seconds |
  | `MAIN_LANE_4` | as above with terminals of dimension ≤ 4 and SAT 30 s | 120 s | the dimension-9 search lane (60 s per case) |
  | `DEFAULT_PROJECTION_OPTIONS` | terminals ≤ 3,000 points; 10,000 states; 5,000,000 subsets; SAT 20,000 rounds / 30 min; admissible directions recursively | 4 h | the dimension-9 descent and portfolio lanes |

  Dimension-3 terminals first is the one departure from the campaign's order: a dimension-4
  state one step above a dimension-3 one costs a SAT timeout and 216 lower hulls before the
  search descends, and the cheap pass finds the deeper chain in seconds.
* **output**: a structural tree whose single leaf is the projection certificate.

Dimension 9 (798,760 cases): chains in the given coordinates 790,291, smooth-vertex coordinates
8,274, admissible-direction chains 190, facet-matroid bases 4, one noncoordinate first step 1;
terminals of dimension 2 / 3 / 4: 83,866 / 546,473 / 168,421; found by Oscar 20,365, the height
recipe 138,815, carrier SAT 639,261, the metric seed 319 (as found; what the certificates hold now is
in §8).  Dimension 8 (60,993 cases, 2026 run):
given coordinates 60,270, smooth-vertex 718, admissible directions 5; terminals of dimension 2 /
3: 7,097 / 53,890 (+ 1 interval); Oscar 3,525, recipe 10,858, SAT 46,604.  Median 15 s per
case, 95th percentile 14 min, worst 1.75 h; about 58,000 core-hours for dimension 9.

## 3. Stage 3 — the seed lane: the diversified metric seed on the lowest states

The cases stage 2 leaves open are the ones whose dimension-≤ 4 states defeat the battery.  Stage
3 takes the lowest states again (`lowest_states`: the memoized descent through admissible
directions, sorted by dimension and lattice points; at most 4 states of ≤ 3,000 points) and
gives each the diversified metric seed (`MetricSeed.jl`: 200 random wall-protected quadratic
forms, the lower hull of each tested first, then the 8 best-ranked seeds as starting carriers of
the SAT; 30 minutes per state).  The first terminal found is chained back to the source polytope
(`chain_certificate`) and replayed.  In dimension 9 this lane settled 319 of the cases the main
lane left open; its budget is why it is a stage of its own and not part of every state's
battery.  `DEFAULT_SEED_ESCALATION` holds the settings.  No certificate holds a metric-seed terminal any
more: the 319 were re-settled by explicit heights (16) or the height search (303), §8.

## 4. Stage 4 — the hard cases: a state of dimension 5 or 6 and the qtn height search

The hard cases are 11 polytopes of dimension 8 and 37 of dimension 9.
37 nine-dimensional polytopes reached no terminal of dimension ≤ 4 (32 have none: their
projection trees are exhausted at dimension 5 or 6; 5 had dimension-4 states that no strategy
settled).  For these the pipeline writes the lowest states (dimension ≤ 6, 603–1,382 lattice
points, 0–3 carried walls) as **qtn problem files** and stops with `status = :needs_qtn`.

The qtn height search (`src/height_search`, C core with Python drivers; the engine that also made
the 149 → 31 descent for `T(3,5)`) starts from any strict height vector — in the campaign, the
regular unimodular triangulations recorded with the chains (cubic excess 283–8,473) or a random
positive-definite quadratic form folded along the walls — and moves between the chambers of
the degree-two arrangement along integer rays, minimizing the cubic excess (paper §"Moving
through height space"), with region-first phases and a shared pool of states across workers.
A state of zero cubic excess is a candidate for certification. `discovery/discover.jl --finish problem candidate` computes
the winner graph of its heights, enumerates the maximal cliques, runs the criterion, assembles
the projection certificate and replays it.  Run time per case: minutes to a day on one node;
the two largest terminals (`F.9D.f16.0094856`, `F.9D.f16.0094268`) took four node-days each.
The 36 searched dimension-9 certificates were found by the rays of `src/height_search/search.py` alone (no LP
re-centring, no SAT repair); `F.9D.f18.0141900` projects to T(3,4) and transfers its triangulation.

In dimension 8 the hard cases are eleven: two projected to dimension 5 (`F.8D.151696`, `F.8D.196522`) and
nine of projected dimension 4 that the battery settled only after a long carrier SAT search.  All eleven
now hold height-search triangulations: the nine from the default starting height (Lemma 3.7) in under a second, the
two from a random quadratic height with the rays alone (`height_search.py --no-escalation`; 29.6 s and
96.9 s on one core).

Why the engine is not Julia: it is ~3,000 lines of C and Python tuned over the campaign, with
no influence on soundness (its output is a height vector that the package checks from scratch).


## 5. The special cases

* **R = `F.6D.0803`** — projection along e5 (one of 9 of its 87 admissible directions that pass the test of
  Section 2.2) to a five-dimensional polytope with 232 lattice points and two hyperplanes; the height search from
  the default starting height (excess 106) reaches excess 0 in 223 moves (96–984 over seeds 1–40)
  (`discovery/R/README.md`). It replaces an earlier direct certificate found by a carrier SAT search on all
  424 points in 2026-08.
* **T(3,4) = `F.6D.2616`** — none of its 87 admissible directions passes. The height search from the framing graph
  (Berggren; excess 88) with a realizing height from a linear programme: 106 moves, 175 fibres changed
  (`transportation/t34/`, [T(3,4)](T34.md)).
* **T(3,5) = `F.8D.196523`** — none of its 495 admissible directions passes. Searches on all 3,391 lattice points
  from Berggren's graph (excess 11,949): the height search alone reached excess 0 in two runs; in two more the
  height search stalled and a further SAT search (after the search on pairs, in one of them) finished
  ([T(3,5)](T35.md), `transportation/t35/`).

## 6. Reproducing a case

```sh
# the terminal search, from the projections recorded in the certificate (Python)
python3 discovery/rerun_terminals.py --ids F.9D.f13.0000221 --out runs/terminals
# from scratch with the paper's caps (stages 1–3; Julia)
python3 discovery/facets.py F.9D.f13.0000221 --out runs/facets
julia --project=. discovery/discover.jl --facets runs/facets/F.9D.f13.0000221.json --output runs/out
# a hard case: stages 1–3, then height-search problem files for the lowest states (stage 4)
julia --project=. discovery/discover.jl --facets runs/facets/F.9D.f16.0094268.json --hard-dir runs/hard
python3 src/height_search/search.py --problem runs/hard/F.9D.f16.0094268.state1.qtn_problem.json --anchor ... \
    --output run --seconds 3600 --then-repair --auto-regions
julia --project=. discovery/discover.jl --finish runs/hard/F.9D.f16.0094268.state1.qtn_problem.json \
    run/BEST_SCORE0_*.candidate.json.gz --output runs/out
```

A rerun is not bit-identical: the searches are randomized or timing-dependent, so a rerun generally finds a
*different* quadratic triangulation of the same terminal polytope.

## 7. Whole dimensions

```sh
julia --project=. discovery/discover.jl --dimension 7 --output runs/dim7 --ledger
julia --project=. discovery/discover.jl --dimension 9 --output runs/dim9 --shard k/192 --ledger
```

Dimensions ≤ 7 and 9 stream polyDB (`Polytopes.Lattice.SmoothReflexive`); for dimension 8, write the facet files
from the certificates (`discovery/facets.py --dims 8`) or stream Paffenholz's `smooth_fano_8d.gz`
(`--archive FILE`). The runs are resumable journals; `--shard k/n` splits a dimension into n independent jobs for
any scheduler. Expected cost: dimension 7 minutes, dimension 8 about 330 core-hours, dimension 9 about 60,000
core-hours plus the 37 hard cases.

## 8. What the certificates hold now: the fastest construction (November 2026)

Most projected polytopes can be triangulated by more than one of the paper's methods, so the construction a
certificate happened to record was arbitrary.  A comparison of methods ran every projection case of dimensions 8
and 9 that was not settled by a regular triangulation or by explicit heights again with the other methods,
from the same projected polytope and imposed hyperplanes, and rewrote the terminal block of the certificate
(heights, maximal simplices, `discovery_method`, `discovery_metadata`) with the fastest; the projection chain,
the terminal points and the walls did not change.  

| construction | label | dimension 8 | dimension 9 |
|---|---|---:|---:|
| structural construction | — | 688,883 | 7,430,924 |
| projection to dimension ≤ 4, then a regular triangulation (Oscar; one lattice interval) | `oscar_regular_triangulation`, `integral_interval` | 3,526 | 20,365 |
| projection to dimension ≤ 4, then explicit heights | `deterministic_height_recipe` | 56,664 | 759,910 |
| projection to dimension ≤ 4, then height search | `qtn_height_search` | 816 | 18,490 |
| projection to dimension 5, then height search | `qtn_height_search` | 2 | 21 |
| projection to dimension 6, then height search | `qtn_height_search` | 0 | 11 |
| direct search (T(3,5)) | `direct` | 1 | 0 |
| total | | 749,892 | 8,229,721 |

* **Explicit heights** (`deterministic_height_recipe`) are the default starting height of Lemma 3.7 (the recipe of
  stage 2, or the selections the carrier SAT search starts from, when those are already a quadratic
  triangulation; the Boolean search of such a case ended in its first round with the seed itself).  45,806 and
  621,079 certificates were relabelled from `dlfmr_carrier_sat` to this label without any change to their heights
  or simplices.
* **Height search** (`qtn_height_search`) in projected dimension ≤ 4: `src/height_search/height_search.py`
  from the default starting height (Lemma 3.7) (or, in a few cases, a random quadratic height), usually one move and
  hundredths of a second; faster than the recorded Boolean search in every one of the 18,948 cases with a recorded
  time (at least 32 times, 223 times in the median).  The recorded heights are small integers from one LP.
* Projected dimension 5 and 6: the height search found every one; in dimension 9 these are the certificates of
  stage 4, unchanged.
* No certificate in certificates/ rests on Sections 3.5–3.6 (Algorithms 3.9 and 3.11): those were
  used only for T(3,5).

Dimension 7: ten of the eleven projection certificates hold explicit heights; `F.7D.010348` holds a height search
(7 moves from the seed, 0.05 s, against 27 rounds and 17.7 s of Boolean search).  Dimension 6: T(3,4) and R hold height searches (§5).

