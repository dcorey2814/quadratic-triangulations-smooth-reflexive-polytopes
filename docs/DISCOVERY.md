# Discovery: how the certificates were found, and how to find them again

The certificates in `certificates/` were found by one pipeline, `QuadraticTriangulations.discover`
(`src/Discover.jl`; command line `discovery/discover.jl`). It runs four stages in order and stops at the first that
succeeds: the structural constructions of Section 2.1, projection with a terminal triangulation (Section 2.2), a
second terminal strategy on the lowest states, and, for the hardest cases, problem files for the height search of
Section 3.4 (`src/height_search`). T(3,4) and T(3,5) are not searched by the pipeline (`transportation/`).
Sections 1–5 describe how the cases were found; §6 and §7 how to rerun the discovery, on one polytope and on whole
dimensions, with the run of dimensions 1 to 7 of 2026-12-04; §8 what the certificates hold now.

## 0. Rerunning the discovery

| what | command | needs |
|---|---|---|
| the terminal searches of every projection certificate (dimensions 4 to 9), from the projections it records | `python3 discovery/rerun_terminals.py --out runs/terminals`; some dimensions: `--dims 4 5 6 7` (minutes), `--dims 8` (about 10 core-hours), `--dims 9` (about 200 core-hours; `--shard K/80 --out runs/terminals9/K` is one of 80 parts) | Python, NumPy, SciPy; `libqtn.so` |
| R by projection (Section 4.2) | `python3 discovery/R/r_projection.py`, then `discovery/R/README.md` | as above |
| the whole pipeline for given polytopes, from their facets | `python3 discovery/facets.py ID ... --out runs/facets`, then `julia --project=. discovery/discover.jl --facets runs/facets/ID.json --output runs/out` | Julia ≥ 1.11, OSCAR |
| whole dimensions, 1 to 9 (§7) | `sh discovery/discover_dimensions.sh RUN JOBS DIM ...`, then `python3 discovery/collect.py --run RUN --dims DIM ...` | Julia, OSCAR, polyDB access; Python |
| T(3,4), T(3,5) | `transportation/README.md` | Python |

`rerun_terminals.py` replays the projections recorded in each certificate exactly, then runs the default starting
height of Lemma 3.7, the height search (Algorithm 3.8) from it, and the height search from random heights of the
form (3.4), in this order, and checks every result by Proposition 3.6. The heights it finds need not be the
recorded ones. Run on 2026-12-04 on every projection certificate of dimensions 4 to 7 (6,765 cases; §7), on the
818 certificates of dimension 8 that hold a height search and on the 18,490 of dimension 9 that hold one with a
last polytope of dimension at most 4 (the results of these runs are in `discovery/runs/dim<d>/`), and on 2026-12-01
and 2026-12-05 on random samples of all projection certificates of dimensions 8 and 9: every case settled, by the
default starting height or by the height search from it, which nearly always takes a few moves (F.7D.010348: 7
moves, as in the paper; the two certificates of dimension 8 with a last polytope of dimension 5: 8,490 and 15,597
moves). A case takes about a second on one core, nearly all of it the replay of the projections, which is where the
figures of the table come from: 61,008 and 798,797 cases in dimensions 8 and 9. No run over all of them is recorded.
The 32 certificates of dimension 9 with a last polytope of dimension 5 or 6 (§4) are another matter: the searches
that found them took from minutes to days, a search here stops after 120 seconds (`--seconds`), and a case whose
searches all stop counts as not settled. They are run singly: `--ids ID --seconds N`; on 2026-12-05
`F.9D.f15.0585360` (last polytope of dimension 5, 985 lattice points) was run so, with `--seconds 900`: the height
search from the default starting height took the cubic excess from 1,599 to 0 in 9,214 moves and 251 seconds. In
an array job every task gets its own `--out`; `cat` of the files `results.jsonl` into one folder and `--summary
--out` on it gives the table of the whole.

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
`discovery/runs/dim9/original_searches.tsv` lists the 32 with a last polytope of dimension 5 or 6: the last
polytope, the cubic excess at the start, and the moves and times that were recorded.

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

The terminal search alone, from the projections recorded in the certificate (Python; §0 for what it needs):

```sh
python3 discovery/rerun_terminals.py --ids F.9D.f13.0000221 --out runs/terminals
```

From scratch with the paper's caps (stages 1–3; Julia). The first line writes the facets of the polytope from its
certificate, so no connection to polyDB is needed; `--polydb F.9D.f13.0000221` in place of `--facets FILE` takes
them from polyDB:

```sh
python3 discovery/facets.py F.9D.f13.0000221 --out runs/facets
julia --project=. discovery/discover.jl --facets runs/facets/F.9D.f13.0000221.json --output runs/out
```

A hard case: stages 1–3, then height-search problem files for the lowest states (stage 4), a height search on one
of them (`START` stands for a file with a starting height, for example from `src/height_search/default_start.py`),
and the certificate from its result:

```sh
python3 discovery/facets.py F.9D.f16.0094268 --out runs/facets
julia --project=. discovery/discover.jl --facets runs/facets/F.9D.f16.0094268.json --hard-dir runs/hard
python3 src/height_search/search.py --problem runs/hard/F.9D.f16.0094268.state1.qtn_problem.json --anchor START \
    --output run --seconds 3600 --then-repair --auto-regions
julia --project=. discovery/discover.jl --finish runs/hard/F.9D.f16.0094268.state1.qtn_problem.json \
    run/BEST_SCORE0_*.candidate.json.gz --output runs/out
```

A rerun is not bit-identical: the searches are randomized or timing-dependent, so a rerun generally finds a
*different* quadratic triangulation of the same terminal polytope.

## 7. Whole dimensions

### On one machine

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
RUN=runs/dims1-7
sh discovery/discover_dimensions.sh $RUN 6 1 2 3 4 5 6 7
python3 discovery/collect.py --run $RUN --dims 1 2 3 4 5 6 7 --out $RUN/certificates --records $RUN/records
python3 certificates/verify.py --root $RUN/certificates --out $RUN/verification --dims 1 2 3 4 5 6 7
python3 discovery/rerun_terminals.py --certificates $RUN/certificates --dims 4 5 6 7 --out $RUN/terminals
python3 discovery/run_summary.py --dims 1 2 3 4 5 6 7 --records $RUN/records --run $RUN --terminals $RUN/terminals
```

The first line installs OSCAR and the other packages, once; the third runs the pipeline with 6 processes side by
side. RUN is the folder of the run. It belongs under `runs/`, which is not in git: dimensions 1 to 7 take about
420 MB, nearly all of it the certificates of the Julia package, one file per polytope, with the journals and logs.
What a run leaves for git is what `collect.py` and `run_summary.py` make of it, the documents (`certificates/dim<d>/`,
3 MB for dimensions 1 to 7) and the records (`discovery/runs/dim<d>/`, 0.5 MB); after that the folder of the run
is not needed.

`discover_dimensions.sh RUN JOBS DIM ...` runs `discover.jl --dimension d` for each dimension given: the polytopes
are streamed from polyDB (`Polytopes.Lattice.SmoothReflexive`) in the order of their identifiers, and each gets
stage 1 and then one pass of stage 2 (`CAPS=main3`, the default: last polytopes of dimension at most 3). A dimension
with more than 500 polytopes is split into JOBS shards (`--shard k/JOBS`: every JOBS-th identifier of
`RUN/ids/dim<d>/ids.txt.gz`, which the script writes from `certificates/dim<d>/INDEX.tsv.gz`, or
`discovery/paffenholz.py ids` from Paffenholz's files). In `RUN/dim<d>/` every process writes a journal
(`journal-*.jsonl`, one line per polytope: decision, method, seconds, statistics of the search), one certificate per
proved polytope (`certificates-*/ID.proof.json.gz`, replayed by the Julia verifier before the journal line is
written) and a log.

* **Stopping and continuing.** Ctrl-C stops all processes; the same command continues, each process from its own
  journal. JOBS may be changed: the journals of the new shards are first filled with what is proved
  (`discovery/reshard_journals.py`).
* **Restarts.** polyDB drops a connection that was idle while a batch of polytopes was being worked on, about once
  per thousand polytopes of a process; the Julia process then ends with an error and the script starts it again. It
  gives up after three starts in a row that add nothing to the journal.
* **Further passes.** `CAPS=main4 sh discovery/discover_dimensions.sh RUN 6 7` works on the polytopes that the first
  pass left open (a line `inconclusive` is tried again when the caps are other ones), then `CAPS=escalation`. What is
  still open is run singly, with all passes and stage 3:
  `julia --project=. discovery/discover.jl --polydb ID --output RUN/dim<d>/singles` (§6; `collect.py` reads this
  folder too).
* **`collect.py`** rewrites the certificates of the run as documents of the format of `certificates/README.md`, in
  shards, with `INDEX.tsv.gz`, `SUMMARY.json` and `SHA256SUMS`, and writes the table of the run
  (`dim<d>/discover.tsv.gz` under `--records`). It never changes a document that `--out` already holds, so with the
  default `--out certificates` it only adds what is missing there; give another folder to see what a run produces by
  itself; a polytope that the run left open then has no document, which `collect.py` reports. Nothing of the run
  is trusted: `certificates/verify.py --root` checks every document from its facets (with its own `--out`: the
  verifier skips the identifiers that already have a verdict in that folder).
* **The identifiers and facets** can be compared with Paffenholz's lists
  (https://polymake.org/polytopes/paffenholz/www/fano.html; the files `fano-v3d.tgz`, ..., `fano-v6d.tgz`,
  `smooth_fano_7d.gz`, `smooth_fano_8d.gz`, `fv-09-*p.gz` in one folder DIR):
  `python3 discovery/paffenholz.py compare --source DIR --dims 3 4 5 6 7 --certificates RUN/certificates`.

Nothing in `collect.py`, `rerun_terminals.py`, `run_summary.py` or `paffenholz.py` needs polymake or OSCAR.

### Dimensions 8 and 9

The same script runs them, but they are jobs for a cluster: about 330 core-hours for dimension 8 and about 60,000
for dimension 9, plus the hard cases of §4. With `TASK=K` in the environment the script runs shard K of JOBS alone,
in its own process, and stops: one task of an array job. Here are task 1 of 64 of dimension 8 and task 1 of 192 of
dimension 9; in a job script the number comes from the scheduler (`TASK=$SLURM_ARRAY_TASK_ID`, `TASK=$PBS_ARRAYID`):

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
TASK=1 sh discovery/discover_dimensions.sh RUN 64 8
TASK=1 sh discovery/discover_dimensions.sh RUN 192 9
```

* **A task** does what one process of a run on one machine does: it works through its shard, starts Julia again
  when polyDB has dropped the connection, and goes on from its journal when it is started again. It installs no
  packages (the first line above does that, once, before the job), it writes the list of identifiers
  `RUN/ids/dim<d>/ids.txt.gz` if it is not there, and its exit status is 0 only when the shard is finished. JOBS,
  the number of shards, must be the same for all tasks and all starts.
* **Time.** A shard of 192 of dimension 9 is about 300 hours of work for its one process, so a task is submitted
  again until its journal is complete (the script says so at the end), or more shards are used.
* **Files.** Julia writes one certificate file for each polytope, and a second one for each projection: about
  0.8 million files for dimension 8 and 9 million for dimension 9, in the folders `RUN/dim<d>/certificates-*`, one
  folder for each shard.
* **Dimension 8 without polyDB.** `ARCHIVE8=/path/smooth_fano_8d.gz TASK=1 sh discovery/discover_dimensions.sh RUN
  64 8` reads Paffenholz's file `smooth_fano_8d.gz` (Julia checks its SHA-256) and needs no connection. The shards
  are then ranges of the file, and a polytope that is in a journal is not tried again by a later pass: what the
  first pass leaves open is run singly.
* **Dimension 9** is streamed from polyDB, so every task needs a connection to it. A shard sends its list of
  identifiers to polyDB in one query, and the size of a query is limited (16 MB, about 500,000 identifiers): use at
  least 32 shards. The run of 2026 had 192.
* **Further passes.** The first pass (`CAPS=main3`) looks for last polytopes of dimension at most 3. In the
  certificates, 16 polytopes of dimension 8 and 168,458 of dimension 9 have a last polytope of larger dimension:
  these are left open and go to the same commands with `CAPS=main4` and then `CAPS=escalation` in the environment,
  which work on the same journals; then the single cases, and for the hard cases the problem files and the height
  search (§4, §6).
* **The documents.** `python3 discovery/collect.py --run RUN --dims 8 9 --out RUN/certificates --records RUN/records
  --cache RUN/cache`, then `python3 certificates/verify.py --root RUN/certificates --out RUN/verification --dims 8 9`.
  `collect.py` holds the documents of a dimension in memory: 0.8 GB for dimension 8 (measured on the documents of
  `certificates/dim8`, 33 seconds), so about 9 GB for dimension 9. On dimension 8 it was checked on 15,000
  structural documents, which it reproduces from the journals of the 2026 run exactly as they are in
  `certificates/dim8`.

The certificates of dimensions 8 and 9 in `certificates/` were not made by one such run: they come from the runs
of §§1–4, rewritten as §8 describes, and `discover_dimensions.sh` has been run in full only on dimensions 1 to 7.
`discovery/runs/dim8` and `discovery/runs/dim9` therefore hold no table of a run: they hold the counts of the
certificates and the terminal searches of 2026-12-04 named in §0.

### The run of dimensions 1 to 7 (2026-12-04)

`sh discovery/discover_dimensions.sh RUN 6 1 2 3 4 5 6 7` on an Apple-silicon Mac (Julia 1.12.6, OSCAR 1.8.2,
Polymake.jl 0.13.13; caps `main3`), then `collect.py` into `certificates/`. The records are in
`discovery/runs/dim<d>/` (`README.md`, and one line per polytope in `discover.tsv.gz`).

| dimension | polytopes | structural | projection to dimension 2 | to dimension 3 | left open | seconds of search (sum) |
|---:|---:|---:|---:|---:|---|---:|
| 1 | 1 | 1 (segment) | — | — | | 0 |
| 2 | 5 | 5 (polygon) | — | — | | 0 |
| 3 | 18 | 18 | — | — | | 0.4 |
| 4 | 124 | 122 | — | 2 | | 9 |
| 5 | 866 | 811 | — | 55 | | 1,140 |
| 6 | 7,622 | 7,006 | 73 | 541 | R, T(3,4) | 20,436 |
| 7 | 72,256 | 66,163 | 756 | 5,336 | `F.7D.010348` | 171,926 |

* 54 core-hours in all, 47 of them for the 6,092 projection searches of dimension 7 (to dimension 3: median 11 s;
  to dimension 2: median 92 s; at most 288 s); a structural proof takes about a millisecond.
* The three polytopes left open are those that need more than the first pass: for R it ended without a result
  after 581 s, and the certificate of R is a projection to dimension 5 (§5); T(3,4) has no projection (§5); the
  last polytope of `F.7D.010348` has dimension 4 (`CAPS=main4`). Their documents, and those of the other 15
  polytopes outside the theorem of Haase–Paffenholz–Piechnik–Santos (`certificates/dim<d>/BEYOND_HPPS.tsv`), are
  older than the run and were kept; the run proved those 15 again (5 structural, 10 by projection).
* A second run of the same command on 2026-12-05 (the same machine, unattended; 49 core-hours, 7.9 hours for
  dimension 7 with 6 processes) left the same three polytopes open and gave the same documents, byte for byte, in
  dimensions 1 to 6 and for 72,248 of the 72,255 polytopes of dimension 7. The other seven are projection
  certificates in which a time limit decided: four have the same projections and other heights, and three end one
  projection earlier or later.
* The documents: 80,892 in dimensions 1 to 7, the same identifiers and facet rows as Paffenholz's lists of
  dimensions 3 to 7 (`paffenholz.py compare`), all passed by `certificates/verify.py` (docs/VERIFY.md).
* The terminal searches (`rerun_terminals.py --dims 4 5 6 7`, from the recorded projections): 6,765 cases, all
  settled; 6,065 by the default starting height of Lemma 3.7 and 700 by the height search from it, with at most 45
  moves except for R (265 moves from cubic excess 106); 984 s in all, the sum over the cases.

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

Dimension 7: ten of the eleven projection certificates of `BEYOND_HPPS.tsv` hold explicit heights; `F.7D.010348`
holds a height search (7 moves from the seed, 0.05 s, against 27 rounds and 17.7 s of Boolean search).  Dimension 6:
T(3,4) and R hold height searches (§5).  The other projection certificates of dimensions 4 to 7 hold the heights
that the terminal strategies of stage 2 found in the run of 2026-12-04 (§7; carrier SAT, the height recipe or a
regular triangulation from OSCAR, counted in `discovery/runs/dim<d>/README.md`); they were not compared with the
other methods and rewritten.

