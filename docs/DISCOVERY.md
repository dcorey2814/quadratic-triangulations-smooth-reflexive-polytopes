# Discovery: how the certificates were found, and how to find them again

The certificates in `certificates/` were found by one pipeline, `QuadraticTriangulations.discover`
(`src/Discover.jl`; command line `discovery/discover.jl`). It runs four stages in order and stops at the first that
succeeds: the constructions of Section 2.1; projection (Section 2.2) followed by a search for a quadratic
triangulation of the projected polytope; further starting heights on the lowest projected polytopes; and, for the
hardest cases, problem files for the height search of Section 3.4 (`src/height_search`). T(3,4) and T(3,5) are not
searched by the pipeline (`transportation/`). Sections 1–5 describe the stages and the special cases; §6 and §7 how
to rerun the discovery, on one polytope and on whole dimensions, with the run of dimensions 1 to 7; §8 what the
certificates of dimensions 8 and 9 hold, as counted in Table 2 of the paper.

Throughout, the *last polytope* of a projection certificate is the last polytope of its sequence of projections,
with the subdivision Σ′ cut out by the pushed-forward hyperplanes (Section 2.2).

## 0. Rerunning the discovery

| what | command | needs |
|---|---|---|
| the search on the last polytope of every projection certificate (dimensions 4 to 9), from the projections it records | `python3 discovery/rerun_terminals.py --out runs/terminals`; some dimensions: `--dims 4 5 6 7` (minutes), `--dims 8` (about 10 core-hours), `--dims 9` (about 200 core-hours; `--shard K/80 --out runs/terminals9/K` is one of 80 parts) | Python, NumPy, SciPy; `libqtn.so` |
| R by projection (Section 4.2) | `python3 discovery/R/r_projection.py`, then `discovery/R/README.md` | as above |
| the whole pipeline for given polytopes, from their facets | `python3 discovery/facets.py ID ... --out runs/facets`, then `julia --project=. discovery/discover.jl --facets runs/facets/ID.json --output runs/out` | Julia ≥ 1.11, OSCAR |
| whole dimensions, 1 to 9 (§7) | `sh discovery/discover_dimensions.sh RUN JOBS DIM ...`, then `python3 discovery/collect.py --run RUN --dims DIM ...` | Julia, OSCAR, polyDB access; Python |
| T(3,4), T(3,5) | `transportation/README.md` | Python |

`rerun_terminals.py` replays the projections recorded in each certificate exactly, then tries the default starting
height of Lemma 3.7, the height search (Algorithm 3.8) from it, and the height search from random heights of the
form (3.4), in this order, and checks every result by Proposition 3.6. The heights it finds need not be the
recorded ones. It has been run on every projection certificate of dimensions 4 to 7 (6,765 cases; §7), on the 818
certificates of dimension 8 whose last polytope was triangulated by the height search, and on the 18,490 of
dimension 9 whose last polytope has dimension at most 4 and was triangulated by the height search (the results are
in `discovery/runs/dim<d>/`): every case was settled, by the default starting height or by the height search from
it, which nearly always takes a few moves (F.7D.010348: 7 moves, as in Section 4.2 of the paper; the two
certificates of dimension 8 with a last polytope of dimension 5: 8,490 and 15,597 moves). A case takes about a
second on one core, nearly all of it the replay of the projections; the costs in the table come from this. The 32
certificates of dimension 9 with a last polytope of dimension 5 or 6 (§4) are another matter: their searches take
from minutes to days, a search here stops after 120 seconds (`--seconds`), and a case whose searches all stop counts
as not settled. They are run singly: `--ids ID --seconds N`. For example, `F.9D.f15.0585360` (last polytope of
dimension 5, 985 lattice points) with `--seconds 900`: the height search from the default starting height lowers
the cubic excess from 1,599 to 0 in 9,214 moves and 251 seconds. In an array job every task gets its own `--out`;
`cat` of the files `results.jsonl` into one folder and `--summary --out` on it gives the table of the whole.

## 1. Stage 1 — the constructions of Section 2.1

`prove(system; options=discovery_options(d; fallback=false))` tries, in this order: polytopes cut out by roots of
type A, products with a segment `Q × [−1,1]`, other products, chimneys (iterated down to a smooth reflexive polytope
of smaller dimension, a lattice interval, or a polygon with at least four boundary lattice points), simplex fibers
(an iterated chimney recognized in one step), and one chimney along a noncoordinate direction. Children are handled
recursively; a smooth reflexive polytope of dimension < d is a leaf (the induction of Section 4.6). Cost: about a
millisecond per polytope. This stage settles 688,883 of the 749,892 eight-dimensional and 7,430,924 of the
8,229,721 nine-dimensional polytopes (Table 2).

| dimension 9 | type A | product with a segment | product | chimney | simplex fiber | chimney in another direction |
|---|---:|---:|---:|---:|---:|---:|
| polytopes | 5,376 | 747,042 | 399,782 | 4,565,792 | 1,712,850 | 82 |

(2,850 products with a segment whose factor is of type A are counted as type A, by the order of the recognizers.)

## 2. Stage 2 — projection and a quadratic triangulation of the last polytope (Section 2.2)

`prove(system; options=discovery_options(d; fallback=true, fallback_options=…))` hands the polytope to the
projection engine (`src/projection/`, docs/PROJECTION.md):

* **Projections.** Depth-first over the coordinates that satisfy the hypotheses of Proposition 2.2 in the given
  coordinates (those of the database); then in the coordinates given by the edge directions at a vertex; then along
  the other directions satisfying Proposition 2.2, recursively at every projected polytope; finally along bases
  of facet normals. For every projection the pushed-forward hyperplanes are computed and the vertices of Σ′ are
  computed exactly; a projection with a nonlattice vertex is discarded.
* **The last polytope** (every projected polytope of dimension at most the bound of the pass,
  `find_terminal_triangulation`): one regular triangulation of its lattice points from OSCAR/polymake, tested for
  being unimodular, flag and a refinement of Σ′; height functions of the form (3.4), among them the default
  starting height of Lemma 3.7 (24 trials at 9 scales); and a Boolean satisfiability search for a 3-consistent graph
  compatible with Σ′ that is realized by a height function, following De Loera, Ferroni, Morales and Rambau ([7] in the paper;
  `src/projection/CarrierSAT.jl`). Every
  triangulation found is checked by Proposition 3.6.
* **Three passes** (`PROJECTION_PASSES`), each stopping at its budget so that the next can start:

  | pass | bounds | budget |
  |---|---|---|
  | `MAIN_LANE_3` | last polytopes of dimension ≤ 3 and ≤ 250 lattice points; 1,000 projected polytopes searched; 2,000,000 subsets of hyperplanes; Boolean search 500 rounds / 60 s | 120 s |
  | `MAIN_LANE_4` | as above with last polytopes of dimension ≤ 4 and Boolean search 30 s | 120 s |
  | `DEFAULT_PROJECTION_OPTIONS` | last polytopes ≤ 3,000 lattice points; 10,000 projected polytopes; 5,000,000 subsets; Boolean search 20,000 rounds / 30 min; all directions of Proposition 2.2, recursively | 4 h |

  Last polytopes of dimension 3 are tried first: a projected polytope of dimension 4 one projection above one of
  dimension 3 can cost a long search before the projection search goes further, and the first pass finds the longer
  sequence in seconds.
* **Output**: a structural tree whose single leaf is the projection certificate.

In dimension 9 the projections of the 798,760 certificates of projected dimension at most 4 are along coordinates
of the database for 790,291 polytopes, along edge directions at a vertex for 8,274, along other directions of
Proposition 2.2 for 190, along bases of facet normals for 4, and along one noncoordinate first direction for 1.
In dimension 8 (60,993 such polytopes, T(3,5) and the hard cases of §4 apart): coordinates of the database 60,270,
edge directions at a vertex 718, other directions 5. In dimension 9 this stage took a median of 15 s per polytope
(95th percentile 14 min, worst 1.75 h), about 58,000 core-hours in all.

## 3. Stage 3 — further starting heights on the lowest projected polytopes

For the cases that stage 2 leaves open, stage 3 takes the lowest projected polytopes again (`lowest_states`: the
search through the directions of Proposition 2.2, sorted by dimension and number of lattice points; at most 4
polytopes of at most 3,000 lattice points) and gives each a wider set of random height functions of the form (3.4)
(`src/projection/MetricSeed.jl`: 200 random positive definite quadratic forms, each tested for a quadratic
triangulation refining Σ′, then the 8 best as starting points of the Boolean search; 30 minutes per polytope). The
first quadratic triangulation found is carried back to the source polytope (`chain_certificate`) and checked.
`DEFAULT_SEED_ESCALATION` holds the settings. No certificate in `certificates/` holds a triangulation found by this
stage: the 319 polytopes of dimension 9 that it settles are also settled by the default starting height (16) or the
height search from it (303), and their certificates hold these (§8).

## 4. Stage 4 — the hard cases: the height search on last polytopes of dimension 5 or 6

The hard cases are 11 polytopes of dimension 8 and 37 of dimension 9. Of the 37 nine-dimensional ones, 32 have no
projection below dimension 5 (21 reach dimension 5 and 11 dimension 6; Section 4.5 of the paper), and 5 have last
polytopes of dimension 4 that stages 2 and 3 did not settle. For these the pipeline writes the lowest projected
polytopes (dimension ≤ 6, 603–1,382 lattice points, 0–3 hyperplanes) as problem files for the height search
(`*.qtn_problem.json`) and stops with `status = :needs_qtn`.

The height search (`src/height_search`; Algorithm 3.8) starts from any height function whose minimum height graph
is 2-consistent and compatible with Σ′ — for these cases a regular unimodular triangulation of the last polytope
found with the projections (cubic excess 283–8,473), or a random quadratic height of the form (3.4) — and moves the
heights along rays, following the cones of the minimum height graphs crossed by each ray, to lower the cubic excess.
A height function with cubic excess zero is checked by Proposition 3.6: `discovery/discover.jl --finish problem
candidate` computes its minimum height graph, enumerates the maximal cliques, applies the checks of Proposition 3.6,
assembles the projection certificate and replays it. Time per case: minutes to a day on one node; the two largest
last polytopes (`F.9D.f16.0094856`, `F.9D.f16.0094268`) took four node-days each. The 36 searched certificates of
dimension 9 were found by Algorithm 3.8 without recentering (`src/height_search/search.py`); `F.9D.f18.0141900`
projects to T(3,4) and uses its triangulation (Section 4.5). `discovery/runs/dim9/original_searches.tsv` lists the
32 with a last polytope of dimension 5 or 6: the last polytope, the cubic excess at the start, and the moves and
times of the searches.

In dimension 8 the hard cases are eleven: two project to dimension 5 (`F.8D.151696`, `F.8D.196522`; 486 and 745
lattice points), and nine project to dimension 4 and were not settled by stage 2. All eleven hold triangulations
found by the height search: the nine from the default starting height (Lemma 3.7) in under a second, the two from a
random quadratic height (Section 4.3 of the paper; `height_search.py --no-escalation`, 29.6 s and 96.9 s on one
core).

The height search is written in C and Python rather than Julia; its output is a height function, which is checked
from scratch, so it has no bearing on the soundness of a certificate.

## 5. The special cases (Section 4.1, Table 1)

* **R = `F.6D.0803`** — projection along e5 (one of the 9 of its 87 directions satisfying Proposition 2.2 that pass
  the test of Section 2.2) to a five-dimensional polytope with 232 lattice points, subdivided by two hyperplanes; the
  height search from the default starting height (cubic excess 106) reaches cubic excess 0 in 223 moves (96–984 over
  seeds 1–40) (`discovery/R/README.md`).
* **T(3,4) = `F.6D.2616`** — none of its 87 directions passes the test. The height search from the edge graph of
  Berggren's triangulation (cubic excess 88), with a realizing height function from a linear program for (3.2):
  106 moves, 175 quadratic fibers changed (`transportation/t34/`, [T(3,4)](T34.md)).
* **T(3,5) = `F.8D.196523`** — none of its 495 directions passes the test. Searches on all 3,391 lattice points from
  the edge graph of Berggren's triangulation (cubic excess 11,949): the height search alone reached cubic excess 0
  in two runs; in two more the height search stalled and Algorithm 3.11 finished, in one after several passes and in
  the other by step P3 alone ([T(3,5)](T35.md), `transportation/t35/`).

## 6. Reproducing a case

The search on the last polytope alone, from the projections recorded in the certificate (Python; §0 for what it
needs):

```sh
python3 discovery/rerun_terminals.py --ids F.9D.f13.0000221 --out runs/terminals
```

From scratch with the bounds of the paper (stages 1–3; Julia). The first line writes the facets of the polytope from
its certificate, so no connection to polyDB is needed; `--polydb F.9D.f13.0000221` in place of `--facets FILE` takes
them from polyDB:

```sh
python3 discovery/facets.py F.9D.f13.0000221 --out runs/facets
julia --project=. discovery/discover.jl --facets runs/facets/F.9D.f13.0000221.json --output runs/out
```

A hard case: stages 1–3, then problem files of the height search for the lowest projected polytopes (stage 4), a
height search on one of them (`START` stands for a file with a starting height, for example from
`src/height_search/default_start.py`), and the certificate from its result:

```sh
python3 discovery/facets.py F.9D.f16.0094268 --out runs/facets
julia --project=. discovery/discover.jl --facets runs/facets/F.9D.f16.0094268.json --hard-dir runs/hard
python3 src/height_search/search.py --problem runs/hard/F.9D.f16.0094268.state1.qtn_problem.json --anchor START \
    --output run --seconds 3600 --then-repair --auto-regions
julia --project=. discovery/discover.jl --finish runs/hard/F.9D.f16.0094268.state1.qtn_problem.json \
    run/BEST_SCORE0_*.candidate.json.gz --output runs/out
```

A rerun is not bit-identical: the searches are randomized or depend on timing, so a rerun generally finds a
*different* quadratic triangulation of the same last polytope.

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
  pass left open (a line `inconclusive` is tried again when the bounds are other ones), then `CAPS=escalation`. What
  is still open is run singly, with all passes and stage 3:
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
  least 32 shards.
* **Further passes.** The first pass (`CAPS=main3`) looks for last polytopes of dimension at most 3. In the
  certificates, 16 polytopes of dimension 8 and 168,458 of dimension 9 have a last polytope of larger dimension:
  these are left open and go to the same commands with `CAPS=main4` and then `CAPS=escalation` in the environment,
  which work on the same journals; then the single cases, and for the hard cases the problem files and the height
  search (§4, §6).
* **The documents.** `python3 discovery/collect.py --run RUN --dims 8 9 --out RUN/certificates --records RUN/records
  --cache RUN/cache`, then `python3 certificates/verify.py --root RUN/certificates --out RUN/verification --dims 8 9`.
  `collect.py` holds the documents of a dimension in memory: 0.8 GB for dimension 8 (measured on the documents of
  `certificates/dim8`, 33 seconds), so about 9 GB for dimension 9.

The certificates of dimensions 8 and 9 in `certificates/` come from the stages of §§1–4 run separately on these
dimensions, with the triangulations of the last polytopes described in §8; `discover_dimensions.sh` has been run on
whole dimensions only for dimensions 1 to 7. `discovery/runs/dim8` and `discovery/runs/dim9` therefore hold no table
of a run: they hold the counts of the certificates and the searches of `rerun_terminals.py` named in §0.

### The run of dimensions 1 to 7

`sh discovery/discover_dimensions.sh RUN 6 1 2 3 4 5 6 7` on an Apple-silicon Mac (Julia 1.12.6, OSCAR 1.8.2,
Polymake.jl 0.13.13; `CAPS=main3`), then `collect.py` into `certificates/`. The records are in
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
  after 581 s, and the certificate of R is a projection to dimension 5 (§5); T(3,4) has no projection that passes
  the test (§5); the last polytope of `F.7D.010348` has dimension 4 (`CAPS=main4`). Their documents, and those of
  the other 15 polytopes outside the theorem of Haase–Paffenholz–Piechnik–Santos
  (`certificates/dim<d>/BEYOND_HPPS.tsv`), are the certificates described in Section 4.2 of the paper and were kept;
  the run proved those 15 again (5 structural, 10 by projection).
* A second run of the same command (the same machine, unattended; 49 core-hours, 7.9 hours for dimension 7 with 6
  processes) left the same three polytopes open and gave the same documents, byte for byte, in dimensions 1 to 6
  and for 72,248 of the 72,255 polytopes of dimension 7. The other seven are projection certificates in which a time
  limit decided: four have the same projections and other heights, and three end one projection earlier or later.
* The documents: 80,892 in dimensions 1 to 7, the same identifiers and facet rows as Paffenholz's lists of
  dimensions 3 to 7 (`paffenholz.py compare`), all passed by `certificates/verify.py` (docs/VERIFY.md).
* The searches on the last polytopes (`rerun_terminals.py --dims 4 5 6 7`, from the recorded projections): 6,765
  cases, all settled; 6,065 by the default starting height of Lemma 3.7 and 700 by the height search from it, with
  at most 45 moves except for R (265 moves from cubic excess 106); 984 s in all, the sum over the cases.

## 8. What the certificates of dimensions 8 and 9 hold (Table 2)

Every certificate of dimensions 8 and 9 is counted once, by the method that gave it; the counts are those of
Table 2 of the paper.

| method | dimension 8 | dimension 9 |
|---|---:|---:|
| constructions of Section 2.1 | 688,883 | 7,430,924 |
| projection to dimension at most four, then one regular triangulation | 3,526 | 20,365 |
| projection to dimension at most four, then the default starting height (Lemma 3.7) | 45,806 | 621,095 |
| projection to dimension at most four, then another height function of the form (3.4) | 10,858 | 138,815 |
| projection to dimension at most four, then the height search (Algorithm 3.8) | 816 | 18,490 |
| projection to dimension five, then the height search | 2 | 21 |
| projection to dimension six, then the height search | 0 | 11 |
| search without projection (T(3,5)) | 1 | 0 |
| total | 749,892 | 8,229,721 |

* **One regular triangulation**: a regular triangulation of the lattice points of the last polytope computed by
  OSCAR or polymake (and, for one last polytope of dimension 1, its unit intervals), which is unimodular, flag and
  refines Σ′.
* **The default starting height** and **another height function of the form (3.4)** (Section 3.3): the minimum
  height graph of the height function already has cubic excess zero, and its clique complex is the triangulation.
* **The height search** in projected dimension at most four: `src/height_search/height_search.py` from the default
  starting height (in a few cases from a random quadratic height), usually one move and hundredths of a second. The
  recorded heights are small integers, computed by one linear program for (3.2).
* **Projected dimension five and six**: the height search found every one; in dimension 9 these are the certificates
  of stage 4 (§4).
* No certificate in `certificates/` rests on Sections 3.5–3.6 (Algorithms 3.9 and 3.11) except that of T(3,5).

Dimension 7: ten of the eleven projection certificates of `BEYOND_HPPS.tsv` hold the default starting height or
another height function of the form (3.4); `F.7D.010348` holds a height search (7 moves from the default starting
height). Dimension 6: T(3,4) and R hold height searches (§5). The other projection certificates of dimensions 4 to 7
hold the heights that stage 2 found in the run of §7, by one regular triangulation, a height function of the form
(3.4), or the Boolean search of §2 (counted in `discovery/runs/dim<d>/README.md`); every one of them is also settled
by the default starting height or the height search from it (§7).
