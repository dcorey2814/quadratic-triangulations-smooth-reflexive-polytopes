# height_search — the height search (Section 3.4, Algorithm 3.8)

This folder holds the height search of Section 3.4 (Algorithm 3.8) and the tools around it: an exact C engine that
moves integer heights along rays through the cones of the minimum height graphs and keeps the cubic excess up to
date, two search programs built on it, a driver for a whole node, the default starting height of Lemma 3.7
(`default_start.py`), and two independent checkers of Proposition 3.6. The engine is the file `qtncore.c`, built as
`libqtn.so` and loaded by `qtn.py`; problem files written by the Julia pipeline for it end in `.qtn_problem.json`.

| program | what it is | used for |
|---|---|---|
| `qtncore.c` → `libqtn.so`, `qtn.py` | the exact engine and its ctypes wrapper, shared by both search programs | everything below |
| `height_search.py` | Algorithm 3.8 with recentering at a stall, and Algorithm 3.11 (`src/search_on_pairs`) at a further stall; `--no-escalation`: rays only | the height searches in the certificates of dimensions 7 to 9 apart from the hard cases of dimension 9 (docs/DISCOVERY.md §8), T(3,4) and R |
| `search.py` | Algorithm 3.8 alone (rays, the allowance k, a shared pool of height functions, deterministic `--clock iters` and `--stats` for repeatable runs, phases restricted to regions) | the hard cases of dimension 9 (docs/DISCOVERY.md §4), the runs on T(3,5) |
| `run_node.py` | many `search.py` workers on one node with a shared pool, a recentering lane and a lane for step P3 of Algorithm 3.11 (both need `src/search_on_pairs`) | the runs on a cluster node |
| `default_start.py` | the default starting height of Lemma 3.7 | the start of most searches |
| `make_anchor.py` | random quadratic heights of the form (3.4) | other starts |
| `compact.py` | small integer heights realizing a minimum height graph, by one linear program for (3.2) | the heights in the certificates |
| `check.py`, `flag_check.py` | independent checks of Proposition 3.6 from scratch (NumPy) | |
| `problem.py`, `tools.py`, `sweep.py`, `finalize.py`, `lp_realize.py`, `qtn_anchor_check.py`, `make_f8d_problem.py`, `selftest.py` | problem files and regions, reports, batches of cases, utilities, the problem file of T(3,5), the engine's self-test | |

Build once: `cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c` (Python 3 and NumPy; SciPy,
`highspy` and `python-sat` for recentering and Algorithm 3.11).

## The problem file

```json
{"name": "...", "dimension": d, "points": [[x_1..x_d], ...],
 "facets": [[b, a_1..a_d], ...],        // b + a.x >= 0 on P (used to enumerate 3P and as region functionals)
 "walls":  [[c_0, c_1..c_d], ...]}      // the hyperplanes cutting out the subdivision Σ (may be empty)
```

The points are the lattice points A of a polytope P (in Section 2.2, the projected polytope), and the hyperplanes cut
out the subdivision Σ that the triangulation must refine. The cubic fibers are indexed by the lattice points of 3P,
enumerated in the box of 3P when it has at most 2^28 cells and otherwise as the sums A + A + A. A starting height file
(`--anchor`) is any candidate file with integer heights (`regular_height_vector` or `heights`) whose minimum height
graph is 2-consistent and compatible with Σ.

## What the engine computes

For a height function h on A it keeps, for every nonempty quadratic fiber, the monomial of least height (it must be
unique, and the square must win the fiber over 2a), so the minimum height graph G_h; an edge that crosses Σ is
counted as a defect, so a graph of excess zero is compatible with Σ. For every nonempty cubic fiber it keeps the
number of standard monomials for G_h, and the cubic excess e(G_h) of Definition 1.5. Along a ray h + tv with v
changing one to four heights it finds the values of t at which a quadratic fiber changes its monomial of least
height, and recounts only the triples that contain an edge added or removed (Section 3.4, Figure 1). When the
minimum height graph comes from a regular unimodular triangulation, its cubic excess is the number of triples of
pairwise adjacent vertices that do not span a face.

A height function of cubic excess zero is checked by Proposition 3.6: `check.py --certificate` (or
`python3 -m search_on_pairs certify`) computes the maximal cliques of G_h, checks that each spans a unimodular
simplex, that there are Vol(P) of them, that (3.3) holds and that no edge crosses Σ.

## `height_search.py`

| Algorithm 3.8 | `height_search.py` |
|---|---|
| H1: if e(G_h) = 0, clear denominators and apply the checks of Proposition 3.6 | a state of excess 0 is written as `BEST_SCORE0_*.candidate.json.gz`; `compact.py` gives small integer heights, `check.py --certificate` (or `search_on_pairs certify`) applies the checks |
| H2: random directions changing the heights of at most four points; successive intervals along each ray; intervals whose graph is 2-consistent and compatible with Σ; recount only the triples containing a changed edge | the engine: sparse integer rays (one to four coordinates), the cones of the minimum height graphs crossed by the ray, graphs with an edge crossing Σ rejected, incremental recount of the cubic fibers |
| H3: move to the first interval of lower excess; otherwise to an interval not visited recently whose excess is at most k above the least found | `--moves guided` (default): a cone of lower excess if one is found, otherwise a cone not visited recently (a tabu list) of excess at most k = `--escape` (default 12) above the least found; `--moves lower`: lower excess only |
| H4: a new round from a height function of least excess, optionally recentered (a height function with values in [−1, 1] realizing G_h that maximizes the least difference in (3.2), by linear programming) | at a stall the best graph is recentered (`search_on_pairs.recentre.centre_graph`); at its next stall, at excess ≤ `--sat-max-excess` (default 12), Algorithm 3.11 (`search_on_pairs.pairs`) runs, and the rays continue from the height function it gives; `--no-escalation` turns both off |

A stall is `--stall-rays` rays (default max(3000, 12 N)) without a graph of lower excess. With `--moves lower` a
sweep of all rays along one coordinate plus a batch of sparse rays that finds nothing is a stall, and the run stops
when recentering and Algorithm 3.11 are both exhausted. The state file is written every `--write-every` seconds and
at the end; with `--compact-max-points N` a solved state of a problem with at most N points is written with small
recentered heights. `SUMMARY.json` reports rays, cones evaluated, recenterings, passes of Algorithm 3.11 and
dependences (3.5).

```bash
cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c
pip install numpy scipy highspy python-sat
python3 height_search.py --problem P.json --anchor START.json --output run --seconds 300 \
        --then-repair --auto-regions --stall-region 120 --formal-every 0
python3 -m search_on_pairs certify P.json run/BEST_SCORE0_*.candidate.json.gz     # PYTHONPATH=../search_on_pairs
```

`search_on_pairs` must be importable (it is found in `../search_on_pairs`). `START.json` can be written by
`default_start.py` (Lemma 3.7) or `make_anchor.py` (random quadratic heights).

## `search.py` and `run_node.py`

`search.py` is Algorithm 3.8 without recentering or Algorithm 3.11 in the worker. Its options:

* `--then-repair --auto-regions`: when the search on all of A has stalled for `--stall-region` seconds (or gains
  less than `--stall-min-gain` (10) and 2 % of the excess in that time), the region (a facet, the top of a facet, or
  the points on a hyperplane of Σ) holding the most triples in excess is searched alone, with moves on its points
  only; then the search on all of A continues with that region's points fixed (`--repair-weight`, default 0) or
  weighted, and so on. `--regions MASK/REGION` names the first region; `--auto-max` (300), `--top-weight` (0.6) and
  `--region-max-seconds` (600) tune the automatic choice.
* `--allow-missing W`: accepts a start in which some cubic fibers have no standard monomial, counts each as W, and
  drives them out; such states never enter the shared pool.
* `--clock iters --max-iters N`: every stall is measured in iterations instead of seconds, so one worker with a given
  `--seed` follows the same route on every run; `--stats` writes `stats.jsonl` (one record per lowering of the least
  excess: cones entered, rays tried, the last ray, quadratic and cubic fibers changed) and `STATS.json` (moves to
  lower, equal and higher excess).
* `--escape E` (default 12) is the allowance k of Algorithm 3.8; the runs on T(3,5) used 120 and 240.

`run_node.py --problem P.json --anchors DIR --workers W --then-repair --auto-regions --repair-weight 10` runs W
workers with a shared pool of height functions. Its recentering lane (`--recentre-every`, needs `src/search_on_pairs`
on `PYTHONPATH`) recenters the lowest states of the pool and writes them back as `RECENTRED…` states, which stalled
workers take as their new position (`--stall-recentre`); `--attach POOL` joins the pool of another run (for example
on a second node), `--stop-glob` stops on a file.

```bash
python3 tools.py report P.json START.json
python3 search.py --problem P.json --anchor START.json --output run \
        --seconds 1800 --then-repair --auto-regions --stall-region 120 --formal-every 0
python3 check.py --problem P.json --input run/BEST_SCORE0_*.candidate.json.gz --certificate qt.json.gz
python3 compact.py --problem P.json --input run/BEST_SCORE0_*.candidate.json.gz --output small.candidate.json.gz
```

`tools.py report` prints the cubic excess of the start and the regions its triples in excess lie in; `check.py
--certificate` checks the result from scratch and writes the maximal simplices, which `src/projection/Convert.jl`
turns, with the projections, into a projection certificate of the Julia package.
