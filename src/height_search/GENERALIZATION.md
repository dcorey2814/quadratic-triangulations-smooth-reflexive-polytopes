# What in the first version of the engine was special to T((5,5,5),(3,3,3,3,3)), and what carries over

The first version of this program was written for F.8D.196523 alone; `qtn` is its generalisation.

## Special to F.8D.196523 (replaced in qtn)

| in the first version | why it was special | in qtn |
|---|---|---|
| point enumeration by a recursion over 3×5 tables with row sums 5 and column sums 3 | the polytope was defined by its margins | any `points` list; keys are mixed-radix with base 3·range+1 per coordinate |
| cubic targets by a recursion over tables with row sums 15 / column sums 9 | the same | lattice points of 3P from the `facets` (box enumeration, ≤ 2^28 cells) or the sumset P+P+P |
| base-10 keys of the first two rows | 15 coordinates in 0..3, third row determined | general mixed radix; overflow guard at 2^62 |
| the 15 cell masks (`--facet 2`, `--mask 7:6-9`, `--region 7:2-3`) | facets were x_ij = 0, chimney tops x_ij ≥ 6 | masks by affine functionals: `F<i>` facet, `C<i>` coordinate, `W<i>` wall; a "chimney top" of a facet functional ℓ with maximum L is `ℓ ≥ 3L−3` (moves on the points with ℓ ≥ L−1) |
| the automatic region choice over 15 cells × {facet, top} | | over all facets × {facet, top} and all walls (wall slice: targets with all three points on the wall) |
| a verifier and candidate schema specific to F.8D.196523 | | `check.py` (from scratch, NumPy) and the `regular_unimodular_hpps_v1` certificate schema with flag fields, which `src/projection/Convert.jl` reads |
| the symmetry group S3 × S5 (used only in the early anchor diversification) | | not used |
| static array sizes compiled into the engine (`N = 3391`, …) | | runtime sizes; one point set per process |
| no walls | T(5,5,5)(3,3,3,3,3) was attacked directly | walls = illegal pairs; an illegal winner is a missing target, so the search stays inside the wall-compatible states and every certificate refines the walls automatically |

## Generic (unchanged code)

* the exact engine: 128-bit integer heights, incremental winners and carrier counts, the wall-crossing scan along an
  integer ray through the chambers of the degree-two arrangement, `commit`, re-centring, halving, formal flips;
* the objective (cubic duplicate excess with the no-missing constraint) and its masked / weighted forms;
* the penalty-guided local search (`search.py`): hot vertices, tabu, escape ceiling, penalties, sweeps, plateau moves,
  restarts, the shared pool and adoption, the four worker profiles, the deterministic `--clock iters` mode;
* region-first: phase A (solve one region privately with the masked objective, moves on its points) → phase B (repair
  with the full objective; solved regions kept by weight or by freezing) → next region, automatic choice by defect count;
* the LP realisation of formal moves (`lp_realize.py`), the target-graph lane (a flag triangulation as a target);
* the node supervisor (`run_node.py`) and the PBS job preamble.

## What the dim-9 terminals showed

* the regular unimodular (non-flag) triangulations recorded with the chains are ideal anchors: they load with 0 missing and
  0 illegal, and their score is exactly their empty-triangle count (a unimodular triangulation's cubic duplicate excess
  equals its number of empty triangles);
* dimension 4 and 5 terminals (up to ~1,000 points, 0–4 walls) fall in seconds to minutes on one core from those
  anchors; the dimension-6 terminals behave like F8D (they reach the low tens and stall), and are the cases for the
  cluster (`pbs/case.pbs`);
* the wall slice appears as a region of its own (e.g. 0624421: 20 of 81 residual defects had all three points on the
  wall), and is solved by the same phase-A/phase-B mechanism.
