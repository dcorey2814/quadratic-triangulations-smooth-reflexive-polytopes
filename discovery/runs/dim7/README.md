# Dimension 7: a run of the discovery

72,256 smooth reflexive polytopes.  Run of 2026-12-04 on an Apple-silicon Mac.  These are the numbers of one run:
the searches are randomized or depend on timing, so another run gives other heights and slightly different counts
and times.

## The pipeline

`sh discovery/discover_dimensions.sh RUN JOBS 7`, then `python3 discovery/collect.py --run RUN --dims 7`: for every
polytope the structural constructions of Section 2.1 in the order type A, product with a segment, product, unit
chimney, simplex fiber, chimney in another direction; then the projection search of Section 2.2 with last polytopes
of dimension at most 3 and at most 250 lattice points (`--caps main3`).

Julia 1.12.6, OSCAR 1.8.2, Polymake.jl 0.13.13; 6 processes side by side.

72,256 polytopes, 72,255 proved; 171,926 s of search in all (the sum over the polytopes).

| structural construction | polytopes | seconds: median | 90% | max | total |
|---|---:|---:|---:|---:|---:|
| type A | 31,489 | <0.001 | 0.001 | 9.0 | 92 |
| unit chimney | 20,676 | 0.001 | 0.004 | 2.4 | 65 |
| simplex fiber | 8,809 | 0.003 | 0.007 | 1.9 | 45 |
| product with a segment | 3,568 | 0.001 | 0.002 | 0.1 | 4 |
| product | 1,621 | 0.001 | 0.003 | 0.3 | 6 |

| projection to dimension | polytopes | coordinates | projections | lattice points: median, max | hyperplanes: median, max | states searched: median, max | seconds: median | 90% | max | total |
|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 756 | input 756 | 5 | 18, 50 | 3, 12 | 6, 13 | 92.471 | 134.717 | 288.0 | 76,018 |
| 3 | 5,336 | input 5,336 | 4 | 59, 249 | 3, 18 | 5, 21 | 10.810 | 47.279 | 209.0 | 94,726 |

The quadratic triangulation of the last polytope was found in this run by: the Boolean search 4,455, a height function of the form (3.4) 1,087, one regular triangulation (OSCAR) 550 (docs/DISCOVERY.md, section 2).

Not proved with these caps: `F.7D.010348` (projection to dimension 4).  In brackets: the certificate in the document
of the polytope, which is the one described in the paper (`certificates/dim7/BEYOND_HPPS.tsv`).

## The searches on the last polytopes

`python3 discovery/rerun_terminals.py --dims 7 --out DIR`: for every projection certificate the recorded
projections are replayed; then the default starting height of Lemma 3.7, and when its minimum height graph is not
a quadratic triangulation the height search (Algorithm 3.8) from it.  Every result is checked by Proposition 3.6.

6,093 cases, 6,093 settled; 879 s in all, median 0.06 s per case (on a two-core Linux virtual machine).

| dimension of the last polytope | cases | default starting height | height search | from a random height | lattice points: median, max | hyperplanes: median, max | cubic excess at the start: median, max | moves: median, max | one move |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 756 | 756 | 0 | 0 | 18, 50 | 3, 12 | - | - | - |
| 3 | 5,336 | 4,721 | 615 | 0 | 59, 249 | 3, 18 | 3, 30 | 3, 45 | 148 |
| 4 | 1 | 0 | 1 | 0 | 85, 85 | 3, 3 | 7, 7 | 7, 7 | 0 |

## Files

| file | |
|---|---|
| `discover.tsv.gz` | the pipeline, one line per polytope: decision, construction, seconds, and for a projection the coordinates, the number of projections, the last polytope and the states searched |
| `terminals.jsonl.gz` | the searches on the last polytopes, one line per projection certificate: method, cubic excess of the default starting height, moves, seconds |
| `summary.json` | the numbers of this page |
