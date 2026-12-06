# Dimension 5: a run of the discovery

866 smooth reflexive polytopes.  Run of 2026-12-04 on an Apple-silicon Mac.  These are the numbers of one run: the
searches are randomized or depend on timing, so another run gives other heights and slightly different counts and
times.

## The pipeline

`sh discovery/discover_dimensions.sh RUN JOBS 5`, then `python3 discovery/collect.py --run RUN --dims 5`: for every
polytope the structural constructions of Section 2.1 in the order type A, product with a segment, product, unit
chimney, simplex fiber, chimney in another direction; then the projection search of Section 2.2 with last polytopes
of dimension at most 3 and at most 250 lattice points (`--caps main3`).

Julia 1.12.6, OSCAR 1.8.2, Polymake.jl 0.13.13; 6 processes side by side.

866 polytopes, 866 proved; 1,140 s of search in all (the sum over the polytopes).

| structural construction | polytopes | seconds: median | 90% | max | total |
|---|---:|---:|---:|---:|---:|
| type A | 551 | <0.001 | 0.001 | 1.4 | 5 |
| unit chimney | 203 | 0.001 | 0.003 | 0.7 | 3 |
| product with a segment | 29 | 0.001 | 0.001 | 0.0 | 0 |
| simplex fiber | 20 | 0.003 | 0.190 | 0.3 | 1 |
| product | 8 | 0.001 | 0.002 | 0.0 | 0 |

| projection to dimension | polytopes | coordinates | projections | lattice points: median, max | hyperplanes: median, max | states searched: median, max | seconds: median | 90% | max | total |
|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 55 | input 55 | 2 | 45, 90 | 1, 6 | 3, 3 | 7.765 | 69.204 | 132.2 | 1,132 |

The quadratic triangulation of the last polytope was found in this run by: the Boolean search 36, one regular triangulation (OSCAR) 11, a height function of the form (3.4) 8 (docs/DISCOVERY.md, section 2).

## The searches on the last polytopes

`python3 discovery/rerun_terminals.py --dims 5 --out DIR`: for every projection certificate the recorded
projections are replayed; then the default starting height of Lemma 3.7, and when its minimum height graph is not
a quadratic triangulation the height search (Algorithm 3.8) from it.  Every result is checked by Proposition 3.6.

55 cases, 55 settled; 17 s in all, median 0.03 s per case (on a two-core Linux virtual machine).

| dimension of the last polytope | cases | default starting height | height search | from a random height | lattice points: median, max | hyperplanes: median, max | cubic excess at the start: median, max | moves: median, max | one move |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 55 | 46 | 9 | 0 | 45, 90 | 1, 6 | 4, 8 | 4, 7 | 2 |

## Files

| file | |
|---|---|
| `discover.tsv.gz` | the pipeline, one line per polytope: decision, construction, seconds, and for a projection the coordinates, the number of projections, the last polytope and the states searched |
| `terminals.jsonl.gz` | the searches on the last polytopes, one line per projection certificate: method, cubic excess of the default starting height, moves, seconds |
| `summary.json` | the numbers of this page |
