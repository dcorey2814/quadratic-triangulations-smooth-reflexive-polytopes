# Dimension 1: a run of the discovery

1 smooth reflexive polytope.  Run of 2026-12-04 on an Apple-silicon Mac.  These are the numbers of one run: the
searches are randomized or depend on timing, so another run gives other heights and slightly different counts and
times.

## The pipeline

`sh discovery/discover_dimensions.sh RUN JOBS 1`, then `python3 discovery/collect.py --run RUN --dims 1`: for every
polytope the structural constructions of Section 2.1 in the order type A, product with a segment, product, unit
chimney, simplex fiber, chimney in another direction; then the projection search of Section 2.2 with last polytopes
of dimension at most 3 and at most 250 lattice points (`--caps main3`).

Julia 1.12.6, OSCAR 1.8.2, Polymake.jl 0.13.13; one process.

1 polytope, 1 proved; 0 s of search in all (the sum over the polytopes).

| structural construction | polytopes | seconds: median | 90% | max | total |
|---|---:|---:|---:|---:|---:|
| segment | 1 | <0.001 | <0.001 | <0.001 | 0 |

## Files

| file | |
|---|---|
| `discover.tsv.gz` | the pipeline, one line per polytope: decision, construction, seconds, and for a projection the coordinates, the number of projections, the last polytope and the states searched |
| `summary.json` | the numbers of this page |
