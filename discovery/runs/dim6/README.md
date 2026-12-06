# Dimension 6: a run of the discovery

7,622 smooth reflexive polytopes.  Run of 2026-12-04 on an Apple-silicon Mac.  These are the numbers of one run: the
searches are randomized or depend on timing, so another run gives other heights and slightly different counts and
times.

## The pipeline

`sh discovery/discover_dimensions.sh RUN JOBS 6`, then `python3 discovery/collect.py --run RUN --dims 6`: for every
polytope the structural constructions of Section 2.1 in the order type A, product with a segment, product, unit
chimney, simplex fiber, chimney in another direction; then the projection search of Section 2.2 with last polytopes
of dimension at most 3 and at most 250 lattice points (`--caps main3`).

Julia 1.12.6, OSCAR 1.8.2, Polymake.jl 0.13.13; 6 processes side by side.

7,622 polytopes, 7,620 proved; 20,436 s of search in all (the sum over the polytopes).

| structural construction | polytopes | seconds: median | 90% | max | total |
|---|---:|---:|---:|---:|---:|
| type A | 4,054 | <0.001 | 0.001 | 2.4 | 4 |
| unit chimney | 1,911 | 0.001 | 0.004 | 1.9 | 12 |
| simplex fiber | 593 | 0.002 | 0.009 | 0.9 | 6 |
| product with a segment | 315 | 0.001 | 0.004 | 0.0 | 0 |
| product | 133 | 0.001 | 0.004 | 0.0 | 0 |

| projection to dimension | polytopes | coordinates | projections | lattice points: median, max | hyperplanes: median, max | states searched: median, max | seconds: median | 90% | max | total |
|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 73 | input 73 | 4 | 19, 36 | 3, 8 | 5, 5 | 104.085 | 148.526 | 198.6 | 7,951 |
| 3 | 541 | input 541 | 3 | 52, 160 | 2, 10 | 4, 6 | 15.490 | 67.693 | 129.7 | 11,785 |

The quadratic triangulation of the last polytope was found in this run by: the Boolean search 405, a height function of the form (3.4) 118, one regular triangulation (OSCAR) 91 (docs/DISCOVERY.md, section 2).

Not proved with these caps: `F.6D.0803` (R, projection to dimension 5), `F.6D.2616` (T(3,4), direct certificate).
In brackets: the certificate in the document of the polytope, which is the one described in the paper
(`certificates/dim6/BEYOND_HPPS.tsv`).

## The searches on the last polytopes

`python3 discovery/rerun_terminals.py --dims 6 --out DIR`: for every projection certificate the recorded
projections are replayed; then the default starting height of Lemma 3.7, and when its minimum height graph is not
a quadratic triangulation the height search (Algorithm 3.8) from it.  Every result is checked by Proposition 3.6.

615 cases, 615 settled; 88 s in all, median 0.03 s per case (on a two-core Linux virtual machine).

| dimension of the last polytope | cases | default starting height | height search | from a random height | lattice points: median, max | hyperplanes: median, max | cubic excess at the start: median, max | moves: median, max | one move |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 73 | 73 | 0 | 0 | 19, 36 | 3, 8 | - | - | - |
| 3 | 541 | 467 | 74 | 0 | 52, 160 | 2, 10 | 3, 14 | 3, 11 | 17 |
| 5 | 1 | 0 | 1 | 0 | 232, 232 | 2, 2 | 106, 106 | 265, 265 | 0 |

## Files

| file | |
|---|---|
| `discover.tsv.gz` | the pipeline, one line per polytope: decision, construction, seconds, and for a projection the coordinates, the number of projections, the last polytope and the states searched |
| `terminals.jsonl.gz` | the searches on the last polytopes, one line per projection certificate: method, cubic excess of the default starting height, moves, seconds |
| `summary.json` | the numbers of this page |
