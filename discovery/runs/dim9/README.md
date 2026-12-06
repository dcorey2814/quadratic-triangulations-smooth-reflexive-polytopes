# Dimension 9: the certificates and a run of the terminal searches

8,229,721 smooth reflexive polytopes.  The terminal searches below were run on 2026-12-04 on an Apple-silicon Mac;
they are randomized, so another run can give other numbers of moves and other times.

## The pipeline

The certificates of this dimension were not made by one run of `discovery/discover_dimensions.sh`: they come from
the runs that docs/DISCOVERY.md describes in its sections 1 to 4, with the counts and the times of each stage, and
were rewritten as its section 8 describes.  No table of a run, one line per polytope, is kept here; the construction
of every polytope is in its document.  Section 7 there says how to run the pipeline on the whole dimension again and
what that costs.  The counts below are those of `certificates/dim9`.

| certificate | polytopes |
|---|---:|
| unit chimney | 4,565,874 |
| simplex fiber | 1,712,850 |
| product with a segment | 747,042 |
| product | 399,782 |
| type A | 5,376 |
| projection to dimension 2 | 83,866 |
| projection to dimension 3 | 546,473 |
| projection to dimension 4 | 168,426 |
| projection to dimension 5 | 21 |
| projection to dimension 6 | 11 |
| all | 8,229,721 |

## The terminal searches

`python3 discovery/rerun_terminals.py --dims 9 --ids-file IDS --out DIR --rays-only --jobs 8 --seconds 300`: for the
18,490 projection certificates that hold a height search and whose last polytope has dimension at most 4 (the 32
with a last polytope of dimension 5 or 6 were not run again, and the last section has the searches that found them;
the other 780,275 hold explicit heights or a regular triangulation) the recorded projections are replayed; then the
default starting height of Lemma 3.7, and when its minimum height graph is not a quadratic triangulation the height
search (Algorithm 3.8) from it.  Every result is checked by Proposition 3.6.

18,490 cases, 18,490 settled; 145,208 s in all, median 7.59 s per case.

The times are those of the script as it was that day: it prepared three random starting heights for every case and
ran the default starting height in a process of its own, and nearly all of the time of a typical case is this
preparation, not the search.  The run took 5 hours with 8 processes.

| dimension of the last polytope | cases | default starting height | height search | from a random height | lattice points: median, max | hyperplanes: median, max | cubic excess at the start: median, max | moves: median, max | one move |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | 0 | 5 | 0 | 26, 34 | 3, 4 | - | 1, 1 | 5 |
| 3 | 10,346 | 0 | 10,346 | 0 | 52, 460 | 3, 26 | - | 1, 56 | 7,470 |
| 4 | 8,139 | 0 | 8,139 | 0 | 152, 661 | 1, 11 | - | 1, 338 | 7,593 |

## The searches that found the 32 certificates with a last polytope of dimension 5 or 6 (2026-09-27 to 2026-10-01)

These 32 certificates were not run again with the others on 2026-12-04; one of them, F.9D.f15.0585360, was run again
on 2026-12-05 (docs/DISCOVERY.md, section 0).  The table records the searches of 2026 that found the heights they
hold; the numbers were put together from the records of those searches, which are not in this repository, and every
row was checked against the document in `certificates/dim9` (the projections replayed: dimension, hyperplanes,
lattice points and normalized volume of the last polytope).  The searches are height searches (Section 3.4;
docs/DISCOVERY.md, section 4), nearly all from a regular unimodular triangulation of the last polytope that is not
flag; its cubic excess is the excess at the start.

*By the first runs* (15 polytopes): one process on one core, from the regular unimodular triangulation recorded with
the projections; moves and seconds are those of the whole search.  *On a cluster node* with an excess after the
first runs (9 polytopes): the first runs, 30 minutes on one core, stopped at that excess, and the search was
finished by runs side by side on one node of a cluster, from those heights; the moves and times of the runs on the
cluster were not kept.  *On a cluster node* without it (7 polytopes): the first runs were made on a larger last
polytope, from other projections, and did not finish (remark); the last polytope of the certificate comes from the
projections of the pipeline, and the search on the cluster started from regular unimodular triangulations of it
found among the lower hulls of random heights, the lowest cubic excess among them being the excess at the start.
*No search* (1 polytope): the last polytope is T(3,4).

| polytope | dimension of the last polytope | lattice points | hyperplanes | simplices | cubic excess at the start | after the first runs | moves | seconds | finished | remark |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `F.9D.f15.0012992` | 5 | 764 | 2 | 21,005 | 1,164 | 0 | 12,026 | 223 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0013205` | 5 | 752 | 3 | 22,069 | 590 | 0 | 4,464 | 78 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0193188` | 6 | 603 | 0 | 38,311 | 1,517 | 0 | 142,678 | 2,783 | 2026-09-27, by the first runs | two runs: 103,806 moves to excess 2, then 38,872 moves |
| `F.9D.f15.0193795` | 5 | 740 | 3 | 20,683 | 1,112 | 0 | 2,453 | 55 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0193799` | 5 | 708 | 3 | 19,849 | 1,119 | 0 | 34,033 | 580 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0195508` | 5 | 868 | 4 | 25,173 | 2,009 | 0 | 28,158 | 591 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0299511` | 5 | 611 | 0 | 14,230 | 637 | 0 | 17,604 | 247 | 2026-09-27, by the first runs | two runs: 1,248 moves to excess 46, then 16,356 moves |
| `F.9D.f15.0459983` | 5 | 1,051 | 1 | 28,885 | 1,385 | 0 | 11,834 | 712 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0504326` | 5 | 591 | 2 | 15,269 | 802 | 0 | 1,898 | 35 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0504330` | 5 | 611 | 3 | 15,509 | 1,008 | 0 | 26,857 | 357 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0585360` | 5 | 985 | 2 | 28,378 | 812 | 0 | 2,723 | 196 | 2026-09-27, by the first runs | - |
| `F.9D.f15.0591641` | 5 | 634 | 1 | 15,489 | 616 | - | - | - | by 2026-09-28, on a cluster node | start: one regular unimodular triangulation found for this polytope; first runs on another last polytope (dimension 6, 2,175 lattice points, no hyperplane): excess 8,473 to 786 in 1,800 s |
| `F.9D.f15.0735570` | 5 | 533 | 2 | 13,650 | 1,116 | 0 | 8,666 | 102 | 2026-09-27, by the first runs | - |
| `F.9D.f15.1700634` | 6 | 1,156 | 0 | 93,237 | 984 | 14 | - | - | 2026-09-27, on a cluster node | first runs: 1,800 s |
| `F.9D.f15.1701943` | 6 | 1,230 | 0 | 108,477 | 5,461 | 130 | - | - | 2026-09-27, on a cluster node | first runs: 1,800 s |
| `F.9D.f16.0094268` | 6 | 1,382 | 3 | 119,345 | 4,517 | 500 | - | - | 2026-10-01, on a cluster node | first runs: 1,800 s; about four node-days; finished from a random quadratic height (cubic excess 8,906 at its start), not from the recorded triangulation |
| `F.9D.f16.0094855` | 6 | 748 | 3 | 53,493 | 2,708 | 46 | - | - | 2026-09-27, on a cluster node | first runs: 1,800 s |
| `F.9D.f16.0094856` | 6 | 1,122 | 3 | 94,606 | 4,280 | 320 | - | - | 2026-10-01, on a cluster node | first runs: 1,800 s; about four node-days; finished from a random quadratic height (cubic excess 4,352 at its start), not from the recorded triangulation |
| `F.9D.f16.0437088` | 5 | 381 | 2 | 8,270 | 416 | 0 | 458 | 6 | 2026-09-27, by the first runs | - |
| `F.9D.f16.0492393` | 5 | 877 | 5 | 25,224 | 990 | - | - | - | by 2026-09-28, on a cluster node | start: one regular unimodular triangulation found for this polytope; first runs on another last polytope (dimension 6, 1,599 lattice points, no hyperplane): excess 7,932 to 1,633 in 1,800 s |
| `F.9D.f16.0603630` | 5 | 611 | 1 | 14,357 | 527 | 0 | 395 | 13 | 2026-09-27, by the first runs | - |
| `F.9D.f16.0621333` | 5 | 634 | 1 | 15,489 | 383 | - | - | - | by 2026-09-28, on a cluster node | start: one regular unimodular triangulation found for this polytope; first runs on another last polytope (dimension 6, 2,175 lattice points, 1 hyperplane): excess 8,473 to 809 in 1,800 s |
| `F.9D.f16.0624417` | 6 | 610 | 1 | 38,375 | 2,005 | 65 | - | - | 2026-09-27, on a cluster node | first runs: 1,800 s |
| `F.9D.f16.0624421` | 6 | 603 | 1 | 38,311 | 1,333 | 74 | - | - | 2026-09-27, on a cluster node | first runs: 1,841 s |
| `F.9D.f16.0624780` | 6 | 610 | 1 | 38,375 | 2,005 | 41 | - | - | 2026-09-27, on a cluster node | first runs: 1,800 s |
| `F.9D.f16.0836174` | 5 | 312 | 1 | 5,432 | 283 | 0 | 265 | 3 | 2026-09-27, by the first runs | - |
| `F.9D.f16.1103014` | 6 | 610 | 1 | 38,375 | 2,005 | 31 | - | - | 2026-09-27, on a cluster node | first runs: 1,848 s |
| `F.9D.f17.0205828` | 5 | 298 | 5 | 5,226 | 227 | - | - | - | 2026-09-27, on a cluster node | start: the best of 3 regular unimodular triangulations found for this polytope; first runs on another last polytope (dimension 6, 943 lattice points, 1 hyperplane): excess 2,622 to 40 in 1,800 s |
| `F.9D.f17.0297340` | 5 | 634 | 6 | 15,489 | 508 | - | - | - | 2026-09-27, on a cluster node | start: one regular unimodular triangulation found for this polytope; first runs on another last polytope (dimension 6, 2,175 lattice points, 1 hyperplane): excess 8,473 to 807 in 1,800 s |
| `F.9D.f17.0297474` | 5 | 298 | 5 | 5,226 | 167 | - | - | - | 2026-09-27, on a cluster node | start: the best of 4 regular unimodular triangulations found for this polytope; first runs on another last polytope (dimension 6, 943 lattice points, 1 hyperplane): excess 2,622 to 44 in 1,800 s |
| `F.9D.f18.0064414` | 5 | 298 | 1 | 5,226 | 123 | - | - | - | 2026-09-27, on a cluster node | start: the best of 4 regular unimodular triangulations found for this polytope; first runs on another last polytope (dimension 6, 943 lattice points, 1 hyperplane): excess 2,622 to 44 in 1,800 s |
| `F.9D.f18.0141900` | 6 | 415 | 0 | 25,020 | - | - | - | - | no search | the last polytope is T(3,4), and the certificate holds its triangulation |

## Files

| file | |
|---|---|
| `terminals.jsonl.gz` | the terminal searches, one line per projection certificate: method, cubic excess of the default starting height (where it was recorded), moves, seconds |
| `original_searches.tsv` | the table of the section "The searches that found the 32 certificates with a last polytope of dimension 5 or 6 (2026-09-27 to 2026-10-01)" |
| `summary.json` | the numbers of the first sections |
