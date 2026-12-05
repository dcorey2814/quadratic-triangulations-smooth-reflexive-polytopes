# Dimension 8: the certificates and a run of the terminal searches

749,892 smooth reflexive polytopes.  The terminal searches below were run on 2026-12-04 on an Apple-silicon Mac;
they are randomized, so another run can give other numbers of moves and other times.

## The pipeline

The certificates of this dimension were not made by one run of `discovery/discover_dimensions.sh`: they come from
the runs that docs/DISCOVERY.md describes in its sections 1 to 4, with the counts and the times of each stage, and
were rewritten as its section 8 describes.  No table of a run, one line per polytope, is kept here; the construction
of every polytope is in its document.  Section 7 there says how to run the pipeline on the whole dimension again and
what that costs.  The counts below are those of `certificates/dim8`.

| certificate | polytopes |
|---|---:|
| type A | 264,144 |
| unit chimney | 248,106 |
| simplex fiber | 116,337 |
| product with a segment | 40,767 |
| product | 19,529 |
| projection to dimension 1 | 1 |
| projection to dimension 2 | 7,097 |
| projection to dimension 3 | 53,895 |
| projection to dimension 4 | 13 |
| projection to dimension 5 | 2 |
| direct certificate | 1 |
| all | 749,892 |

## The terminal searches

`python3 discovery/rerun_terminals.py --dims 8 --ids-file IDS --out DIR --jobs 8 --seconds 300`: for the 818
projection certificates that hold a height search (the other 60,190 hold explicit heights or a regular
triangulation) the recorded projections are replayed; then the default starting height of Lemma 3.7, and when its
minimum height graph is not a quadratic triangulation the height search (Algorithm 3.8) from it.  Every result is
checked by Proposition 3.6.

818 cases, 818 settled; 6,518 s in all, median 6.94 s per case.

The times are those of the script as it was that day: it prepared three random starting heights for every case and
ran the default starting height in a process of its own, and nearly all of the time of a typical case is this
preparation, not the search.  The two cases with a last polytope of dimension 5 are `F.8D.151696` (8,490 moves, 255
s) and `F.8D.196522` (15,597 moves, with the second seed; 435 s).

| dimension of the last polytope | cases | default starting height | height search | from a random height | lattice points: median, max | hyperplanes: median, max | cubic excess at the start: median, max | moves: median, max | one move |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 803 | 0 | 803 | 0 | 50, 243 | 3, 17 | - | 1, 7 | 519 |
| 4 | 13 | 0 | 13 | 0 | 166, 289 | 3, 6 | - | 20, 159 | 0 |
| 5 | 2 | 0 | 2 | 0 | 615.5, 745 | 3, 4 | - | 12,043.5, 15,597 | 0 |

## Files

| file | |
|---|---|
| `terminals.jsonl.gz` | the terminal searches, one line per projection certificate: method, cubic excess of the default starting height (where it was recorded), moves, seconds |
| `summary.json` | the numbers of this page |
