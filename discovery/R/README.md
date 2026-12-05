# R = F.6D.0803: projection and height search (paper, Section 4.2 and Table 1)

| file | content |
|---|---|
| `directions.json` | all 87 directions of Proposition 2.2 up to sign, each with a unimodular matrix sending it to e1, the facets and hyperplanes of the image, and the result of the test of Section 2.2 (9 pass) |
| `F.6D.0803.projection.problem.json` | the problem file for the direction e5 (polyDB coordinates): 5-dimensional image, 12 facets, 232 lattice points, 2 hyperplanes, normalized volume 4317 |
| `start.json.gz` | the default starting height (Lemma 3.7): cubic excess 106 |
| `seed1_SCORE0_0000223.candidate.json.gz` | Algorithm 3.8 from `start.json.gz`, seed 1: cubic excess 0 after 223 moves |
| `F.6D.0803.projection.candidate.json.gz` | the same minimum height graph with small integral heights (`compact.py`; max \|h\| = 786, least difference in (3.2) = 3) |
| `check.json` | `check.py --certificate` on that candidate: 4,317 maximal cliques, all unimodular, = Vol; (3.3) holds with least slack 3; no edge crosses a hyperplane |
| `forty_runs.json` | seeds 1–40 of the same run |

## How it was made

```bash
python3 discovery/R/r_projection.py
P=discovery/R/F.6D.0803.projection.problem.json
python3 src/height_search/default_start.py $P --out start.json
python3 src/height_search/height_search.py --problem $P --anchor start.json --output run \
    --seed 1 --then-repair --auto-regions --stall-region 120 --formal-every 0
python3 src/height_search/compact.py --problem $P --input run/BEST_SCORE0_*.candidate.json.gz --output small.candidate.json.gz
python3 src/height_search/check.py --problem $P --input small.candidate.json.gz --output check.json --certificate qt.json.gz
PYTHONPATH=src/search_on_pairs python3 -m search_on_pairs certify $P small.candidate.json.gz
```

The first line writes `directions.json` and the problem file; the last repeats the checks of `check.py` with
another program.

## The numbers

* Directions: the primitive w ≠ 0 with |a·w| ≤ 1 for every facet normal a, up to sign: 87. Nine pass the test
  of Section 2.2, each with two hyperplanes: e2, e3, e4, e5, e5+e6, e4−e5−e6, e2−e5, e1−e3+e5, e1+e5.
* The certificate uses e5. The unimodular map exchanges the first and fifth coordinates; the image is
  5-dimensional, with 12 facets, 232 lattice points and normalized volume 4,317, subdivided by the hyperplanes
  x4 + x5 = 0 and x2 − x3 + x4 = 0 (rows `[0,0,0,0,1,1]` and `[0,0,1,-1,1,0]`, constant term first, in the
  coordinates of the image). e2, e3 and e4 also give 232 points and two hyperplanes.
* Default starting height: 3,163 nonempty quadratic fibres, 1,561 of them with ties broken by ε; cubic excess 106.
* Algorithm 3.8 with k = 12 (`--escape`, the default) and the options above. Seed 1: excess 0 after 223 moves (73 lowered the excess, 149 kept it, 1 raised it), 9,013 rays, 0.4 s;
  no recentering and no SAT search was needed.
* Seeds 1–40: all reach excess 0, in 96 to 984 moves (median 236), each in at most 2.4 s.
* `start.json.gz` is the starting height of the recorded runs, and from it (`--anchor discovery/R/start.json.gz`)
  the numbers above repeat exactly: seeds 1, 2 and 3 take 223, 123 and 337 moves again. `default_start.py` as it
  is now gives the same minimum height graph, of cubic excess 106, with heights that differ from the recorded
  ones by a few units; from that start seed 1 takes 265 moves.
* The quadratic triangulation of the image: 4,317 unimodular 5-simplices.

## The certificate

`certificates/dim6/projection/shard-0000.jsonl.gz` holds this certificate: `MATRIX` the map above, `SEQUENCE` [1],
and the heights of `F.6D.0803.projection.candidate.json.gz`. `python3 certificates/verify.py --ids F.6D.0803`
replays the projection and checks Proposition 3.6 (4,317 simplices, least slack 3).
