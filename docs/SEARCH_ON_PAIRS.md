# The search on pairs (paper, Sections 3.5–3.6)

When the height search (Algorithm 3.8) stalls at positive cubic excess, the search on pairs works with a pair
(G_h, G′): G_h the minimum height graph of the current height h, and G′ an *auxiliary graph* — a 3-consistent graph
compatible with the subdivision Σ, not necessarily a minimum height graph. It seeks to decrease
(e(G_h), δ(G′, G_h)) in the lexicographic order, where δ counts the disagreement fibres
Dis(G′, G_h) = {b : q_G′(b) ≠ q_b}. The implementation is the Python package `src/search_on_pairs`
(NumPy, SciPy, HiGHS through highspy, python-sat with CaDiCaL).

## Paper and code

| paper | `src/search_on_pairs/search_on_pairs/` | command |
|---|---|---|
| a first auxiliary graph | `repair.flag_find`: SAT over the quadratic fibres of the duplicated cubic monomials and their neighbours, from G_h | `auxiliary` |
| Algorithm 3.9 (nearby auxiliary graph), N1 domains, N2 SAT with δ(G, G_h) < δ(G′, G_h), N3 repeat | `nearby.nearby_search`; the final 3-consistency and compatibility check is made before returning | `nearby` |
| B(G′, G_h) and its components; Lemma 3.10 | `blocks.coupling_blocks`, `blocks.splice` | `blocks`, `splice` |
| realizability of a graph: a height satisfying (3.2), or a dependence (3.5) checked exactly | `gate.gate` (LP with cutting planes, then exact replay or an exact Farkas certificate) | `gate` |
| recentering (Section 3.4) | `recentre.centre`, `recentre.centre_graph` | `recentre` |
| the further SAT search for changes in a few quadratic fibres (Section 4.4) | `blocksat.block_sat` (domains from the duplicated cubic fibres; fibres named by earlier dependences released) | `blocksat` |
| Algorithm 3.11 (search on pairs), P1–P4 | `pairs.search_on_pairs` (internal steps Q1–Q6, mapped to P1–P4 in its docstring); P3, the height search, is run by the caller | `pairs` |
| the checks of Proposition 3.6 | `certify.certify` | `certify` |

`src/height_search/height_search.py` runs Algorithm 3.8 and, at a stall, recentering and then (at excess
≤ `--sat-max-excess`) `search_on_pairs.pairs.search_on_pairs` (imported from `src/search_on_pairs`), and returns to
rays with the height it gives (`--no-escalation`: rays only) — Algorithm 3.11 with the height search as step P3. `transportation/t35/repro_run.py` does the same for
T(3,5) with several workers.

## Use

```bash
pip install numpy scipy highspy python-sat
export PYTHONPATH=src/search_on_pairs
python3 -m search_on_pairs pairs     PROBLEM.json START.json --out DIR --seconds 600
python3 -m search_on_pairs nearby    PROBLEM.json F.json START.json --out F2.json
python3 -m search_on_pairs auxiliary PROBLEM.json START.json --out F.json
python3 -m search_on_pairs certify   PROBLEM.json CANDIDATE.json --out CERT.json.gz
```

`pairs` is Algorithm 3.11, `nearby` Algorithm 3.9, `auxiliary` computes a first auxiliary graph, and `certify`
checks Proposition 3.6.

`PROBLEM.json` is a problem file of `src/height_search` (points, facets, hyperplanes `walls`, and preferably
`normalized_volume`); `START.json` holds integer heights below 2^61 (`regular_height_vector`), for example the
default starting height (`src/height_search/default_start.py`). `pairs` writes
`STEPnnn_SCOREeeee.candidate.json.gz` for every accepted graph, `SUMMARY.json`, and `CERTIFICATE.json.gz` when the
checks of Proposition 3.6 succeed. With `QT_DETERMINISTIC=1` every SAT time limit of s seconds becomes
s × `QT_CONFLICTS_PER_SECOND` (200) conflicts, so that two runs make the same proposals.

## Limits

* An auxiliary graph is built from G_h only at excess ≤ `--aux-max-excess` (80).
* SAT instances releasing more than `--max-released` fibres (4,000) are skipped; unions of components are capped at
  `--union-cap` (64) per pass.
* `pairs` recenters the height after every accepted step; `--no-recentre` leaves this out.
* `certify` needs heights below 2^60 (use `src/height_search/compact.py` first). When the problem file has no
  `normalized_volume`, it computes Vol(P) from a Delaunay triangulation of the vertices with exact determinants,
  cross-checked against qhull's volume.

## Where it was used

No certificate in `certificates/` rests on it except that of T(3,5). For T(3,5) it was used in the hand-chained run of
2026-11-20/22 (two passes of Algorithm 3.11 and the final further SAT search) and, for the final SAT search, in the
run of seed 2 with k = 120 (docs/T35.md).
