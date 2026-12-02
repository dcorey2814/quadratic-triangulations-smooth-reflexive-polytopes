# Provenance

## The code

| in this repository | what it is |
|---|---|
| `src/projection/`, `src/structural/` | the Julia projection engine and the structural constructions, two earlier packages of the authors merged in 2026 into the package `QuadraticTriangulations` (`src/QuadraticTriangulations.jl`) |
| `src/Discover.jl`, `src/Verify.jl`, `src/Transportation.jl` | the discovery pipeline, the replay of certificate files written by it, the transportation polytopes |
| `src/height_search/` | the height search (Algorithm 3.8): the C engine `qtncore.c` with its Python wrapper `qtn.py`, the workers `height_search.py` and `search.py`, the node driver `run_node.py`, `default_start.py` (Lemma 3.7), `compact.py`, `check.py` |
| `src/search_on_pairs/` | the search on pairs (Algorithms 3.9 and 3.11, Lemma 3.10, dependences (3.5)), November 2026 |
| `src/certificate_verifier/` | the verifier of `certificates/`, December 2026 |
| `discovery/` | the command line of the pipeline, the rerun of the terminal searches, R by projection |
| `transportation/` | Berggren's construction for T(3,n); T(3,4) and T(3,5) |

## Earlier names

Some files written before December 2026 use earlier names for the same programs and data:

| earlier name | name here |
|---|---|
| `src/qtn`, `src/qtn2`, `src/height_space_search`, `height_space_search.py` | `src/height_search`, `height_search.py`; the engine is still called `qtn` (`libqtn.so`), and its terminals are labelled `qtn_height_search` |
| `src/pair_search`, `src/qtflag2` (package `pair_search`; modules `flagbox`, `pairsearch`) | `src/search_on_pairs` (package `search_on_pairs`; modules `nearby`, `pairs`) |
| `src/hpps`, `src/portfolio`, `src/special` | `src/projection`, `src/structural`, `src/Transportation.jl` |
| `src/t43`, `T43Discovery`, `data/dim6/t43`, `framing_seed88.rediscovered.json` | removed; `transportation/t34`, and `transportation/berggren.py` regenerates that graph exactly |
| `src/t53`, `test/t35_methods`, `data/dim8/t53`, `framing.py` | `transportation/t35`, `transportation/t35/runs`, `transportation/berggren.py` |
| T(4,3), T(5,3) | T(3,4), T(3,5) |
| `polydb_submission_minimal_data` | `certificates` |

The candidate and graph files of `src/search_on_pairs` keep the schema strings `qtflag.candidate.v1` and
`qtflag.graph.v1` of its first version, so that recorded files stay readable.

## Not included

* The certificates in the format of the Julia package (ledgers and containers, 7.8 GB for dimensions 8 and 9),
  from which `certificates/` was made; the Julia verifier `src/scripts/verify.jl` that replayed them in full in
  October 2026; the search records of dimensions 8 and 9.
* The September 2026 search for T(3,5) (`qtflag`), and the Boolean (SAT) search that first found a quadratic
  triangulation of T(3,4).
* The comparisons of methods of November 2026, which chose among certificates found by several methods.
* Cluster job scripts.
