# Quadratic triangulations of smooth reflexive polytopes

Code and certificates for

> D. Corey and S. Payne, *Quadratic triangulations of smooth reflexive polytopes*.

A **quadratic triangulation** of a lattice polytope is a regular, unimodular, flag triangulation of its lattice
points. Every smooth reflexive polytope of dimension at most nine has one (Theorem 1.1). For every polytope not covered
by Haase–Paffenholz–Piechnik–Santos (arXiv:1405.1687), `certificates/` holds a certificate that is checked in exact
arithmetic without repeating any search.

## Layout

```
src/              the algorithms
  structural/       the constructions of Section 2.1 (Julia)
  projection/       projections and their subdivisions, Section 2.2; the direct criterion (Julia)
  height_search/    the default starting height (Lemma 3.7) and the height search, Algorithm 3.8 (C + Python)
  search_on_pairs/  Algorithms 3.9 and 3.11 (Python)
  certificate_verifier/  the verifier of certificates/ (Python)
  QuadraticTriangulations.jl, Discover.jl, Verify.jl, Transportation.jl   the Julia package that ties them together
certificates/     one certificate for every smooth reflexive polytope of dimensions 6–9, in shards; verify.py
discovery/        rerunning the discovery: the pipeline (discover.jl), the terminal searches (rerun_terminals.py), R
transportation/   T(3,4) and T(3,5): Berggren's construction, the searches on all lattice points, run records
docs/             documentation
test/             tests of the verifier and of the Julia package
```

## Verify

```sh
pip install numpy scipy
python3 certificates/verify.py --dims 6 7              # the 18 certificates of dimensions 6 and 7, seconds
python3 certificates/verify.py --ids F.8D.196523       # T(3,5), about four minutes
python3 certificates/verify.py --jobs 16               # all 8,979,631, about 30 core-hours
```

What is checked, and the trust base: `docs/VERIFY.md`. The format of the certificates: `certificates/README.md`.

## Rerun the discovery

```sh
cc -O3 -march=native -std=gnu11 -fPIC -shared -o src/height_search/libqtn.so src/height_search/qtncore.c
pip install numpy scipy highspy python-sat
python3 discovery/rerun_terminals.py --dims 7 --out runs/terminals      # the terminal searches, from the recorded projections
python3 discovery/R/r_projection.py                                    # R: the 87 directions and the projection along e5
```

The whole pipeline, including the search for projections, is the Julia package (`julia --project=. discovery/discover.jl`;
Julia ≥ 1.11 with OSCAR). T(3,4) and T(3,5): `transportation/README.md`. Everything: `docs/DISCOVERY.md`.

## The paper and the code

| paper | code |
|---|---|
| Section 2.1, constructions | `src/structural/`; replayed by `src/certificate_verifier/structural.py` |
| Section 2.2, Theorem 2.1, Proposition 2.2, pushed-forward hyperplanes | `src/projection/`; replayed by `src/certificate_verifier/projection.py` |
| Proposition 3.6 | `src/certificate_verifier/criterion.py`; also `src/projection/Direct.jl`, `src/height_search/check.py` |
| (3.4), Lemma 3.7 | `src/height_search/default_start.py` |
| Algorithm 3.8 and recentering | `src/height_search/height_search.py` (engine `qtncore.c`) |
| Algorithm 3.9, Lemma 3.10, dependences (3.5), Algorithm 3.11 | `src/search_on_pairs/search_on_pairs/{nearby,blocks,gate,pairs}.py` (docs/SEARCH_ON_PAIRS.md) |
| Table 1, Section 4.2: R | `discovery/R/` |
| Section 4.2: T(3,4) | `transportation/berggren.py`, `transportation/t34/` (docs/T34.md) |
| Section 4.4: T(3,5) | `transportation/berggren.py`, `transportation/t35/` (docs/T35.md) |
| Table 2 | `discovery/discover.jl`, `discovery/rerun_terminals.py` (docs/DISCOVERY.md) |

## Data

All certificates of dimensions 6–9 (`certificates/`, about 290 MB, in gzip-compressed shards of 10,000) and the
T(3,5) run records (`transportation/t35/runs`, 30 MB) are committed; the repository is about 335 MB.

## Citing

See `CITATION.cff`. Please also cite Haase–Paffenholz–Piechnik–Santos (arXiv:1405.1687), Øbro (classification),
Paffenholz/polyDB (data) and Berggren (framing triangulations) as appropriate. MIT license (`LICENSE`).
