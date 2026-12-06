# Quadratic triangulations of smooth reflexive polytopes

Code and certificates for

> D. Corey and S. Payne, *Quadratic triangulations of smooth reflexive polytopes*.

A **quadratic triangulation** of a lattice polytope is a regular, unimodular, flag triangulation of its lattice
points. Every smooth reflexive polytope of dimension at most nine has one (Theorem 1.1). For each of the 9,060,505
polytopes, `certificates/` holds a certificate that is checked in exact arithmetic without repeating any search. In
dimensions at most 7 all but 18 polytopes are also covered by Haase–Paffenholz–Piechnik–Santos (arXiv:1405.1687);
the 18 are listed in `certificates/dim6/BEYOND_HPPS.tsv` and `certificates/dim7/BEYOND_HPPS.tsv`.

## Layout

```
src/              the algorithms
  structural/       the constructions of Section 2.1 (Julia)
  projection/       projections and their subdivisions, Section 2.2; the direct criterion (Julia)
  height_search/    the default starting height (Lemma 3.7) and the height search, Algorithm 3.8 (C + Python)
  search_on_pairs/  Algorithms 3.9 and 3.11 (Python)
  certificate_verifier/  the verifier of certificates/ (Python)
  QuadraticTriangulations.jl, Discover.jl, Verify.jl, Transportation.jl   the Julia package that ties them together
certificates/     one certificate for every smooth reflexive polytope of dimensions 1–9, in shards; verify.py
discovery/        rerunning the discovery: the pipeline (discover.jl; whole dimensions: discover_dimensions.sh, then
                  collect.py), the terminal searches (rerun_terminals.py), records of runs (runs/), R
transportation/   T(3,4) and T(3,5): Berggren's construction, the searches on all lattice points, run records
docs/             documentation
test/             tests of the verifier and of the Julia package
```

## Verify

```sh
pip install numpy scipy
python3 test/test_verifier.py
python3 certificates/verify.py --dims 1 2 3 4 5 6 7
python3 certificates/verify.py --ids F.8D.196523
python3 certificates/verify.py --jobs 16
```

Python 3.9 or later. The test takes seconds: it checks dimensions 1 to 5 and makes sure that altered certificates
are rejected. The three calls of the verifier check the 80,892 certificates of dimensions 1–7 (about 20
core-minutes, a few minutes on a laptop), T(3,5) (about five minutes), and all 9,060,505 (about 30 core-hours;
`--jobs` is the number of processes, and `--dims 9 --shard 7/50` is one of 50 parts for a cluster). Every command
is run from the root of the repository.

What is checked, and the trust base: `docs/VERIFY.md`. The format of the certificates: `certificates/README.md`.

## Rerun the discovery

```sh
cc -O3 -march=native -std=gnu11 -fPIC -shared -o src/height_search/libqtn.so src/height_search/qtncore.c
pip install numpy scipy highspy python-sat
python3 discovery/rerun_terminals.py --dims 4 5 6 7 --out runs/terminals
python3 discovery/R/r_projection.py
```

The first line builds the engine of the height search (if the compiler does not know `-march=native`, leave it
out). The third runs the terminal searches of dimensions 4–7 again, from the projections recorded in the
certificates: 6,765 cases, minutes on a laptop. The fourth computes the 87 directions of R and its projection
along e5 (a few minutes; `discovery/R/README.md`).

The whole pipeline, including the search for projections, is the Julia package (Julia ≥ 1.11 with OSCAR, and a
connection to polyDB). The runs recorded here were made with Julia 1.12.6, OSCAR 1.8.2 and Polymake.jl 0.13.13.
`Manifest-v1.12.toml` lists every package of that environment with its version, and with Julia 1.12 the first line
below installs exactly these, once (with juliaup: `juliaup add 1.12`, then `juliaup override set 1.12` in this folder).
Another Julia version does not read that file and installs the newest versions that `Project.toml` allows (OSCAR
1.7 to 1.9). On whole dimensions, here dimensions 1–7 with 6 processes (about 54 core-hours, and 420 MB in
`runs/`, which is not in git):

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
sh discovery/discover_dimensions.sh runs/discover 6 1 2 3 4 5 6 7
python3 discovery/collect.py --run runs/discover --dims 1 2 3 4 5 6 7 --out runs/certificates --records runs/records
python3 certificates/verify.py --root runs/certificates --out runs/verification --dims 1 2 3 4 5 6 7
```

One polytope: `julia --project=. discovery/discover.jl --polydb F.7D.000057 --output runs/out` (a few seconds of
search once Julia has started; a hard case can take hours, `docs/DISCOVERY.md` §6). Dimensions 8 and 9
(about 330 and 60,000 core-hours), the records of runs (`discovery/runs/dim1` … `dim9`) and everything else:
`docs/DISCOVERY.md`. T(3,4) and T(3,5): `transportation/README.md`. The tests of the Julia package:
`julia --project=. -e 'using Pkg; Pkg.test()'` (`test/README.md`).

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

All certificates of dimensions 1–9 (`certificates/`, about 290 MB, in gzip-compressed shards of 10,000), the records
of runs (`discovery/runs`, 0.6 MB) and the T(3,5) run records (`transportation/t35/runs`, 30 MB) are committed; the
repository is about 340 MB.

## Citing

See `CITATION.cff`. Please also cite Haase–Paffenholz–Piechnik–Santos (arXiv:1405.1687), Øbro (classification),
Paffenholz/polyDB (data) and Berggren (framing triangulations) as appropriate. MIT license (`LICENSE`).
