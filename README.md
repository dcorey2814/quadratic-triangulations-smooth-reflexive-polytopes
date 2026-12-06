# Quadratic triangulations of smooth reflexive polytopes

Code and certificates for

> D. Corey and S. Payne, *Quadratic triangulations of smooth reflexive polytopes*.

A **quadratic triangulation** of a lattice polytope is a regular, unimodular, flag triangulation of its lattice
points. Every smooth reflexive polytope of dimension at most nine has one (Theorem 1.1). For each of the 9,060,505
polytopes, `certificates/` holds a certificate — structural, projection or direct, as in Section 4.6 — that is
checked in exact arithmetic without repeating any search. In
dimensions at most 7 all but 18 polytopes are also covered by Haase–Paffenholz–Piechnik–Santos ([14] in the paper:
Mem. Amer. Math. Soc. 270 (2021), no. 1321; arXiv:1405.1687);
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
python3 certificates/verify.py
```

Python 3.9 or later; every command is run from the root of the repository. The test takes seconds: it checks
dimensions 1 to 5 and makes sure that altered certificates are rejected. The last line checks all 9,060,505
certificates, dimensions 1 to 9, with one process per core (`--jobs N` for another number). It can be stopped with
Ctrl-C and goes on with the same command, and it ends with the numbers of certificates that passed and failed, for
each dimension and in all. Nearly all of the time is that of dimension 9:

| dimensions | certificates | command | time on one core |
|---|---:|---|---|
| 1 to 7 | 80,892 | `python3 certificates/verify.py --dims 1 2 3 4 5 6 7` | about 20 minutes |
| 8 | 749,892 | `python3 certificates/verify.py --dims 8` | about 8 hours (T(3,5) alone, `--ids F.8D.196523`: 5 minutes) |
| 9 | 8,229,721 | `python3 certificates/verify.py --dims 9` | about 200 hours |

These are the times with Python 3.9 on a 2.1 GHz core; Python 3.13 takes half as long. Dimensions 1 to 7 are a
matter of minutes on a laptop, dimension 8 of an hour, and dimension 9 is for a machine with many cores or for a
cluster, where task K of 80 of an array job is the first line below (here K = 1) and the second line, at the end,
counts the verdicts of all tasks:

```sh
python3 certificates/verify.py --dims 9 --shard 1/80
python3 certificates/verify.py --dims 9 --summary
```

The verdicts are written to `verification/` (one line per certificate, 2 GB for all dimensions; not in git).
`--dims 8 9 --sample 25` checks 25 random certificates of every shard file of these two dimensions, 22,501 in all,
in about 40 core-minutes. All 9,060,505 certificates have been checked with the full command, with no failures (`docs/VERIFY.md`, Results).
What is checked, and the trust base: `docs/VERIFY.md`. The format of the certificates: `certificates/README.md`.

## Rerun the discovery

Most certificates are structural and are found in milliseconds. The 866,570 certificates by projection (dimensions
4 to 9) were found in two steps: a sequence of projections to a polytope of small dimension, and a search for a
quadratic triangulation of that last polytope. The second step can be run again by itself, from the projections
that the certificates record, in Python:

```sh
cc -O3 -march=native -std=gnu11 -fPIC -shared -o src/height_search/libqtn.so src/height_search/qtncore.c
pip install numpy scipy highspy python-sat
python3 discovery/rerun_terminals.py --dims 4 5 6 7 --out runs/terminals
python3 discovery/R/r_projection.py
```

The first line builds the engine of the height search (if the compiler does not know `-march=native`, leave it
out). The third runs the searches on the last polytopes of dimensions 4 to 7: 6,765 cases, minutes on a laptop. The
fourth computes the 87 directions of R and its projection along e5 (a few minutes; `discovery/R/README.md`). For
dimensions 8 and 9 the third line is `--dims 8` (61,008 cases, about 10 core-hours) and `--dims 9` (798,797 cases,
about 200 core-hours; `--dims 9 --shard 1/80 --out runs/terminals9/1` is one of 80 parts). A case takes about a
second, except the 32 certificates of dimension 9 whose last polytope has dimension 5 or 6: their searches took from
minutes to days (`discovery/runs/dim9/original_searches.tsv`), and they count as not settled when a search reaches
its limit of 120 seconds (`--ids ID --seconds N` runs single cases with another limit).

Both steps, on every polytope of a dimension, are the Julia package (Julia ≥ 1.11 with OSCAR, and a connection to
polyDB). The runs recorded here were made with Julia 1.12.6, OSCAR 1.8.2 and Polymake.jl 0.13.13.
`Manifest-v1.12.toml` lists every package of that environment with its version, and with Julia 1.12 the first line
below installs exactly these, once (with juliaup: `juliaup add 1.12`, then `juliaup override set 1.12` in this folder).
Another Julia version does not read that file and installs the newest versions that `Project.toml` allows (OSCAR
1.7 to 1.9). Dimensions 1 to 7 on one machine, here with 6 processes (about 54 core-hours, and 420 MB in `runs/`,
which is not in git):

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
sh discovery/discover_dimensions.sh runs/discover 6 1 2 3 4 5 6 7
python3 discovery/collect.py --run runs/discover --dims 1 2 3 4 5 6 7 --out runs/certificates --records runs/records
python3 certificates/verify.py --root runs/certificates --out runs/verification --dims 1 2 3 4 5 6 7
```

Dimensions 8 and 9 are the same commands on a cluster: about 330 core-hours for dimension 8 and about 60,000 for
dimension 9. With `TASK=K` the script runs one of the parts and stops, so that an array job has one task for each
part; here task 1 of 64 of dimension 8 and task 1 of 192 of dimension 9:

```sh
TASK=1 sh discovery/discover_dimensions.sh runs/discover 64 8
TASK=1 sh discovery/discover_dimensions.sh runs/discover 192 9
python3 discovery/collect.py --run runs/discover --dims 8 9 --out runs/certificates --records runs/records
python3 certificates/verify.py --root runs/certificates --out runs/verification --dims 8 9
```

A task that is started again goes on where it stopped. This first pass looks for last polytopes of dimension at
most 3; in the certificates, 16 polytopes of dimension 8 and about 170,000 of dimension 9 have a last polytope of
larger dimension, and they are left to the further passes. Those passes, the cases that are run one by one, the
searches of the hardest cases, and the files and the memory that these dimensions need: `docs/DISCOVERY.md` (§7,
§4).

One polytope: `julia --project=. discovery/discover.jl --polydb F.7D.000057 --output runs/out` (a few seconds of
search once Julia has started; a hard case can take hours, `docs/DISCOVERY.md` §6). The records of runs:
`discovery/runs/dim1` … `dim9`. T(3,4) and T(3,5): `transportation/README.md`. The tests of the Julia package:
`julia --project=. -e 'using Pkg; Pkg.test()'` (`test/README.md`).

## The paper and the code

| paper | code |
|---|---|
| Section 2.1, constructions (structural certificates) | `src/structural/`; replayed by `src/certificate_verifier/structural.py` |
| Section 2.2, Theorem 2.1, Proposition 2.2, pushed-forward hyperplanes | `src/projection/`; replayed by `src/certificate_verifier/projection.py` |
| Proposition 3.6 (direct certificates, and the last polytope of projection certificates) | `src/certificate_verifier/criterion.py`; also `src/projection/Direct.jl`, `src/height_search/check.py` |
| (3.4), Lemma 3.7 | `src/height_search/default_start.py` |
| Algorithm 3.8 and recentering | `src/height_search/height_search.py` (engine `qtncore.c`) |
| Section 3.5, Algorithm 3.9, Lemma 3.10, dependences (3.5), Algorithm 3.11 | `src/search_on_pairs/search_on_pairs/{repair,nearby,blocks,gate,blocksat,pairs}.py` (docs/SEARCH_ON_PAIRS.md) |
| Table 1, Sections 4.1–4.2: R | `discovery/R/` |
| Sections 4.1–4.2: T(3,4) | `transportation/berggren.py`, `transportation/t34/` (docs/T34.md) |
| Section 4.4: T(3,5) | `transportation/berggren.py`, `transportation/t35/` (docs/T35.md) |
| Sections 4.3 and 4.5, Table 2 | `discovery/discover.jl`, `discovery/rerun_terminals.py` (docs/DISCOVERY.md) |

## Data

All certificates of dimensions 1–9 (`certificates/`, about 290 MB, in gzip-compressed shards of 10,000), the records
of runs (`discovery/runs`, 0.6 MB) and the T(3,5) run records (`transportation/t35/runs`, 30 MB) are committed; the
repository is about 340 MB.

## Citing

See `CITATION.cff`. Please also cite Haase–Paffenholz–Piechnik–Santos (arXiv:1405.1687), Øbro (classification),
Paffenholz/polyDB (data) and Berggren (framing triangulations) as appropriate. MIT license (`LICENSE`).
