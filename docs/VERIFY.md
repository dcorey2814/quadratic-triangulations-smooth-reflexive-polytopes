# Verifying the certificates

`certificates/verify.py` checks every certificate in `certificates/` without repeating any search: it reads the
facets of each polytope and its certificate, recomputes everything else in exact integer and rational arithmetic, and
checks the hypotheses of the theorems that turn the certificate into a quadratic triangulation. It is written in
Python (`src/certificate_verifier/`, about 900 lines) and needs NumPy, and SciPy for one linear programme whose
answer is then checked exactly.

```bash
pip install numpy scipy
```

Python 3.9 or later; every command is run from the root of the repository.

| command | what it checks | time |
|---|---|---|
| `python3 test/test_verifier.py` | every document of dimensions 1 to 5 and the 18 of `BEYOND_HPPS.tsv`; altered documents, which must fail | seconds |
| `python3 certificates/verify.py` | everything: the 9,060,505 polytopes of dimensions 1 to 9 | about 210 core-hours |
| `python3 certificates/verify.py --dims 1 2 3 4 5 6 7` | the 80,892 polytopes of dimensions 1 to 7 | about 20 core-minutes |
| `python3 certificates/verify.py --dims 8` | the 749,892 polytopes of dimension 8 | about 8 core-hours |
| `python3 certificates/verify.py --dims 9` | the 8,229,721 polytopes of dimension 9 | about 200 core-hours |
| `python3 certificates/verify.py --ids F.8D.196523` | T(3,5): 5,128,095 simplices | about five minutes |
| `python3 certificates/verify.py --dims 8 9 --sample 25` | 25 random documents of every shard file of dimensions 8 and 9 (22,501 documents) | about 40 core-minutes |
| `python3 certificates/verify.py --dims 9 --shard 7/80` | part 7 of 80 of dimension 9: one task of an array job | 1 to 4 core-hours |
| `python3 certificates/verify.py --dims 9 --summary` | nothing: counts the verdicts that are there | a minute |
| `python3 certificates/verify.py --root FOLDER --out FOLDER/verification --dims 7` | documents elsewhere (`FOLDER/dim7/`) | |

The times are those of Python 3.9 on one 2.1 GHz core; Python 3.13 takes half as long (nearly all of the time is
exact rational arithmetic in the replay of the projections). By default there is one process per core; `--jobs N`
sets the number.

**Verdicts.** One line per document goes to `verification/verdicts-dimN.jsonl` (about 200 bytes a line, 2 GB for all
dimensions; `--out` names another folder). A document that has a verdict there is not checked again, so a run that
was stopped with Ctrl-C goes on with the same command. The run ends with one line for each dimension and one for
the whole selection (`documents`, `passed`, `failed`), which count every document selected, whether it was checked
in this run (`checked_now`) or in an earlier one (`checked_before`); the same goes to `verification/summary.json`.
The exit status is 0 only when every document selected has passed.

**On a cluster.** `--shard K/N` takes every N-th shard file, beginning with the K-th. Dimension 9 has 744 shard
files of structural documents and 80 of projection documents, so with N = 80 every part has one of the 80 files
that take the time. A run with `--shard K/N` writes to its own files (`verdicts-dim9.slice-K-of-N.jsonl`,
`summary.slice-K-of-N.json`), so the tasks can share the folder. When all are done, `--dims 9 --summary` counts the
verdicts of all parts against the documents: it prints the same lines, with the number of documents that have no
verdict, and its exit status is 0 only when every document has a verdict and has passed (1: a document failed;
3: documents without a verdict).

**Documents from another folder** (`--root`) need their own `--out`, since a verdict is recorded under the
identifier alone.

## What is proved

For a smooth reflexive polytope P of dimension d the statement is: *P has a quadratic triangulation, assuming that
every smooth reflexive polytope of dimension less than d has one.* The assumption enters only at the leaves
`known_smooth_reflexive_base` of structural certificates, which must be polytopes of smaller dimension with all
constants 1 obtained from P through steps that preserve smoothness. `certificates/` holds a document for every
smooth reflexive polytope of dimensions 1 to 9, so the induction starts with the segment and uses, besides the
theorems named below, nothing that is not checked here. (Dimensions at most 5 and all polytopes of dimensions 6 and 7
but the 18 of `certificates/dim6/BEYOND_HPPS.tsv` and `certificates/dim7/BEYOND_HPPS.tsv` are also covered by
Haase–Paffenholz–Piechnik–Santos.)

## What is checked

**Every document.** The shards match `SHA256SUMS`; `FACETS` has `DIM` + 1 entries per row.

**Structural** (`structural.py`). The steps are replayed in preorder from `FACETS`. At every node the system is
normalized (primitive normals, the strongest constant for each normal). For each method the hypotheses of its
theorem are checked on the node and the children are computed:

| method | checked | theorem |
|---|---|---|
| `unit_chimney` c | exactly two facets involve x_c, with coefficients +1 and −1 and integral constants; child: Fourier–Motzkin elimination of x_c | HPPS 2.8 |
| `unit_chimney_direction` M | M unimodular; then `unit_chimney` in y_1, y = M x | HPPS 2.8 |
| `interval_product` M | M unimodular; in y = M x exactly two facets involve y_1, with opposite normals, coefficients ±1 in y_1 and constants 1 | HPPS 2.11 |
| `cartesian_product` blocks | the blocks partition the coordinates; every facet involves exactly one block | HPPS 2.11 |
| `simplex_fiber` F | 2 ≤ \|F\| ≤ d − 1; for c in F exactly two facets involve x_c: x_c ≤ b_c and one exceptional facet, the same for all of F, with coefficient +1 on F; integral constants; the inequality left after eliminating F (an iterated unit chimney) is strictly positive on the base, by an exact dual certificate or the base's vertices | HPPS 2.8 |
| `type_a` M | integral constants, M unimodular, (M a, −Σ M a) a root of A_d for every facet normal a | HPPS 3.3 |
| `known_smooth_reflexive_base` | dimension less than d, all constants 1, every node above it smooth reflexive in the same sense | induction |
| `quadratic_polygon` | dimension 2, lattice vertices, a unimodular triangle or at least four boundary lattice points | HPPS 2.25 |
| `integral_interval` | dimension 1, integral endpoints | |

**Projection** (`projection.py`). From y = U x (U = `MATRIX`, unimodular) the coordinates of `SEQUENCE` are deleted
one at a time. Before each deletion of y_k: every facet and every hyperplane of the current subdivision has
coefficient 0 or ±1 in y_k (Proposition 2.2, so every maximal cell has the form (2.1)); every vertex of the
polytope (first step) or of every cell of the subdivision (later steps) is a lattice point. Then the facets of the
image are computed (Fourier–Motzkin candidates that are facet-defining) and the pushed-forward hyperplanes (the four
families of HPPS's push-forward). The last polytope T must carry a quadratic triangulation refining its
hyperplanes; by Theorem 2.1, applied once per deletion, P then has one.

**Proposition 3.6** (`criterion.py`), for the heights of a projection certificate on the lattice points of T and
for an exceptional certificate on those of P. The lattice points are enumerated in lexicographic order and must
number `N_LATTICE_POINTS`; the normalized volume is computed exactly (pulling triangulation of the vertices,
integer determinants) and must equal `NORMALIZED_VOLUME`. Then:

1. in every quadratic fibre the monomial of least height is unique, and the square over 2a wins; this defines the
   minimum height graph G_h;
2. no edge of G_h crosses a hyperplane;
3. every maximal clique of G_h (Bron–Kerbosch) has d + 1 vertices and spans a unimodular simplex (an integer
   inverse exists);
4. (3.3): h(a) − ℓ_σ,h(a) ≥ 1 for every maximal clique σ and every lattice point a not in σ;
5. the number of maximal cliques equals the normalized volume.

NumPy 64-bit integers are used only where a bound computed beforehand rules out overflow; otherwise Python integers.

## Trust base

The identifiers are bound to polytopes by `FACETS`, which are polyDB's facets; that each root is a smooth reflexive
polytope of the classification is taken from polyDB. (For dimensions 3 to 7, `discovery/paffenholz.py compare`
checks that the documents have the identifiers and facet rows of Paffenholz's lists, and that none is missing.) The push-forward of hyperplanes implements HPPS's construction
as in `src/projection/Projection.jl`. Nothing else is assumed: no search, solver output or floating-point result is
trusted without an exact check.

## Results

| run | documents | failures |
|---|---:|---:|
| all of dimensions 1 to 7 (2026-12-04) | 80,892 | 0 |
| the 18 documents of `BEYOND_HPPS.tsv` (2026-12-01) | 18 | 0 |
| T(3,5) (2026-12-01) | 1 | 0 |
| every document of six shards: dimension 8 structural 0 and 40, projection 0 and 6; dimension 9 structural 0, projection 0 (2026-12-01) | 51,008 | 0 |
| 300 random documents of each of those shards (an earlier run) | 1,800 | 0 |
| 100 random documents of every shard file of dimension 8, with T(3,5) (2026-12-05) | 7,601 | 0 |
| 25 random documents of every shard file of dimension 9 (2026-12-05) | 20,600 | 0 |
| the 34 documents of dimensions 8 and 9 with a last polytope of dimension 5 or 6 (2026-12-05) | 34 | 0 |

No run of this verifier over all documents of dimensions 8 and 9 is recorded here yet.

Measured speed on one 2.1 GHz core with Python 3.9 (2026-12-05): about 1 ms per structural document; per projection
document 0.46 s on average in dimension 8 and 0.9 s in dimension 9, where it grows along the shard files from 0.3 s
(`shard-0000`) to 1.4 s (`shard-0079`); dimension 7 took 13 core-minutes for its 72,256 documents. Python 3.13 takes
half the time per projection document. The largest documents are small next to T(3,5): the 34 with a last polytope
of dimension 5 or 6 (at most 1,382 lattice points and 119,345 simplices) take 54 seconds together.

The certificates were also replayed in full by the earlier Julia verifier of the package (src/Verify.jl) on
2026-10-15/16 in the format they had then (749,892 and 8,229,721 certificates, no failures).
