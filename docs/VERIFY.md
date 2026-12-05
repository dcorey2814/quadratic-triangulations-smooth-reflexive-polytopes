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
| `python3 certificates/verify.py --dims 1 2 3 4 5 6 7` | the 80,892 polytopes of dimensions 1 to 7 | about 20 core-minutes |
| `python3 certificates/verify.py --ids F.8D.196523` | T(3,5): 5,128,095 simplices | about five minutes |
| `python3 certificates/verify.py --dims 8 --sample 1000` | 1,000 random documents of every shard of dimension 8 | about 20 core-minutes |
| `python3 certificates/verify.py --jobs 16` | everything, with 16 processes (the default is one per core) | about 30 core-hours |
| `python3 certificates/verify.py --dims 9 --shard 7/50` | slice 7 of 50 of dimension 9: one task of an array job | |
| `python3 certificates/verify.py --root FOLDER --out FOLDER/verification --dims 7` | documents elsewhere (`FOLDER/dim7/`) | |

Verdicts go to `verification/verdicts-dimN.jsonl` (one line per document; a rerun skips the documents already
there) and a summary to `verification/summary.json`; `--out` names another folder, which documents from another
`--root` need, since a verdict is recorded under the identifier alone.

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

Measured speed: about 2 ms per structural document and 0.1 s per projection document on one core in dimensions 8
and 9; dimension 7 took 13 core-minutes for its 72,256 documents.

The certificates were also replayed in full by the earlier Julia verifier of the package (src/Verify.jl) on
2026-10-15/16 in the format they had then (749,892 and 8,229,721 certificates, no failures).
