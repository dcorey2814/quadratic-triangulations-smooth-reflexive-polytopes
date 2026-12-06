# Certificates: one document for every smooth reflexive polytope of dimensions 1–9

One JSON document per polytope, 9,060,505 in all, keyed by the identifier in the classification
(`Polytopes.Lattice.SmoothReflexive` in polyDB). Each document gives the facets of the polytope and a certificate
that it has a quadratic triangulation: a *structural* proof tree (Section 2.1 of the paper), a sequence of
*projections* with the heights of a quadratic triangulation of the last polytope (Section 2.2), or the heights of a
quadratic triangulation of the polytope itself (*exceptional*: T(3,4) and T(3,5)). The documents are the proposed
polyDB collection (`collection/`).

In dimensions at most 7 all but 18 polytopes are covered by the theorem of Haase–Paffenholz–Piechnik–Santos
(arXiv:1405.1687). Their documents are here all the same, found by the pipeline of this repository (`discovery/`),
so that the collection is complete and the certificates of each dimension rest only on those of smaller dimensions.
The 18 others are listed in `dim6/BEYOND_HPPS.tsv` (R and T(3,4)) and `dim7/BEYOND_HPPS.tsv` (16 polytopes).

## Layout

```
README.md                              this file
verify.py                              the verifier (src/certificate_verifier)
collection/info.json, schema.json      the polyDB collection info document and the JSON Schema of a document
dimN/structural/shard-NNNN.jsonl.gz    one document per line, 10,000 per shard, sorted by identifier
dimN/projection/shard-NNNN.jsonl.gz
dimN/exceptional/shard-NNNN.jsonl.gz
dimN/INDEX.tsv.gz                      identifier -> shard and line
dimN/SUMMARY.json, dimN/SHA256SUMS     counts by type and construction; checksums of the shards
dim6/BEYOND_HPPS.tsv, dim7/BEYOND_HPPS.tsv   the polytopes outside the theorem of Haase–Paffenholz–Piechnik–Santos:
                                       identifier, type, reason and, where there is one, a description
```

| dimension | documents | structural | projection | exceptional | gzipped |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | — | — | < 0.1 MB |
| 2 | 5 | 5 | — | — | < 0.1 MB |
| 3 | 18 | 18 | — | — | < 0.1 MB |
| 4 | 124 | 122 | 2 | — | < 0.1 MB |
| 5 | 866 | 811 | 55 | — | < 0.1 MB |
| 6 | 7,622 | 7,006 | 615 (one is R) | 1 (T(3,4)) | 0.2 MB |
| 7 | 72,256 | 66,163 | 6,093 | — | 2.1 MB |
| 8 | 749,892 | 688,883 | 61,008 | 1 (T(3,5)) | 24 MB |
| 9 | 8,229,721 | 7,430,924 | 798,797 | — | 233 MB |

Outside the theorem of Haase–Paffenholz–Piechnik–Santos are, in dimension 6, R (a projection certificate) and T(3,4)
(exceptional), and in dimension 7 eleven polytopes with projection certificates and five with structural ones (products
with a segment and unit chimneys over R and T(3,4)); these 18 documents are older than the others of their dimensions
and are the ones the paper describes.

## Verifying

```bash
pip install numpy scipy
python3 certificates/verify.py
python3 certificates/verify.py --dims 1 2 3 4 5 6 7
python3 certificates/verify.py --ids F.8D.196523
python3 certificates/verify.py --dims 8 9 --sample 25
python3 certificates/verify.py --dims 9 --shard 7/80
python3 certificates/verify.py --dims 9 --summary
```

In this order: everything (about 210 core-hours with Python 3.9, half of that with Python 3.13; nearly all of it is
dimension 9, and dimension 8 takes 8 core-hours); the 80,892 documents of dimensions 1 to 7 (about 20 core-minutes);
T(3,5) (about five minutes); 25 random documents of every shard file of dimensions 8 and 9; one of 80 parts of
dimension 9, for an array job on a cluster; and the count of the verdicts of all parts.

The verifier first compares every shard with `SHA256SUMS`, then checks every selected document in exact integer
and rational arithmetic and writes one verdict per document to `verification/verdicts-dimN.jsonl`. A run that was
stopped goes on with the same command, and the summary at the end (also `verification/summary.json`) counts every
document selected, whenever it was checked. What it checks is described in `docs/VERIFY.md`; in short:

* **structural**: every step of the tree is replayed from the facets: the hypotheses of the construction are
  checked on the node (one facet with +1 and one with −1 for a chimney, unimodular matrices, roots of type A, and so
  on) and the children are computed from it; the leaves are type A polytopes, lattice polygons with at least four
  boundary points, lattice intervals, and smooth reflexive polytopes of smaller dimension;
* **projection**: every projection is replayed from the facets, with the hypothesis of Proposition 2.2 for every
  facet and hyperplane, the facets of the image, the pushed-forward hyperplanes, and the lattice vertices of every
  intermediate subdivision; then Proposition 3.6 for the heights on the lattice points of the last polytope, with
  no edge crossing a hyperplane;
* **exceptional**: Proposition 3.6 for the heights on the lattice points of the polytope.

`test/test_verifier.py` runs the verifier on dimensions 1 to 5, on the 18 documents of `BEYOND_HPPS.tsv` and on altered
documents, which must fail.

## The document

Conventions:

- A row `(b, a₁,…,a_d)` means `b + a·x ≥ 0`.
- Points are written `(1, x)`.
- Coordinates and positions are one-based.
- "Lexicographic order" sorts points by x₁, then x₂, and so on.

| field | content |
|---|---|
| `_id`, `DIM` | identifier in `Polytopes.Lattice.SmoothReflexive`; dimension |
| `FACETS` | facet inequalities in polyDB's presentation, the coordinates x of everything below |
| `QT_TYPE`, `QT_REASON` | `structural` / `projection` / `exceptional`; the phrase (segment, polygon, type A, product, product with a segment, unit chimney, simplex fiber, projection to dimension k, direct certificate) |
| `STRUCTURAL` | the steps of the proof tree in preorder (below) |
| `PROJECTION` | `MATRIX` (U, only when not the identity), `SEQUENCE`, `HEIGHTS`, `N_LATTICE_POINTS`, `NORMALIZED_VOLUME` |
| `DIRECT` | `NAME`, `HEIGHTS`, `N_LATTICE_POINTS`, `NORMALIZED_VOLUME` |

## Recomputing everything else

**Structural.** Step 0 applies to P, given by `FACETS`. Each step's method fixes how many children it
has: one for a chimney, a product with a segment or a simplex fiber; one per block for a product;
none for a leaf. Children follow in preorder. Each child is a polytope computed from its parent as
follows.

At every node, an inequality system is taken up to scaling: normals primitive, the strongest constant
kept for each normal. Redundant rows are allowed.

- `unit_chimney`, `COORDINATE` c: exactly one facet has coefficient +1 in x_c and exactly one has −1,
  both with integral constants. The child has the facets not involving x_c, plus the sum of those
  two, with x_c deleted. This is Fourier–Motzkin elimination, and P is a unit chimney over the child
  (HPPS Theorem 2.8).
- `unit_chimney_direction`, `MATRIX` M: change coordinates by y = M x (a normal a becomes a·M⁻¹), then
  `unit_chimney` in y₁.
- `interval_product`, `MATRIX` M: in y = M x exactly two facets involve y₁. They are opposite, with
  constants 1 and y₁-coefficients ±1. P ≅ Q × [−1, 1], where the child Q has the other facets with y₁
  deleted.
- `cartesian_product`, `COORDINATE_BLOCKS`: every facet involves exactly one block. Factor k has the
  facets involving block k, restricted to its coordinates, kept in order.
- `simplex_fiber`, `FIBER_COORDINATES` F: for each c in F exactly two facets involve x_c, namely x_c ≤ b_c
  and one exceptional facet, the same for all of F, with coefficient +1 on F. P is an iterated unit chimney;
  the child has the facets not involving F, restricted to the other coordinates. This is the image of P,
  because the inequality left by eliminating F is strictly positive on it.
- `type_a`, `MAP` M (a leaf): M is unimodular, and for every normal a of the node, the vector
  (M a, −Σ M a) has one entry +1, one −1 and zeros elsewhere: a root of A_d. The quadratic
  triangulation is cut out by the type-A hyperplanes (HPPS Theorem 3.3).
- `known_smooth_reflexive_base` (a smooth reflexive polytope of smaller dimension, all constants 1),
  `quadratic_polygon` (HPPS Proposition 2.25), `integral_interval`: leaves. In dimensions 1 and 2 the polytope is
  itself such a leaf (`QT_REASON` segment, polygon).

**Projection.** Start from y = U x (U = `MATRIX`, or the identity), so the facets become a ↦ a·U⁻¹.
Delete the coordinates of `SEQUENCE` one at a time, each numbered in the current coordinates. At each
deletion of y_k:

- **The image.** Every facet's coefficient of y_k is 0 or ±1. The image's facets are the
  facet-defining rows among the rows without y_k and the sums of a +1 row with a −1 row, each with y_k
  deleted.
- **The pushed-forward hyperplanes** come from four families of candidates, keeping the candidates
  that cut the image's interior:
  - (a) a carried hyperplane not involving y_k, with y_k deleted;
  - (b) two carried hyperplanes involving y_k, eliminated against each other, when the second cuts
    both halves of P made by the first;
  - (c) a carried hyperplane eliminated against a facet involving y_k on which it separates vertices;
  - (d) two facets involving y_k that share a codimension-two face, eliminated against each other.

  "Eliminate" adds the two rows or subtracts them, whichever cancels y_k. This is HPPS's push-forward,
  as implemented in `src/projection/Projection.jl` (`push_forward_walls`) and `src/certificate_verifier/projection.py`; the starting
  polytope carries no hyperplanes.

At the end, the smallest projection T has exactly `N_LATTICE_POINTS` lattice points. `HEIGHTS[i]` is
the height of the i-th of them in lexicographic order. The lower faces of the lifted points form a
unimodular flag triangulation of T with `NORMALIZED_VOLUME` simplices that refines the hyperplanes.
HPPS Theorems 2.8 and 2.10 lift it to a quadratic triangulation of P.

**Exceptional.** `HEIGHTS[i]` is the height of the i-th lattice point of P (`FACETS`) in
lexicographic order. The regular subdivision these heights induce is a quadratic triangulation of P.


## Provenance

The documents of dimensions 8 and 9 and the 18 documents of `BEYOND_HPPS.tsv` were made on 2026-11-30 from a larger
version (with intermediate polytopes, hyperplanes, lattice points and provenance in every document) by a conversion
that is not part of this repository; each of the 18, every exceptional document and samples of the others were then
reconstructed and compared with it. On
2026-12-01 the document of R (F.6D.0803) was replaced by its projection certificate (`discovery/R/`) and the heights
of T(3,5) by those of the certificate of 2026-11-22 (`transportation/t35/runs/2026-11-22_berggren_alternation/`,
reordered to the lattice points of polyDB's presentation).

The documents of dimensions 1 to 5, and those of dimensions 6 and 7 not listed in `BEYOND_HPPS.tsv`, were made on
2026-12-04 by `discovery/collect.py` from a run of the pipeline on the whole dimensions
(`discovery/discover_dimensions.sh`; the records of the run are in `discovery/runs/`). Their identifiers and facets
are polyDB's; they were compared with Paffenholz's lists of smooth reflexive polytopes
(https://polymake.org/polytopes/paffenholz/www/fano.html) by `discovery/paffenholz.py compare`: every polytope of
the lists of dimensions 3 to 7 has a document with the same facet rows, and there is no other document. Dimensions 1
and 2 are not in those lists; polyDB has them as `F.1D.0` and `F.2D.0`, …, `F.2D.4`.
