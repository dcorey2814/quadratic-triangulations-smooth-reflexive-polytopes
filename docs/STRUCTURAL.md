# Structural certificates (Section 2.1)

The top level of `QuadraticTriangulations` (`src/structural/`) proves existence by *constructions*:
a structural certificate is a proof tree whose nodes are recognized constructions (type A, interval
and Cartesian products, unit chimneys, unimodular-simplex fibers) and whose leaves are lattice intervals and polygons,
smaller smooth reflexive polytopes cited below the dimension cutoff, or projection certificates
(`docs/PROJECTION.md`).  Replay reruns each recognizer on the stored facets and requires it to produce
exactly the stored children (`src/structural/Verification.jl`).  This page
states the mathematical contract of each construction; HPPS is Haase–Paffenholz–Piechnik–Santos, [14] in the
paper.

Throughout, a *quadratic triangulation* means a regular unimodular flag
triangulation of the full lattice-point configuration.  Certificates prove
existence; they do not store the lifted triangulation.

## Type `A`

The certificate stores a unimodular matrix sending every facet normal to
`e_i-e_j` in the `A_d` root lattice, with one coordinate dropped.  Replay
checks the determinant and every transformed normal.  HPPS Theorem 3.3 then
gives the type-`A` lattice dicing.

The exhaustive recognizer does not assume that the distinguished normal basis
is a star.  It indexes every edge-labelled tree on `d+1` nodes up to vertex
relabeling, identifies the path supports, and solves the edge orientations.

## Products

For an interval product the certificate gives opposite normals `a,-a` and a
primitive vector `u` such that `a*u=1` and every other normal annihilates `u`.
Thus the lattice splits as `ker(a) direct_sum Z*u`.  For a Cartesian product,
the support graph partitions the coordinate lattice and every facet normal is
supported in one block.  Ordered staircase triangulations preserve
regularity, unimodularity, and flagness.

## Unit chimneys

A unit-chimney step has exactly one inequality with fiber coefficient `+1`,
one with `-1`, and all others with coefficient zero.  The two constants are
integral.  Fourier--Motzkin elimination replaces the bound pair by its sum,
so every lattice point of the base has a consecutive integral fiber.  HPPS
Theorem 2.8 lifts the certified base triangulation.

The noncoordinate recognizer enumerates the complete finite candidate set
from an independent normal basis: columns of its inverse and differences of
two columns.  At most one such step is used, as the first step,
followed by chimneys along coordinates.

## Unimodular-simplex fibers

In the distinguished smooth coordinates, a rank-`r` fiber is cut by
`-e_1,...,-e_r,(1,...,1)`.  Every other row is supported on the quotient.
The exceptional inequalities sum to the simplex-gap inequality.  Strict
redundancy is proved first by an exact nonnegative Farkas combination of side
normals; Oscar vertex enumeration is a completeness fallback.  Reversing the
`r` unit-chimney eliminations applies HPPS Theorem 2.8.

## Leaves

- An integral interval has its unit path.
- A unimodular triangle is already a flag simplex.
- An integral lattice polygon with at least four boundary lattice points uses
  HPPS Proposition 2.25.
- A node labelled `known_smooth_reflexive_base` invokes the committed theorem
  that the cited smooth-reflexive catalogs through the recorded dimension
  admit quadratic triangulations.

For a dimension-`d` discovery, the recorded dimension is exactly `d-1` and
the node itself must have dimension at most `d-1`.  Consequently the target
dimension is never proved by invoking the result that the computation is
intended to establish.

The polytope T(3,4) = F.6D.2616 has no usable projection (none of its 87 directions satisfying Proposition 2.2 passes the test of
Section 2.2) and is not handled by the constructions: its certificate is a direct one, found by the height search
(`transportation/t34`, `docs/T34.md`).

The final item is deliberately explicit in the JSON certificate.  It is an
external computational-theorem dependency, not a hidden software assumption.

## General fallback

When no construction applies, the node `hpps_dlfmr_fallback` carries a projection certificate
(the `.hpps.json.gz` sidecar), replayed by `HPPS.verify_certificate` (`docs/PROJECTION.md`): every
projection is lattice-surjective, its subdivision Σ′ has only lattice vertices,
and the triangulation of its last polytope passes the checks of Proposition 3.6, including compatibility with the
hyperplanes.  The triangulation of the last polytope may come from any of the methods of `docs/PROJECTION.md`; the
same exact check must pass.

## Where things are (`src/structural/`, `src/`)

| responsibility | source |
|---|---|
| exact facet-row representation and delayed Oscar conversion | `FacetSystems.jl` |
| intervals, polygons and smooth reflexive polytopes of smaller dimension as leaves | `Terminals.jl` |
| complete type-`A` network-matrix recognition | `TypeA.jl` |
| products, chimneys, directions and simplex fibers | `Recognizers.jl` |
| the order of the constructions and the fallback to projection | `Search.jl` |
| independent method-specific replay | `Verification.jl` |
| proof-tree JSON | `IO.jl` |
| verified compressed-archive streaming and resumable runs | `Archive.jl` |
| staged polyDB dimension discovery and global audits | `DimensionDiscovery.jl` |
| the transportation polytopes and `R` as direct certificates | `src/Transportation.jl` |
| `verify(path)`: one entry point for the three certificate kinds | `src/Verify.jl` |
| `discover` / `reproduce` / `finish_qtn`: the uniform pipeline | `src/Discover.jl` |

Recognition and verification are separate: a recognizer supplies a small witness, and verification
reconstructs the reduction from the source facet system and recursively checks every base or
factor.  Catalog knowledge is scoped to a run: `PortfolioOptions()` assumes no smooth-reflexive
catalog, `discovery_options(d)` sets the only allowed cutoff to `d-1`, and `verify` rejects a
certificate that cites the catalog in dimension ≥ `d` (`certificate_respects_cutoff`).
