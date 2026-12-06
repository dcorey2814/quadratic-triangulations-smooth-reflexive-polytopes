# The projection engine (Section 2.2)

`QuadraticTriangulations.HPPS` (`src/projection/`) builds and replays **projection certificates**
(Section 2.2 of the paper): a sequence of exact lattice projections along directions satisfying Proposition 2.2,
ending in a low-dimensional polytope with an explicit quadratic triangulation that refines the subdivision Σ′ cut
out by the pushed-forward hyperplanes (Theorem 2.1; Haase–Paffenholz–Piechnik–Santos, HPPS, [14] in the paper,
Theorems 2.8 and 2.10). In the code the last polytope of the sequence is called the *terminal* and the hyperplanes
are called *walls*; this page uses the paper's terms, with the code's names in backticks.  This page states what a projection certificate
proves and how each part is checked; the file format is that of `write_certificate` (`src/projection/IO.jl`).

## What is certified

Let `A = P ∩ ℤ^d`.  A quadratic triangulation of `P` is a triangulation of `A` that is regular,
unimodular and flag.  A projection certificate proves that one exists; it stores the projections and
the triangulation of the last polytope, not the lifted triangulation of `P`.

## One projection step

A step deletes one coordinate after a unimodular change of coordinates.  It satisfies the hypotheses of Proposition 2.2 when
every facet and every hyperplane of the current subdivision has coefficient in `{-1, 0, 1}` in that coordinate
(`valid_projection_coordinates`); the fiber bounds are then integral affine functions.

* **The projected polytope** `Q` is computed by exact Fourier–Motzkin elimination
  (`project_polytope`): the rows with coefficient 0, and the sum of every `+1` row with every `-1`
  row, with the coordinate deleted.  No vertex enumeration is needed.
* **The pushed-forward hyperplanes** (`push_forward_walls`) are the hyperplanes of `Q` across which the floor or
  the ceiling of the fiber changes facet, together with the hyperplanes pushed forward from earlier steps.
  Candidates come from four families — a hyperplane parallel to the fiber pushed down; two non-parallel
  hyperplanes eliminated against each other; a hyperplane eliminated against a floor or ceiling facet it
  crosses; two floors (or two ceilings) sharing a codimension-two face — and are kept when they
  cut the interior of `Q`.  Their signs are canonicalized, with no preferred side.
* **Lattice cells** (`arrangement_integrality`): the facets and hyperplanes cut out the subdivision Σ′ of `Q`;
  every vertex of Σ′ must be a lattice point (the test of Section 2.2).  With no hyperplanes the vertices of `Q` are checked directly;
  otherwise every feasible intersection of `dim Q` independent hyperplanes is solved over `QQ`
  (for large arrangements, polymake's chamber decomposition supplies the vertices).  This is the
  integrality hypothesis of HPPS Theorem 2.8 for the pulled-back subdivision.

## Sequences of projections

A sequence `P = P_d → P_{d-1} → ⋯ → P_k = Q` records every polytope, its hyperplanes and the test of
their vertices.  The composite integer matrix `M` is stored with an integer right inverse
`R`; `M R = I_k` certifies `M(ℤ^d) = ℤ^k`.  Applying Theorem 2.1 (HPPS Theorem 2.10) once per
projection lifts a quadratic triangulation of the last polytope refining Σ′ to one of `P`.

## The last polytope

The verifier recomputes the complete lattice-point set of the last polytope (Oscar's `lattice_points`, sorted)
and its normalized volume, requires the stored hyperplanes to be the pushed-forward ones, and then checks the
stored triangulation by the **criterion** of the paper's Proposition 3.6
(`terminal_criterion`, `src/projection/Direct.jl`): the maximal cliques of the stored edge graph are
exactly the stored simplices, each unimodular (determinant ±1 by fraction-free elimination), as
many as the normalized volume; the integer heights lift every simplex to a strict lower facet
(every other point strictly above its affine interpolant); no edge crosses a hyperplane.  This
is the default (`terminal_check=:criterion`).  `terminal_check=:oscar` instead rebuilds the regular
subdivision with Oscar's `subdivision_of_points` and checks unimodularity, volume and flagness with
`minimal_nonfaces` (`audit_terminal`, `src/projection/TerminalTriangulations.jl`); `:both` runs both.  The
same criterion checks the direct certificates of `T(3,4)` and `T(3,5)` on the whole polytope.

Triangulations of the last polytope are *found* (not checked) by one regular triangulation from OSCAR/polymake,
height functions of the form (3.4) of the paper, among them the default starting height of Lemma 3.7, a Boolean
satisfiability search for a 3-consistent graph realized by a height function, following De Loera, Ferroni, Morales
and Rambau ([7] in the paper; `CarrierSAT.jl`), random heights of the form (3.4) as starting points of that search
(`MetricSeed.jl`), or, for the hardest cases, the height search of Section 3.4 (`src/height_search`, through
`QTNBridge.jl`).  None of these is trusted: whatever they propose must pass the check above.

## Failure semantics

Search is not a decision procedure.  An inadmissible coordinate, a failed height search or a
resource cap yields `:inconclusive`, never "no quadratic triangulation exists".

## Source map (`src/projection/`)

| file | contents |
|---|---|
| `Types.jl` | `ProjectionState`, `HPPSCertificate`, `TerminalCertificate`, reports |
| `Polyhedra.jl` | Oscar boundary: facet rows, vertices, lattice points, primitive rows, hyperplanes |
| `Projection.jl` | the test of Proposition 2.2, Fourier–Motzkin projection, pushed-forward hyperplanes, the lattice test of Σ′, changes of coordinates |
| `TerminalTriangulations.jl` | triangulations of the last polytope and their check by OSCAR |
| `CarrierSAT.jl` | the Boolean satisfiability search on the last polytope |
| `MetricSeed.jl` | random heights of the form (3.4) as starting points of that search (stage 3 of docs/DISCOVERY.md) |
| `Search.jl` | the deterministic search for a sequence of projections (`prove`) |
| `Certificates.jl` | building and replaying projection certificates (`verify_certificate`) |
| `Direct.jl` | direct certificates, the minimum height graph, the criterion (`terminal_criterion`, `verify_direct`) |
| `Convert.jl` | converters from other record formats (`hpps_coordinate_terminal_v1` of `src/height_search`, and one more) into projection certificates |
| `QTNBridge.jl` | export of hard cases to the height search (problem files `*.qtn_problem.json`), import of its heights |
| `IO.jl` | the certificate JSON boundary |
| `PolyDB.jl` | polyDB access and streaming |
