# The projection engine (HPPS layer)

`QuadraticTriangulations.HPPS` (`src/projection/`) builds and replays **projection certificates**: a
chain of exact lattice projections along admissible directions (HPPS, arXiv:1405.1687, Theorems 2.8
and 2.10), ending in a low-dimensional *terminal* polytope with an explicit quadratic triangulation
that respects the walls carried down the chain.  This page states what a projection certificate
proves and how each part is checked; the file format is that of `write_certificate` (`src/projection/IO.jl`).

## What is certified

Let `A = P ∩ ℤ^d`.  A quadratic triangulation of `P` is a triangulation of `A` that is regular,
unimodular and flag.  A projection certificate proves that one exists; it stores the chain and
the terminal triangulation, not the lifted triangulation of `P`.

## One projection step

A step deletes one coordinate after a unimodular change of coordinates.  It is *admissible* when
every facet and every carried wall has coefficient in `{-1, 0, 1}` in that coordinate
(`valid_projection_coordinates`); the fiber bounds are then integral affine functions.

* **The projected polytope** `Q` is computed by exact Fourier–Motzkin elimination
  (`project_polytope`): the rows with coefficient 0, and the sum of every `+1` row with every `-1`
  row, with the coordinate deleted.  No vertex enumeration is needed.
* **The carried walls** (`push_forward_walls`) are the hyperplanes of `Q` across which the floor or
  the ceiling of the fiber changes facet, together with the walls carried from earlier steps.
  Candidates come from four families — a wall parallel to the fiber pushed down; two non-parallel
  walls eliminated against each other; a wall eliminated against a floor or ceiling facet it
  crosses; two floors (or two ceilings) sharing a codimension-two face — and are kept when they
  cut the interior of `Q`.  Walls are hyperplanes: their signs are canonicalized, with no
  preferred side.
* **Lattice cells** (`arrangement_integrality`): the facets and walls subdivide `Q`; every vertex of
  that arrangement must be integral.  With no walls the vertices of `Q` are checked directly;
  otherwise every feasible intersection of `dim Q` independent hyperplanes is solved over `QQ`
  (for large arrangements, polymake's chamber decomposition supplies the vertices).  This is the
  integrality hypothesis of HPPS Theorem 2.8 for the pulled-back subdivision.

## Projection chains

A chain `P = P_d → P_{d-1} → ⋯ → P_k = Q` records every source, target, carried wall arrangement
and integrality audit.  The composite integer matrix `M` is stored with an integer right inverse
`R`; `M R = I_k` certifies `M(ℤ^d) = ℤ^k`.  Reversing the chain and applying HPPS Theorem 2.10 at
each step lifts a wall-respecting quadratic triangulation of the terminal to one of `P`.

## The terminal

The verifier recomputes the terminal's complete lattice-point set (Oscar's `lattice_points`, sorted)
and its normalized volume, requires the stored walls to be the carried ones, and then checks the
stored triangulation by the **criterion** of the paper's Proposition 3.6
(`terminal_criterion`, `src/projection/Direct.jl`): the maximal cliques of the stored edge graph are
exactly the stored simplices, each unimodular (determinant ±1 by fraction-free elimination), as
many as the normalized volume; the integer heights lift every simplex to a strict lower facet
(every other point strictly above its affine interpolant); no edge crosses a carried wall.  This
is the default (`terminal_check=:criterion`).  `terminal_check=:oscar` instead rebuilds the regular
subdivision with Oscar's `subdivision_of_points` and checks unimodularity, volume and flagness with
`minimal_nonfaces` (`audit_terminal`, `src/projection/TerminalTriangulations.jl`); `:both` runs both.  The
same criterion checks the direct certificates of `T(3,4)`, `T(3,5)` and `R` on the whole polytope.

Terminals are *found* (not checked) by the deterministic height recipe, Oscar/polymake regular
triangulations, the lazy carrier SAT of De Loera–Ferroni–Morales–Rambau (`docs/SAT.md`), the
diversified metric seed (`MetricSeed.jl`), or, for the hardest states, the qtn height search
(`src/height_search`, through `QTNBridge.jl`).  None of these is trusted: whatever they propose must pass the
check above.

## Failure semantics

Search is not a decision procedure.  An inadmissible coordinate, a failed height search or a
resource cap yields `:inconclusive`, never "no quadratic triangulation exists".

## Source map (`src/projection/`)

| file | contents |
|---|---|
| `Types.jl` | `ProjectionState`, `HPPSCertificate`, `TerminalCertificate`, reports |
| `Polyhedra.jl` | Oscar boundary: facet rows, vertices, lattice points, primitive rows, walls |
| `Projection.jl` | admissibility, Fourier–Motzkin projection, push-forward walls, arrangement integrality, normalization candidates |
| `TerminalTriangulations.jl` | terminal constructions and the Oscar terminal audit |
| `CarrierSAT.jl` | the carrier-SAT terminal search (`docs/SAT.md`) |
| `MetricSeed.jl` | the diversified metric seed |
| `Search.jl` | the deterministic chain search (`prove`) |
| `Certificates.jl` | building and replaying projection certificates (`verify_certificate`) |
| `Direct.jl` | direct certificates, the winner graph, the criterion (`terminal_criterion`, `verify_direct`) |
| `Convert.jl` | converters from the chain-record (`hpps_coordinate_terminal_v1`) and Python-prover chain formats |
| `QTNBridge.jl` | export of hard states to the qtn height search, import of its heights |
| `IO.jl` | the certificate JSON boundary |
| `PolyDB.jl` | polyDB access and streaming |
