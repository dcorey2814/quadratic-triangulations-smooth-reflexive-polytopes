# Using the package

The repository root is the Julia package `QuadraticTriangulations` (`Project.toml`, module
`src/QuadraticTriangulations.jl`).  Two layers: the projection engine `QuadraticTriangulations.HPPS`
(`src/projection/`, `docs/PROJECTION.md`) and the portfolio of structural constructions at the top level
(`src/structural/`, `docs/STRUCTURAL.md`).  The package is used to *find* certificates (`discovery/discover.jl`,
`docs/DISCOVERY.md`); the certificates in `certificates/` are checked by the Python verifier
(`certificates/verify.py`, `docs/VERIFY.md`).  This page is the programmatic interface.

## Installation

From the root of the repository:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
```

Julia ≥ 1.11 (tested 1.12.6), Oscar 1.7 to 1.9, Polymake.jl 0.13.  `Manifest-v1.12.toml` holds the versions of
all packages in the environment of the recorded runs (Oscar 1.8.2, Polymake.jl 0.13.13): Julia 1.12 reads it, so
the first line installs exactly these; another Julia version resolves anew within the bounds of `Project.toml`.
The tests also pass with Oscar 1.9.0.  PicoSAT is bundled; CryptoMiniSat is optional
(`QTRI_SAT_SOLVER=cryptominisat`).  Set `JULIA_NUM_THREADS` for the direct criterion.

## Verify a certificate

```julia
using QuadraticTriangulations
const QT = QuadraticTriangulations.HPPS

# a certificate file written by discover (any kind); the name is qualified because Oscar, from version 1.9 on,
# exports a `verify` of its own, and the two clash in a session that has `using Oscar` as well
report = QuadraticTriangulations.verify("certificate.hpps.json.gz")
report.passed, report.kind, report.message, report.detail

# a direct certificate from points, heights and (optionally) edges or simplices
t34 = t34_direct_certificate("transportation/t34/height_search_qt.json", polydb_facets)   # T(3,4)
QT.verify_direct(t34)                                # Proposition 3.6, exact arithmetic
QT.terminal_criterion(points, heights; expected_volume=Vol)   # height-only: the winner graph is derived
```

`QT.verify_certificate(P, cert; terminal_check=:criterion|:oscar|:both)` replays a projection
certificate; the default checks the terminal with the criterion, `:oscar` with
`subdivision_of_points` + `minimal_nonfaces`, `:both` with both.

## One polytope (structural portfolio)

```julia
using QuadraticTriangulations

facets = [[1, 1,0,0],[1,-1,0,0],[1,0, 1,0],[1,0,-1,0],[1,0,0, 1],[1,0,0,-1]]   # b + a·x ≥ 0
result = prove(facets; identifier="three-cube")                # :proved_yes
verify_certificate(result.certificate)                         # independent replay
write_certificate("three-cube.proof.json", result.certificate)
```

An Oscar polytope may be passed instead; the package then decides whether the
input is a smooth reflexive polytope in distance-one form.

## The engine directly

```julia
using Oscar
import QuadraticTriangulations
using QuadraticTriangulations.HPPS      # prove, verify_certificate(P, cert), carrier_sat_triangulation, ...

P = cube(4, 0, 1)
r = prove(P; identifier="cube-4")
verify_certificate(P, r.certificate)
```

The engine's `prove` and the portfolio's `prove` are different functions with
different certificate types; import one or the other unqualified, or qualify
(`QuadraticTriangulations.HPPS.prove`).

### `prove` options (engine)

```julia
prove(P;
  identifier="input",
  max_search_nodes=1000,
  max_combinations=2_000_000,
  terminal_dimension=3,
  max_lattice_points=250,
  height_trials=24,
  sat_fallback=true,
  sat_max_rounds=500,
  sat_timeout_seconds=60.0,
  smooth_normalizations=true,
  facet_matroid_normalizations=false,
  max_facet_matroid_bases=256,
  max_facet_basis_combinations=2_000_000,
)
```

Returns a `ProofResult`.  Its decision is `:proved_yes` or `:inconclusive`.
On success, `result.certificate` is an `HPPSCertificate` that has already
passed independent replay.

`max_combinations` limits the number of rank-sized row subsets in one
arrangement-integrality audit.  Set it to `nothing` for no package-level cap.

Use `terminal_dimension=1` for the first pass over the smooth-reflexive
dimension-7 corpus.  Re-run its 16 exceptions with `terminal_dimension=3`,
which exposes the carrier-SAT method before the search continues to lower
dimensions.  `sat_fallback` controls this method; every run is recorded in
`result.statistics.sat_runs`.

Set `facet_matroid_normalizations=true` to add nonvertex determinant-one
bases of the primitive facet-normal configuration. A basis is retained when
at least one resulting coordinate has every facet coefficient in `0,1,-1`;
the admissible coordinates are tried first. On a quiver-flow polytope the
fully admissible bases are precisely cographic cotree bases, with dual
fundamental-cycle coordinates. `max_facet_matroid_bases` prefers bases with
more admissible coordinates and then smaller predicted comparison-wall
arrangements. `max_facet_basis_combinations` bounds the exact row-basis
enumeration; either cap may be `nothing`. The global `max_search_nodes` budget
is apportioned across the retained normalization portfolio, with unused nodes
rolling forward to later candidates.

### `carrier_sat_triangulation`

```julia
state = QuadraticTriangulations.ProjectionState(P, Vector{Vector{Int}}())
outcome = carrier_sat_triangulation(
  state; max_rounds=500, neighborhood=:support, timeout_seconds=60,
)
```

Pass `seed_edges=E` to use an explicit complete carrier selection, or
`seed_heights=h` to derive it from degree-two height minima. Neither option
restricts later repairs to a feature space. When the
seed is known to be coherent and no carried walls are present,
`coherent_seed=true` skips materializing all of `3A` and initializes the local
neighborhood by streaming duplicate cubic carriers only.

Returns `(certificate, statistics)`.  This lower-level entry point is useful
for studying the SAT method directly.  `prove` invokes it automatically when
the standard terminal construction is unsuccessful.

### `verify_certificate` (engine)

```julia
verify_certificate(P, certificate; max_combinations=nothing, terminal_check=:criterion)
```

Recomputes every state and every terminal property.  Returns a
`VerificationReport`; inspect `report.passed` and `report.message`.

## A staged dimension run

```julia
options = discovery_options(7; fallback_options=(; terminal_dimension=1,
                            max_search_nodes=10_000, max_combinations=5_000_000))
summary = discover_smooth_reflexive_dimension(7; output="d7.jsonl", options)
audit   = audit_dimension_discovery("d7.jsonl"; verify_certificates=true)
```

`discovery_options(d)` fixes the catalog assumption at `d-1`; a certificate
that cites the dimension-`d` catalog is rejected.  For the official
dimension-eight archive use `prove_archive("smooth_fano_8d.gz"; output, certificate_directory,
options, identifiers=Set(...))`.

## Discovery

```julia
outcome = discover(facets; identifier="F.9D.f13.0000221", dimension=9, stages=2)  # structural, then the projection search
outcome.status, outcome.kind, outcome.certificate
outcome = discover(facets; identifier, dimension=9)                                  # + metric seeds on the lowest states (stage 3)
outcome = discover(facets; identifier, dimension=9, hard_directory="hard")            # + qtn problem files (stage 4)
certificate = finish_qtn("hard/ID.state1.qtn_problem.json", "run/BEST_SCORE0.candidate.json.gz")
row = ledger_row(certificate, "ID.hpps.json.gz")   # a row of the ledger written by discover.jl --ledger
```

`DEFAULT_PROJECTION_OPTIONS` are the paper's caps and the full terminal battery; `reproduce(facets,
ledger_row)` replays a recorded normalization and chain and searches only the terminal again.

## Input

```julia
P = lattice_polytope([
  [0,  1, 0],
  [1, -1, 0],
  [0,  0, 1],
  [1,  0,-1],
])
```

Each row means `b + a₁x₁ + ⋯ + a_d x_d ≥ 0`.

`load_polytope(path)` reads the same `facets` and `id` fields from JSON and
returns `(identifier=..., polytope=...)`.

## Persistence

`write_certificate(path, certificate)` writes readable JSON.
`read_certificate(path)` reconstructs the typed certificate.  JSON simplex
indices are explicitly marked one-based.

## Streaming polyDB

```julia
benchmark_smooth_reflexive(
  dimension=7,
  output="smooth_reflexive_dim7.jsonl",
  terminal_dimension=1,
)
```

The public collection is streamed rather than loaded into memory.  Existing
IDs in the JSON-lines file are skipped, making the run resumable.

## Result semantics

`:proved_yes` means a positive certificate was constructed and replayed.
`:inconclusive` means only that the enabled methods failed or hit a resource
bound.  Search failure is never reported as nonexistence.
