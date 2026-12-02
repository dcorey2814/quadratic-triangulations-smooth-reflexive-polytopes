"""
    QuadraticTriangulations

Exact, replayable proofs that lattice polytopes have quadratic triangulations
(regular unimodular flag triangulations of the full lattice-point
configuration), and the smooth Fano computation of Corey--Payne.

The package has two layers (src/projection and src/structural).

* `QuadraticTriangulations.HPPS` (`src/projection/`) — the engine: exact HPPS coordinate projection
  chains carrying the push-forward wall arrangement, terminal triangulations by
  the deterministic height recipe, Oscar, or the lazy carrier SAT of
  De Loera--Ferroni--Morales--Rambau, and independent replay of HPPS
  certificates.  (Formerly the standalone package of the same name.)
* The top level (`src/structural/`) — the *portfolio*: quick structural recognizers (type A,
  interval and Cartesian products, unit chimneys, unimodular-simplex fibers),
  the catalog cutoff rule for staged dimension runs, the proof-tree certificate
  format and its replay, polyDB and archive runners, and the fallback to
  `HPPS` when no quick construction applies.  `prove` at this level handles
  every case treated in the paper.

Version 0.3 (October 2026) adds, on top of the unchanged layers: the *direct*
certificate kind and the terminal criterion of the paper's Proposition
Proposition 3.6 (`HPPS.Direct`), which now checks every terminal; the
diversified metric seed as a terminal strategy; converters for the foreign chain
schemas of the computation; the bridge to the qtn height search; the two
transportation polytopes as recorded direct certificates; `verify`, the single
entry point for reader verification; and `discover`/`reproduce`, the uniform pipeline.
"""
module QuadraticTriangulations

# ---------------------------------------------------------------------------
# Layer 1: the HPPS projection / carrier-SAT engine.
# ---------------------------------------------------------------------------
module HPPS

using CodecZlib
using Oscar
using Polymake
using PicoSAT_jll
using HiGHS
import MathOptInterface as MOI
using JSON3
using SHA
using LinearAlgebra: I
using Random: AbstractRNG, MersenneTwister, randperm

include("projection/Types.jl")
include("projection/Polyhedra.jl")
include("projection/Projection.jl")
include("projection/TerminalTriangulations.jl")
include("projection/CarrierSAT.jl")
include("projection/MetricSeed.jl")      # diversified metric seed (terminal strategy)
include("projection/Direct.jl")          # direct certificates and the terminal criterion
include("projection/Certificates.jl")
include("projection/Convert.jl")         # foreign chain schemas -> HPPSCertificate
include("projection/QTNBridge.jl")       # hard cases: states out to qtn, heights back in
include("projection/Search.jl")
include("projection/IO.jl")
include("projection/PolyDB.jl")

export HPPSCertificate,
       DirectCertificate,
       terminal_criterion,
       winner_graph,
       verify_direct,
       read_direct_certificate,
       write_direct_certificate,
       chain_certificate,
       convert_chain_record,
       convert_python_prover_lift,
       metric_seed_triangulation,
       seed_options,
       lowest_states,
       write_qtn_problem,
       certificate_from_heights,
       ProofResult,
       ProofRunStatistics,
       QuadraticGroebnerCertificate,
       TerminalCertificate,
       CarrierSATStatistics,
       VerificationReport,
       admissible_projection_directions,
       carrier_sat_triangulation,
       certificate_dict,
       direction_normalization_map,
       facet_matroid_normalization_candidates,
       lattice_polytope,
       load_polytope,
       benchmark_smooth_reflexive,
       polydb_polytope,
       smooth_reflexive_records,
       prove,
       read_certificate,
       verify_quadratic_groebner_data,
       verify_certificate,
       write_certificate

end # module HPPS


# ---------------------------------------------------------------------------
# Layer 2: the portfolio (public API).
# ---------------------------------------------------------------------------
using CodecZlib
using JSON3
using LinearAlgebra
using Oscar
using Polymake
using SHA
import .HPPS as QT

include("structural/Types.jl")
include("structural/FacetSystems.jl")
include("structural/Terminals.jl")
include("structural/TypeA.jl")
include("structural/Recognizers.jl")
include("structural/Search.jl")
include("structural/Verification.jl")
include("structural/IO.jl")
include("structural/Archive.jl")
include("structural/DimensionDiscovery.jl")
include("Transportation.jl")         # T(3,4), T(3,5), R: direct certificates and polyDB identification
include("Verify.jl")                   # verify(path): one entry point for the three certificate kinds
include("Discover.jl")                 # discover / reproduce / finish_qtn: the pipeline

export HPPS,
       verify,
       certificate_kind,
       certificate_respects_cutoff,
       source_polytope,
       discover,
       reproduce,
       finish_qtn,
       ledger_row,
       read_ledger,
       write_ledger,
       coverage_report,
       transportation_system,
       transportation_table,
       transportation_point,
       materialized_direct_certificate,
       identify_facet_systems,
       t34_direct_certificate,
       t35_direct_certificate,
       r_direct_certificate,
       FacetSystem,
       PortfolioCertificate,
       PortfolioOptions,
       PortfolioResult,
       VerificationReport,
       audit_dimension_discovery,
       discovery_options,
       discover_smooth_reflexive_dimension,
       facet_system,
       prove,
       prove_dimension_case,
       recognize,
       read_certificate,
       verify_certificate,
       write_certificate,
       smooth_fano_8d_records,
       smooth_fano_8d_vertices,
       prove_archive,
       audit_archive_results

end # module QuadraticTriangulations
