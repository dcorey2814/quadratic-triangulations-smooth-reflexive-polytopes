const QQBig = Rational{BigInt}

"""An exact irredundant-looking system `b + a*x >= 0`.

Recognition uses only these rows.  Boundedness, irredundancy, and lattice
vertices are audited by Oscar only when a proof path needs them.
"""
struct FacetSystem
  constants::Vector{QQBig}
  normals::Matrix{Int}
  function FacetSystem(constants, normals)
    length(constants) == size(normals, 1) ||
      throw(DimensionMismatch("one constant is required per normal"))
    size(normals, 2) > 0 || throw(ArgumentError("dimension must be positive"))
    isempty(constants) && throw(ArgumentError("at least one inequality is required"))
    new(QQBig.(constants), Matrix{Int}(normals))
  end
end

Base.:(==)(left::FacetSystem, right::FacetSystem) =
  left.constants == right.constants && left.normals == right.normals
Base.hash(system::FacetSystem, seed::UInt) =
  hash((system.constants, system.normals), seed)
dimension(system::FacetSystem) = size(system.normals, 2)
nfacets(system::FacetSystem) = size(system.normals, 1)

"""Search policy for the special-method portfolio and the HPPS fallback."""
Base.@kwdef struct PortfolioOptions
  methods::Vector{Symbol} = [
    :type_a, :interval_product, :cartesian_product,
    :unit_chimney, :simplex_fiber, :unit_chimney_direction,
  ]
  # Catalog theorems are never implicit.  A staged dimension run sets this
  # to one less than its target dimension via `discovery_options`.
  known_smooth_reflexive_dimension::Int = 0
  exhaustive_type_a::Bool = true
  fallback::Bool = true
  fallback_options::NamedTuple = (;)
  max_special_states::Int = 10_000
  # Absolute wall-clock deadline used by large screening runs. Nothing keeps
  # the library's ordinary unbounded behavior.
  deadline_epoch::Union{Nothing,Float64} = nothing
end

"""Options for redoing dimension `d`, assuming only dimensions at most `d-1`.

The cutoff is deliberately not a keyword: callers cannot accidentally use the
dimension-`d` result to prove a dimension-`d` input.
"""
function discovery_options(d::Int; keywords...)
  d > 0 || throw(ArgumentError("target dimension must be positive"))
  haskey(keywords, :known_smooth_reflexive_dimension) && throw(ArgumentError(
    "the known-base cutoff is fixed at d-1 in a dimension-discovery run",
  ))
  return PortfolioOptions(;
    known_smooth_reflexive_dimension=d - 1,
    keywords...,
  )
end

function validate_discovery_options(d::Int, options::PortfolioOptions)
  options.known_smooth_reflexive_dimension == d - 1 || throw(ArgumentError(
    "dimension $d discovery must assume the catalog only through dimension $(d - 1)",
  ))
  return options
end

"""A proof tree.  Children certify the bases or factors of a reduction.

`method` names the theorem or construction.  `witness` contains only the
small integral data needed to replay it.  The full input triangulation is
never stored.  The final field is used only by the unchanged HPPS/SAT package.
"""
struct PortfolioCertificate
  identifier::String
  method::Symbol
  source::FacetSystem
  source_class::Symbol
  witness::Dict{String,Any}
  children::Vector{PortfolioCertificate}
  hpps::Union{Nothing,QT.HPPSCertificate}
end

"""A positive proof or an inconclusive search; never a nonexistence claim."""
struct PortfolioResult
  decision::Symbol
  certificate::Union{Nothing,PortfolioCertificate}
  attempted_methods::Vector{Symbol}
  elapsed_seconds::Float64
  diagnostics::Vector{String}
end

struct VerificationReport
  passed::Bool
  message::String
end

function Base.show(io::IO, result::PortfolioResult)
  if result.decision == :proved_yes
    print(io, "PROVED_YES by ", result.certificate.method)
  else
    print(io, "INCONCLUSIVE")
  end
end

Base.show(io::IO, report::VerificationReport) =
  print(io, report.passed ? "PASSED: " : "FAILED: ", report.message)
