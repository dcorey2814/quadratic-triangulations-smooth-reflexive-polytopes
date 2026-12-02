mutable struct SpecialContext
  nodes::Int
  attempted::Vector{Symbol}
  diagnostics::Vector{String}
end

function check_deadline(options::PortfolioOptions)
  options.deadline_epoch === nothing || time() <= options.deadline_epoch ||
    throw(InterruptException())
  return nothing
end

function reduction_certificate(identifier, method, source, source_class, witness, children)
  PortfolioCertificate(
    identifier, method, source, source_class, witness,
    Vector{PortfolioCertificate}(children), nothing,
  )
end

function hpps_statistics_dict(statistics::QT.ProofRunStatistics)
  return Dict{String,Any}(
    "elapsed_seconds" => statistics.elapsed_seconds,
    "search_states" => statistics.search_states,
    "projection_steps" => statistics.projection_steps,
    "resource_limit_reached" => statistics.resource_limit_reached,
    "sat" => [QT.sat_statistics_dict(run) for run in statistics.sat_runs],
  )
end

function base_terminal(system, source_class, identifier, options)
  terminal = elementary_terminal(identifier, system, source_class)
  terminal === nothing || return terminal
  return known_base_terminal(
    identifier, system, source_class,
    options.known_smooth_reflexive_dimension,
  )
end

"""Search only coordinate unit-chimney suffixes.

Keeping this search method-local is essential: it is the compact row
calculation used by the successful dimension-eight scan, rather than a new
portfolio invocation at every projected state.
"""
function coordinate_chimney_proof(
  system::FacetSystem,
  source_class::Symbol,
  identifier::String,
  options::PortfolioOptions,
  context::SpecialContext,
  seen::Set{String},
)
  check_deadline(options)
  context.nodes += 1
  context.nodes > options.max_special_states && return nothing
  digest = system_digest(system)
  digest in seen && return nothing
  push!(seen, digest)
  terminal = base_terminal(system, source_class, identifier, options)
  terminal === nothing || return terminal
  for coordinate in 1:dimension(system)
    check_deadline(options)
    reduction = unit_coordinate_projection(system, coordinate)
    reduction === nothing && continue
    child_class = child_class_after_unit_projection(source_class, reduction.target)
    child = coordinate_chimney_proof(
      reduction.target, child_class, identifier * "/chimney", options, context, seen,
    )
    child === nothing || return reduction_certificate(
      identifier, :unit_chimney, system, source_class,
      merge(reduction.witness, Dict("theorem" => "HPPS Theorem 2.8")), [child],
    )
  end
  return nothing
end

function special_proof(
  system::FacetSystem,
  source_class::Symbol,
  identifier::String,
  options::PortfolioOptions,
  context::SpecialContext,
  vertices::Union{Nothing,Matrix{Int}},
)
  check_deadline(options)
  terminal = base_terminal(system, source_class, identifier, options)
  terminal === nothing || return terminal

  if :type_a in options.methods
    check_deadline(options)
    push!(context.attempted, :type_a)
    witness = recognize_type_a(system; exhaustive=options.exhaustive_type_a)
    witness === nothing || return terminal_certificate(
      identifier, system, source_class, :type_a, merge(witness, Dict(
        "theorem" => "HPPS Theorem 3.3 (type-A lattice dicing)",
      )),
    )
  end

  if :interval_product in options.methods
    check_deadline(options)
    push!(context.attempted, :interval_product)
    reduction = recognize_interval_product(system)
    if reduction !== nothing
      child_class = expected_child_class(source_class, reduction.base)
      child = base_terminal(
        reduction.base, child_class, identifier * "/interval-base", options,
      )
      child === nothing || return reduction_certificate(
        identifier, :interval_product, system, source_class,
        merge(reduction.witness, Dict("theorem" => "ordered product staircase")), [child],
      )
    end
  end

  if :cartesian_product in options.methods
    check_deadline(options)
    push!(context.attempted, :cartesian_product)
    reduction = recognize_cartesian_product(system)
    if reduction !== nothing
      children = PortfolioCertificate[]
      for (index, factor) in enumerate(reduction.factors)
        check_deadline(options)
        child_class = expected_child_class(source_class, factor)
        child = base_terminal(factor, child_class, identifier * "/factor-$index", options)
        child === nothing && (empty!(children); break)
        push!(children, child)
      end
      isempty(children) || return reduction_certificate(
        identifier, :cartesian_product, system, source_class,
        merge(reduction.witness, Dict("theorem" => "ordered product staircase")), children,
      )
    end
  end

  if :unit_chimney in options.methods
    check_deadline(options)
    push!(context.attempted, :unit_chimney)
    child = coordinate_chimney_proof(
      system, source_class, identifier, options, context, Set{String}(),
    )
    child === nothing || return child
  end

  if :simplex_fiber in options.methods
    check_deadline(options)
    push!(context.attempted, :simplex_fiber)
    for reduction in recognize_simplex_fibers(system; vertices)
      check_deadline(options)
      child_class = expected_child_class(source_class, reduction.base)
      child = base_terminal(
        reduction.base, child_class, identifier * "/simplex-base", options,
      )
      child === nothing || return reduction_certificate(
        identifier, :simplex_fiber, system, source_class,
        merge(reduction.witness, Dict("theorem" => "iterated HPPS Theorem 2.8")), [child],
      )
    end
  end

  if :unit_chimney_direction in options.methods
    check_deadline(options)
    push!(context.attempted, :unit_chimney_direction)
    coordinate_directions = Set(Tuple(Int(i == j) for i in 1:dimension(system))
                                for j in 1:dimension(system))
    for direction in unit_chimney_directions(system)
      check_deadline(options)
      Tuple(direction) in coordinate_directions && continue
      reduction = unit_direction_projection(system, direction)
      reduction === nothing && continue
      child_class = child_class_after_unit_projection(source_class, reduction.target)
      child = coordinate_chimney_proof(
        reduction.target, child_class, identifier * "/direction-chimney",
        options, context, Set{String}(),
      )
      child === nothing || return reduction_certificate(
        identifier, :unit_chimney_direction, system, source_class,
        merge(reduction.witness, Dict("theorem" => "HPPS Theorem 2.8")), [child],
      )
    end
  end
  return nothing
end

"""Run the fast theorem portfolio, then the unchanged HPPS/DLFMR prover.

For an audited smooth-reflexive archive, pass
`source_class=:smooth_reflexive`.  This permits certified known-base stops
without constructing an Oscar polyhedron.  Unclassified inputs use
`:unknown`, and no smoothness-dependent theorem is applied.
"""
function prove(
  system::FacetSystem;
  identifier::AbstractString="input",
  source_class::Symbol=:unknown,
  options::PortfolioOptions=PortfolioOptions(),
  vertices::Union{Nothing,Matrix{Int}}=nothing,
  trusted_vertices::Bool=false,
)
  check_deadline(options)
  source_class in (:unknown, :smooth_reflexive) ||
    throw(ArgumentError("source_class must be :unknown or :smooth_reflexive"))
  if vertices !== nothing && !trusted_vertices
    P = integral_oscar_polytope(system)
    expected = sort!([Int.(vertex) for vertex in eachrow(vertices)])
    actual = sort!([Int.(vertex) for vertex in Oscar.vertices(P)])
    expected == actual || throw(ArgumentError("supplied vertices are not the complete vertex set"))
  end
  started = time()
  context = SpecialContext(0, Symbol[], String[])
  certificate = special_proof(
    system, source_class, String(identifier), options, context, vertices,
  )
  if certificate !== nothing
    check_deadline(options)
    report = verify_certificate(certificate)
    check_deadline(options)
    report.passed || error("internal special-certificate replay failed: $(report.message)")
    return PortfolioResult(
      :proved_yes, certificate, unique(context.attempted), time() - started,
      ["special proof visited $(context.nodes) projected row systems"],
    )
  end

  if options.fallback
    check_deadline(options)
    push!(context.attempted, :hpps_dlfmr_fallback)
    result = QT.prove(
      integral_oscar_polytope(system);
      identifier=String(identifier), options.fallback_options...,
    )
    statistics = hpps_statistics_dict(result.statistics)
    if result.decision == :proved_yes
      certificate = PortfolioCertificate(
        String(identifier), :hpps_dlfmr_fallback, system, source_class,
        Dict{String,Any}(
          "engine" => "QuadraticTriangulations.jl 0.1",
          "run_statistics" => statistics,
        ),
        PortfolioCertificate[], result.certificate,
      )
      report = verify_certificate(certificate)
      report.passed || error("internal fallback-certificate replay failed: $(report.message)")
      return PortfolioResult(
        :proved_yes, certificate, unique(context.attempted), time() - started,
        vcat(context.diagnostics, result.diagnostics),
      )
    end
    append!(context.diagnostics, result.diagnostics)
    push!(context.diagnostics, "hpps_run_statistics_json=" * JSON3.write(statistics))
  end
  return PortfolioResult(
    :inconclusive, nothing, unique(context.attempted), time() - started,
    context.diagnostics,
  )
end

prove(rows::AbstractMatrix{<:Integer}; keywords...) = prove(facet_system(rows); keywords...)
prove(rows::AbstractVector{<:AbstractVector{<:Integer}}; keywords...) =
  prove(facet_system(rows); keywords...)

function prove(polytope::Polyhedron; source_class::Symbol=:auto, keywords...)
  system = facet_system(polytope)
  if source_class == :auto
    source_class = is_bounded(polytope) && is_fulldimensional(polytope) &&
                   is_lattice_polytope(polytope) && all_unit_constants(system) &&
                   Oscar.is_smooth(polytope) ?
                   :smooth_reflexive : :unknown
  end
  return prove(system; source_class, keywords...)
end
