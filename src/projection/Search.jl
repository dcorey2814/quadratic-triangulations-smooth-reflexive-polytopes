mutable struct SearchContext
  nodes::Int
  max_nodes::Int
  max_combinations::Union{Nothing,Int}
  terminal_dimension::Int
  max_lattice_points::Int
  height_trials::Int
  sat_fallback::Bool
  sat_first::Bool
  sat_only::Bool
  sat_neighborhood::Symbol
  sat_eager_cubic::Bool
  sat_skip_coherence_backend_errors::Bool
  sat_max_rounds::Int
  sat_timeout_seconds::Union{Nothing,Real}
  sat_statistics::Vector{CarrierSATStatistics}
  terminal_state_callback::Union{Nothing,Function}
  capped::Bool
  diagnostics::Vector{String}
  failed_states::Set{Any}
  direction_attempts::Int
  direction_integral_projections::Int
  direction_terminal_states::Int
  deadline_epoch::Union{Nothing,Float64}
  seed_options::NamedTuple
end

function check_search_deadline(context::SearchContext)
  context.deadline_epoch === nothing || time() <= context.deadline_epoch ||
    throw(InterruptException())
  return nothing
end

state_signature(state::ProjectionState) = (
  Tuple(Tuple(row) for row in facet_rows(state.polytope)),
  Tuple(Tuple(row) for row in canonical_walls(state.walls)),
)

function search_projection_chain(
  state::ProjectionState, context::SearchContext;
  root_coordinates::Union{Nothing,Vector{Int}}=nothing,
  node_limit::Int=context.max_nodes,
)
  check_search_deadline(context)
  if context.nodes >= min(context.max_nodes, node_limit)
    context.capped = true
    return nothing
  end
  context.nodes += 1
  signature = state_signature(state)
  signature in context.failed_states && return nothing
  d = ambient_dim(state.polytope)

  if d <= context.terminal_dimension
    context.terminal_state_callback === nothing ||
      context.terminal_state_callback(state)
    terminal = find_terminal_triangulation(
      state;
      max_lattice_points=context.max_lattice_points,
      height_trials=context.height_trials,
      sat_fallback=context.sat_fallback,
      sat_first=context.sat_first,
      sat_only=context.sat_only,
      sat_neighborhood=context.sat_neighborhood,
      sat_eager_cubic=context.sat_eager_cubic,
      sat_skip_coherence_backend_errors=context.sat_skip_coherence_backend_errors,
      sat_max_rounds=context.sat_max_rounds,
      sat_timeout_seconds=context.sat_timeout_seconds,
      sat_statistics=context.sat_statistics,
      deadline_epoch=context.deadline_epoch,
      seed_options=context.seed_options,
    )
    terminal !== nothing && return (
      coordinates=Int[], steps=ProjectionStepCertificate[],
      terminal_state=state, terminal,
    )
  end

  valid_coordinates = valid_projection_coordinates(state)
  coordinates = root_coordinates === nothing ? valid_coordinates : begin
    all(coordinate in valid_coordinates for coordinate in root_coordinates) ||
      throw(ArgumentError("a restricted root coordinate is not HPPS-admissible"))
    root_coordinates
  end
  for coordinate in coordinates
    check_search_deadline(context)
    target, audit = try
      project_state(
        state, coordinate;
        max_combinations=context.max_combinations,
        deadline_epoch=context.deadline_epoch,
      )
    catch error
      if error isa CombinationLimitExceeded
        context.capped = true
        push!(context.diagnostics, sprint(showerror, error))
        continue
      end
      rethrow()
    end
    audit.integral || continue
    check_search_deadline(context)
    suffix = search_projection_chain(target, context; node_limit)
    suffix === nothing && continue
    step = ProjectionStepCertificate(
      coordinate, snapshot(state), snapshot(target), audit,
    )
    return (
      coordinates=vcat(coordinate, suffix.coordinates),
      steps=vcat(step, suffix.steps), terminal_state=suffix.terminal_state,
      terminal=suffix.terminal,
    )
  end
  push!(context.failed_states, signature)
  return nothing
end

function search_direction_chain(
  state::ProjectionState, context::SearchContext;
  root_directions::Union{Nothing,Vector{Vector{Int}}}=nothing,
)
  check_search_deadline(context)
  context.nodes += 1
  if context.nodes > context.max_nodes
    context.capped = true
    return nothing
  end
  signature = state_signature(state)
  signature in context.failed_states && return nothing
  d = ambient_dim(state.polytope)

  if d <= context.terminal_dimension
    context.direction_terminal_states += 1
    context.terminal_state_callback === nothing ||
      context.terminal_state_callback(state)
    terminal = find_terminal_triangulation(
      state;
      max_lattice_points=context.max_lattice_points,
      height_trials=context.height_trials,
      sat_fallback=context.sat_fallback,
      sat_first=context.sat_first,
      sat_only=context.sat_only,
      sat_neighborhood=context.sat_neighborhood,
      sat_eager_cubic=context.sat_eager_cubic,
      sat_skip_coherence_backend_errors=context.sat_skip_coherence_backend_errors,
      sat_max_rounds=context.sat_max_rounds,
      sat_timeout_seconds=context.sat_timeout_seconds,
      sat_statistics=context.sat_statistics,
      deadline_epoch=context.deadline_epoch,
      seed_options=context.seed_options,
    )
    terminal !== nothing && return (
      maps=Matrix{Int}[], terminal_state=state, terminal,
    )
  end

  directions = root_directions === nothing ?
    admissible_projection_directions(state) :
    sort!(unique!([canonical_projection_direction(direction)
                   for direction in root_directions]))
  for direction in directions
    check_search_deadline(context)
    context.direction_attempts += 1
    context.nodes += 1
    if context.nodes > context.max_nodes
      context.capped = true
      return nothing
    end
    map = direction_normalization_map(direction)
    normalized = transform_projection_state(state, map)
    1 in valid_projection_coordinates(normalized) ||
      error("an enumerated direction failed the HPPS bound after normalization")
    target, audit = try
      project_state(
        normalized, 1;
        max_combinations=context.max_combinations,
        deadline_epoch=context.deadline_epoch,
      )
    catch error
      if error isa CombinationLimitExceeded
        context.capped = true
        push!(context.diagnostics, sprint(showerror, error))
        continue
      end
      rethrow()
    end
    audit.integral || continue
    check_search_deadline(context)
    context.direction_integral_projections += 1
    suffix = search_direction_chain(target, context)
    suffix === nothing && continue
    return (
      maps=vcat(Matrix{Int}[map], suffix.maps),
      terminal_state=suffix.terminal_state, terminal=suffix.terminal,
    )
  end
  push!(context.failed_states, signature)
  return nothing
end

function push_direction_diagnostics!(context::SearchContext)
  push!(context.diagnostics,
        "recursive directions: $(context.direction_attempts) projection " *
        "attempt(s), $(context.direction_integral_projections) integral, " *
        "$(context.direction_terminal_states) terminal state(s)")
end

function compose_direction_normalization(maps::Vector{Matrix{Int}}, d::Int)
  isempty(maps) && return identity_matrix(d)
  size(first(maps)) == (d, d) ||
    throw(DimensionMismatch("first direction map has the wrong size"))
  normalization = copy(first(maps))
  for (removed, map) in enumerate(@view maps[2:end])
    remaining = d - removed
    size(map) == (remaining, remaining) ||
      throw(DimensionMismatch("a direction map has the wrong quotient size"))
    lift = identity_matrix(d)
    lift[(removed + 1):d, (removed + 1):d] = map
    normalization = lift * normalization
  end
  abs(Int(det(matrix(ZZ, normalization)))) == 1 ||
    error("composed direction normalization is not unimodular")
  return normalization
end

"""
    prove(P; identifier="input", ...)

Search for a positive HPPS existence certificate.  The search tries the input
coordinates and exact smooth-vertex unimodular normalizations, then recursively
deletes HPPS-admissible coordinates.  In dimensions at most four it asks
Oscar (and, only if needed, Polymake) for a terminal regular triangulation and
audits unimodularity, flagness, and wall compatibility.  Dimension four is
reserved primarily for the carrier-SAT exception path.

Failure returns `ProofResult(:inconclusive, ...)`; it never asserts
nonexistence.
"""
function prove(
  P::Polyhedron;
  identifier::AbstractString="input",
  max_search_nodes::Int=1000,
  max_combinations::Union{Nothing,Int}=2_000_000,
  terminal_dimension::Int=3,
  max_lattice_points::Int=250,
  height_trials::Int=24,
  sat_fallback::Bool=true,
  sat_first::Bool=false,
  sat_only::Bool=false,
  sat_neighborhood::Symbol=:support,
  sat_eager_cubic::Bool=false,
  # A numerical coherence LP that HiGHS reports infeasible without a certified
  # ray is a backend failure, not a mathematical conclusion.  Left false it
  # propagates and aborts the run; set true it is recorded as a discovery-only
  # no-good that blocks the current edge set, which can lose completeness but
  # never creates a false positive: every certificate is still audited exactly.
  sat_skip_coherence_backend_errors::Bool=false,
  sat_max_rounds::Int=500,
  sat_timeout_seconds::Union{Nothing,Real}=60.0,
  deadline_epoch::Union{Nothing,Real}=nothing,
  smooth_normalizations::Bool=true,
  normalization_vertices::Union{Nothing,Vector{Vector{Int}}}=nothing,
  all_direction_normalizations::Bool=false,
  normalization_directions::Union{Nothing,Vector{Vector{Int}}}=nothing,
  facet_matroid_normalizations::Bool=false,
  max_facet_matroid_bases::Union{Nothing,Int}=256,
  max_facet_basis_combinations::Union{Nothing,Int}=2_000_000,
  recursive_direction_search::Bool=false,
  coordinate_search::Bool=true,
  terminal_state_callback::Union{Nothing,Function}=nothing,
  # the diversified metric seed as a terminal strategy; `seed_options(candidates=n)` enables it
  seed_options::NamedTuple=DEFAULT_SEED_OPTIONS,
)::ProofResult
  started = time()
  validate_lattice_polytope(P)
  1 <= terminal_dimension <= 4 ||
    throw(ArgumentError("terminal_dimension must be 1, 2, 3, or 4"))
  max_search_nodes > 0 || throw(ArgumentError("max_search_nodes must be positive"))
  max_facet_matroid_bases === nothing || max_facet_matroid_bases > 0 ||
    throw(ArgumentError("max_facet_matroid_bases must be positive or nothing"))
  max_facet_basis_combinations === nothing || max_facet_basis_combinations > 0 ||
    throw(ArgumentError("max_facet_basis_combinations must be positive or nothing"))
  context = SearchContext(
    0, max_search_nodes, max_combinations, terminal_dimension,
    max_lattice_points, height_trials, sat_fallback, sat_first, sat_only,
    sat_neighborhood, sat_eager_cubic, sat_skip_coherence_backend_errors,
    sat_max_rounds, sat_timeout_seconds,
    CarrierSATStatistics[], terminal_state_callback,
    false, String[], Set{Any}(), 0, 0, 0,
    deadline_epoch === nothing ? nothing : Float64(deadline_epoch),
    merge(DEFAULT_SEED_OPTIONS, seed_options),
  )
  check_search_deadline(context)
  # The polyDB coordinates are frequently already HPPS-admissible.  Trying
  # them first avoids enumerating and transforming every smooth vertex unless
  # the original coordinates actually fail.
  candidates = coordinate_search ? Any[input_normalization_candidate(P)] : Any[]
  # `coordinate_search=false` is the supported way to run only the requested
  # normalization family.  It must not suppress loading that family.
  additional_candidates_loaded =
    !(smooth_normalizations || all_direction_normalizations ||
      facet_matroid_normalizations)
  candidate_index = 1

  while true
    check_search_deadline(context)
    if candidate_index > length(candidates)
      additional_candidates_loaded && break
      candidates = normalization_candidates(
        P; candidate_vertices=(
          smooth_normalizations ? normalization_vertices : Vector{Vector{Int}}()
        ),
        include_admissible_directions=all_direction_normalizations,
        candidate_directions=normalization_directions,
        include_facet_matroid_bases=facet_matroid_normalizations,
        max_facet_matroid_bases,
        max_facet_basis_combinations,
      )[2:end]
      additional_candidates_loaded = true
      candidate_index = 1
      isempty(candidates) && break
      if facet_matroid_normalizations
        count_facet = count(candidate -> candidate.kind == :facet_matroid, candidates)
        push!(context.diagnostics,
              "loaded $count_facet nonvertex facet-basis normalization(s)")
      end
    end
    remaining_candidates = length(candidates) - candidate_index + 1
    check_search_deadline(context)
    candidate = candidates[candidate_index]
    candidate_index += 1
    empty!(context.failed_states) # coordinate paths are normalization-local
    # When a large normalization portfolio is requested, ration the remaining
    # global node budget across the remaining candidates. Unused nodes roll
    # forward, so cheap failures increase the later candidates' allocations.
    node_limit = context.max_nodes
    if facet_matroid_normalizations && remaining_candidates > 1
      remaining_budget = max(0, context.max_nodes - context.nodes)
      candidate_budget = div(remaining_budget, remaining_candidates)
      node_limit = context.nodes + candidate_budget
    end
    found = search_projection_chain(
      candidate.state, context;
      root_coordinates=candidate.root_coordinates, node_limit,
    )
    found === nothing && continue
    check_search_deadline(context)
    certificate = assemble_certificate(
      P, String(identifier), candidate.kind, candidate.map,
      found.steps, found.terminal_state, found.terminal,
    )
    verification = verify_certificate(P, certificate; max_combinations)
    check_search_deadline(context)
    verification.passed || error("internal certificate replay failed: $(verification.message)")
    push!(context.diagnostics,
          "searched $(context.nodes) states; terminal dimension " *
          string(size(certificate.terminal.points, 2)))
    if !isempty(context.sat_statistics)
      runs = context.sat_statistics
      push!(context.diagnostics,
            "carrier SAT: $(length(runs)) run(s), $(sum(s.rounds for s in runs)) round(s), " *
            "$(sum(s.coherence_cuts for s in runs)) coherence cut(s), " *
            "$(round(sum(s.elapsed_seconds for s in runs); digits=3)) seconds")
    end
    statistics = ProofRunStatistics(
      time() - started, context.nodes, length(certificate.steps),
      copy(context.sat_statistics), context.capped,
    )
    return ProofResult(:proved_yes, certificate, context.diagnostics, statistics)
  end

  if recursive_direction_search
    check_search_deadline(context)
    empty!(context.failed_states)
    found = search_direction_chain(
      ProjectionState(P, IntRow[]), context;
      root_directions=normalization_directions,
    )
    if found !== nothing
      push_direction_diagnostics!(context)
      normalization = compose_direction_normalization(
        found.maps, ambient_dim(P),
      )
      coordinates = ones(Int, length(found.maps))
      initial = ProjectionState(transform_polytope(P, normalization), IntRow[])
      certificate = build_certificate(
        P, String(identifier), :admissible_direction_chain,
        normalization, initial, coordinates, found.terminal;
        max_combinations,
      )
      verification = verify_certificate(P, certificate; max_combinations)
      verification.passed || error(
        "internal direction-chain replay failed: $(verification.message)",
      )
      push!(context.diagnostics,
            "searched $(context.nodes) states with recursive admissible directions; " *
            "terminal dimension $(size(certificate.terminal.points, 2))")
      if !isempty(context.sat_statistics)
        runs = context.sat_statistics
        push!(context.diagnostics,
              "carrier SAT: $(length(runs)) run(s), $(sum(s.rounds for s in runs)) round(s), " *
              "$(sum(s.coherence_cuts for s in runs)) coherence cut(s), " *
              "$(round(sum(s.elapsed_seconds for s in runs); digits=3)) seconds")
      end
      statistics = ProofRunStatistics(
        time() - started, context.nodes, length(certificate.steps),
        copy(context.sat_statistics), context.capped,
      )
      return ProofResult(:proved_yes, certificate, context.diagnostics, statistics)
    end
    push_direction_diagnostics!(context)
  end

  push!(context.diagnostics,
        context.capped ?
        "resource limits were reached; no negative conclusion is valid" :
        "the implemented constructions found no certificate; this is not nonexistence")
  statistics = ProofRunStatistics(
    time() - started, context.nodes, 0, copy(context.sat_statistics), context.capped,
  )
  return ProofResult(:inconclusive, nothing, context.diagnostics, statistics)
end
