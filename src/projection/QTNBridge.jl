# The bridge to the qtn height search (src/height_search: C core + Python drivers), the engine that
# settled the 37 hardest dimension-9 terminals and the 149 → 31 descent of T(3,5).
#
# Division of labour: this package finds the low-dimensional state (a chain of unimodular maps
# and coordinate deletions from the source polytope), writes it as a qtn *problem file*, and,
# once qtn has produced an integer height vector whose cubic excess is zero, turns that height
# vector into an ordinary projection certificate: the winner graph of the heights, its maximal
# cliques as the terminal simplices, the criterion of `Direct.jl`, then `chain_certificate` and
# the full replay.  qtn's own verdict is never trusted.
#
# Problem file (exactly what src/height_search/problem.py reads):
#   {"name", "dimension", "points", "facets" (b + a·x ≥ 0), "walls" (c0 + c·x = 0 rows)}
# plus, for the way back, "normalized_volume", "source_facets", "source_identifier" and the
# "chain" of per-stage maps (the first coordinate is deleted after each map).

"""
    lowest_states(P; max_dimension=6, max_states=20_000, max_combinations=2_000_000,
                  deadline_epoch=nothing) -> Vector{(; maps, state)}

Depth-first descent through HPPS-admissible coordinate deletions and admissible lattice
directions (Proposition 2.2), memoized on the state's facets and walls, collecting
every state of dimension ≤ `max_dimension`.  Results are sorted by (dimension, lattice points).
"""
function lowest_states(
  P::Polyhedron; max_dimension::Int=6, max_states::Int=20_000,
  max_combinations::Union{Nothing,Int}=2_000_000, deadline_epoch::Union{Nothing,Float64}=nothing,
)
  seen = Set{Any}()
  found = Vector{Any}()
  visited = 0
  function visit(state::ProjectionState, maps::Vector{Matrix{Int}})
    check_projection_deadline(deadline_epoch)
    visited >= max_states && return
    signature = state_signature(state)
    signature in seen && return
    push!(seen, signature)
    visited += 1
    d = ambient_dim(state.polytope)
    d <= max_dimension && push!(found, (; maps=copy(maps), state))
    d <= 1 && return
    for direction in admissible_projection_directions(state)
      map = direction_normalization_map(direction)
      normalized = transform_projection_state(state, map)
      1 in valid_projection_coordinates(normalized) || continue
      target, audit = try
        project_state(normalized, 1; max_combinations, deadline_epoch)
      catch error
        error isa CombinationLimitExceeded && continue
        rethrow()
      end
      audit.integral || continue
      push!(maps, map)
      visit(target, maps)
      pop!(maps)
    end
  end
  visit(ProjectionState(P, IntRow[]), Matrix{Int}[])
  keys = [(ambient_dim(entry.state.polytope), size(sorted_lattice_points(entry.state.polytope), 1)) for entry in found]
  return found[sortperm(keys)]
end

"""Write a state as a qtn problem file, together with the chain that produced it."""
function write_qtn_problem(
  path::AbstractString, P::Polyhedron, identifier::AbstractString,
  maps::Vector{Matrix{Int}}, state::ProjectionState,
)
  points = sorted_lattice_points(state.polytope)
  payload = Dict{String,Any}(
    "name" => String(identifier),
    "dimension" => ambient_dim(state.polytope),
    "points" => [collect(row) for row in eachrow(points)],
    "facets" => facet_rows(state.polytope),
    "walls" => canonical_walls(state.walls),
    "normalized_volume" => Int(normalized_volume(state.polytope)),
    "source_identifier" => String(identifier),
    "source_facets" => facet_rows(P),
    "chain" => [[collect(row) for row in eachrow(map)] for map in maps],
    "convention" => "each chain map acts on the current state (y = map * x); the first coordinate is deleted afterwards",
  )
  write_json_text(path) do io
    JSON3.pretty(io, payload)
    println(io)
  end
  return path
end

"""Read a qtn problem file written by `write_qtn_problem`: the source polytope, identifier, maps."""
function read_qtn_problem(path::AbstractString)
  data = JSON3.read(read_json_text(path))
  P = lattice_polytope([Int.(collect(row)) for row in data["source_facets"]])
  maps = [parse_matrix(map) for map in data["chain"]]
  return (; polytope=P, identifier=String(data["source_identifier"]), maps)
end

"""Read the integer height vector of a qtn candidate (`heights` or `regular_height_vector`)."""
function read_qtn_heights(path::AbstractString)::Vector{Int}
  data = JSON3.read(read_json_text(path))
  key = haskey(data, "heights") ? "heights" : "regular_height_vector"
  raw = collect(data[key])
  # qtn works with 128-bit heights (its quadratic-form anchors start at Q(x)·2^44); a raw search state
  # may exceed Int64, and the checker's integer arithmetic is Int64.  src/height_search/compact.py (an LP)
  # produces small heights with the same winner graph, which is what should be passed here.
  all(x -> x isa Integer || (isfinite(x) && abs(x) < 2.0^62 && isinteger(x)), raw) ||
    error("the heights in $path do not fit Int64: run src/height_search/compact.py on the candidate first " *
          "(python3 src/height_search/compact.py --problem PROBLEM --input CANDIDATE --output SMALL.candidate.json.gz)")
  return Int.(raw)
end

"""Replay a chain of maps from `P` and return the terminal state."""
function replay_chain(P::Polyhedron, maps::Vector{Matrix{Int}}; max_combinations=nothing)
  state = ProjectionState(P, IntRow[])
  for map in maps
    normalized = transform_projection_state(state, map)
    target, audit = project_state(normalized, 1; max_combinations)
    audit.integral || error("a chain step has a nonintegral push-forward arrangement")
    state = target
  end
  return state
end

"""
    certificate_from_heights(P, identifier, maps, heights; max_combinations=nothing)

Turn a qtn height vector on the terminal of `maps` into a projection certificate: the winner
graph of the heights, its maximal cliques, the criterion, then `chain_certificate`.  The caller
runs `verify_certificate` on the result (the criterion is checked again there).
"""
function certificate_from_heights(
  P::Polyhedron, identifier::AbstractString, maps::Vector{Matrix{Int}}, heights::Vector{Int};
  max_combinations::Union{Nothing,Int}=nothing, metadata=Dict{String,Any}(),
)
  state = replay_chain(P, maps; max_combinations)
  points = sorted_lattice_points(state.polytope)
  walls = canonical_walls(state.walls)
  volume = Int(normalized_volume(state.polytope))
  winners = winner_graph(points, heights)
  (winners.ties == 0 && winners.square_failures == 0) ||
    error("the heights have $(winners.ties) tied fibers and $(winners.square_failures) lost squares")
  adj = adjacency_from_edges(size(points, 1), winners.edges)
  cells = bitset_maximal_cliques(adj)
  result = terminal_criterion(points, heights; simplices=cells, walls, expected_volume=volume)
  result.passed || error("the heights do not certify a quadratic triangulation: " * result.message)
  terminal = TerminalCertificate(
    points, canonical_cells(cells), heights, walls, volume, :qtn_height_search,
    merge(Dict{String,Any}("criterion" => result.message), Dict{String,Any}(String(k) => v for (k, v) in pairs(metadata))),
  )
  return chain_certificate(P, identifier, maps, terminal; max_combinations)
end
