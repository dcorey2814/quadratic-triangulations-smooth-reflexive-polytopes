struct CombinationLimitExceeded <: Exception
  needed::Int
  limit::Int
end

function Base.showerror(io::IO, error::CombinationLimitExceeded)
  print(io, "arrangement needs ", error.needed,
        " row subsets, above the limit ", error.limit)
end

function check_projection_deadline(deadline_epoch)
  deadline_epoch === nothing || time() <= deadline_epoch || throw(InterruptException())
  return nothing
end

"""
Return coordinates that satisfy the HPPS integral-bound condition.

For a coordinate deletion, every facet and carried wall must have coefficient
in `{-1, 0, 1}` in the eliminated coordinate.
"""
function valid_projection_coordinates(state::ProjectionState)::Vector{Int}
  rows = vcat(facet_rows(state.polytope), canonical_walls(state.walls))
  d = ambient_dim(state.polytope)
  return [coordinate for coordinate in 1:d
          if all(abs(row[coordinate + 1]) <= 1 for row in rows)]
end

"""Reference projection through the vertex representation, used in tests."""
function project_polytope_vertices(P::Polyhedron, coordinate::Int)
  d = ambient_dim(P)
  1 <= coordinate <= d || throw(BoundsError(1:d, coordinate))
  keep = [index for index in 1:d if index != coordinate]
  projected = [vertex[keep] for vertex in integer_vertices(P)]
  points = reduce(vcat, [reshape(point, 1, :) for point in unique(projected)])
  return convex_hull(points)
end

"""
Project an HPPS-admissible polytope by exact Fourier--Motzkin elimination.

All coefficients of the eliminated coordinate are `-1`, `0`, or `1`.
The projected system therefore consists of the zero-coefficient inequalities
and every sum of a positive- with a negative-coefficient inequality. Building
the target from this H-representation avoids an expensive V-to-H conversion.
"""
function project_polytope(
  P::Polyhedron, coordinate::Int; deadline_epoch::Union{Nothing,Float64}=nothing,
)
  check_projection_deadline(deadline_epoch)
  d = ambient_dim(P)
  1 <= coordinate <= d || throw(BoundsError(1:d, coordinate))
  rows = facet_rows(P)
  index = coordinate + 1
  all(abs(row[index]) <= 1 for row in rows) ||
    throw(ArgumentError("coordinate $coordinate is not HPPS-admissible"))

  positive = [row for row in rows if row[index] == 1]
  negative = [row for row in rows if row[index] == -1]
  candidates = IntRow[
    delete_coordinate(row, coordinate) for row in rows if iszero(row[index])
  ]
  for lower in positive, upper in negative
    check_projection_deadline(deadline_epoch)
    push!(candidates, delete_coordinate(lower .+ upper, coordinate))
  end

  projected_rows = IntRow[]
  for candidate in candidates
    check_projection_deadline(deadline_epoch)
    if all(iszero, candidate[2:end])
      candidate[1] >= 0 || error("Fourier--Motzkin projection became infeasible")
      continue
    end
    push!(projected_rows, primitive_row(candidate))
  end
  sort!(unique!(projected_rows))
  isempty(projected_rows) && error("bounded projection has no inequalities")
  check_projection_deadline(deadline_epoch)
  return polyhedron_from_rows(projected_rows)
end

delete_coordinate(row::IntRow, coordinate::Int) =
  row[[index for index in eachindex(row) if index != coordinate + 1]]

function crosses(row::IntRow, points)::Bool
  values = [row_value(row, point) for point in points]
  return any(>(0), values) && any(<(0), values)
end

tight_points(row::IntRow, points) = [point for point in points if iszero(row_value(row, point))]

function facets_adjacent(first::IntRow, second::IntRow, vertices, d::Int)::Bool
  common = [point for point in vertices
            if iszero(row_value(first, point)) && iszero(row_value(second, point))]
  return !isempty(common) && affine_dimension(common) == d - 2
end

function eliminate_pair(first::IntRow, second::IntRow, coordinate::Int)::IntRow
  index = coordinate + 1
  abs(first[index]) == 1 && abs(second[index]) == 1 ||
    throw(ArgumentError("elimination requires coefficients ±1"))
  combined = first[index] == second[index] ? first .- second : first .+ second
  return delete_coordinate(combined, coordinate)
end

function half_polytope_vertices(facets::Vector{IntRow}, wall::IntRow)
  half = polyhedron_from_rows(vcat(facets, [wall]))
  is_feasible(half) || return Vector{Int}[]
  return [collect(point) for point in vertices(half)]
end

function filter_projected_walls(
  candidates, target_vertices; deadline_epoch::Union{Nothing,Float64}=nothing,
)::Vector{IntRow}
  result = IntRow[]
  for candidate in candidates
    check_projection_deadline(deadline_epoch)
    any(!iszero, candidate) || continue
    wall = primitive_row(candidate; hyperplane=true)
    crosses(wall, target_vertices) && push!(result, wall)
  end
  return canonical_walls(result)
end

"""
    push_forward_walls(state, target, coordinate)

Compute the complete carried wall arrangement for one codimension-one HPPS
projection.  This is the only polyhedral construction in the package that is
specific to the HPPS proof: facets, vertices, intersections, and the target
polytope itself are delegated to Oscar.
"""
function push_forward_walls(
  state::ProjectionState, target::Polyhedron, coordinate::Int;
  deadline_epoch::Union{Nothing,Float64}=nothing,
)::Vector{IntRow}
  check_projection_deadline(deadline_epoch)
  facets = facet_rows(state.polytope)
  walls = canonical_walls(state.walls)
  index = coordinate + 1
  all(abs(row[index]) <= 1 for row in vcat(facets, walls)) ||
    throw(ArgumentError("coordinate $coordinate is not HPPS-admissible"))

  source_vertices = integer_vertices(state.polytope)
  target_vertices = integer_vertices(target)
  # Candidate hyperplanes, in four families (each is a difference of two integral affine functions
  # of the state, hence integral; `filter_projected_walls` keeps those that cut the target's
  # interior, which is the test that it supports a wall of the push-forward subdivision):
  #   (a) a carried wall parallel to the fiber (coefficient 0), simply pushed down;
  candidates = IntRow[
    delete_coordinate(wall, coordinate) for wall in walls if iszero(wall[index])
  ]

  nonorthogonal_walls = [(position, wall) for (position, wall) in enumerate(walls)
                         if !iszero(wall[index])]
  half_vertices = Dict{Tuple{Int,Int},Any}()
  for (position, wall) in nonorthogonal_walls, sign in (-1, 1)
    check_projection_deadline(deadline_epoch)
    half_vertices[(position, sign)] =
      half_polytope_vertices(facets, primitive_row(sign .* wall))
  end

  #   (b) two carried walls not parallel to the fiber, eliminated against each other, when the
  #       second one cuts both half-polytopes of the first;
  #   (c) a carried wall eliminated against a floor or ceiling facet it actually crosses;
  for (first_position, first) in nonorthogonal_walls
    check_projection_deadline(deadline_epoch)
    plus = half_vertices[(first_position, 1)]
    minus = half_vertices[(first_position, -1)]
    for (_, second) in nonorthogonal_walls
      check_projection_deadline(deadline_epoch)
      if crosses(second, plus) && crosses(second, minus)
        push!(candidates, eliminate_pair(first, second, coordinate))
      end
    end
    for facet in facets
      check_projection_deadline(deadline_epoch)
      iszero(facet[index]) && continue
      crosses(first, tight_points(facet, source_vertices)) &&
        push!(candidates, eliminate_pair(first, facet, coordinate))
    end
  end

  #   (d) two facets involving the fiber coordinate that share a codimension-two face: two floors
  #       give the locus ℓ_i = ℓ_i', two ceilings u_j = u_j', where the floor/ceiling changes
  #       facet (a floor–ceiling pair gives a facet of the target, discarded by the interior test).
  nonorthogonal_facets = [facet for facet in facets if !iszero(facet[index])]
  for first_index in eachindex(nonorthogonal_facets)
    for second_index in (first_index + 1):length(nonorthogonal_facets)
      check_projection_deadline(deadline_epoch)
      first, second = nonorthogonal_facets[first_index], nonorthogonal_facets[second_index]
      facets_adjacent(first, second, source_vertices, ambient_dim(state.polytope)) &&
        push!(candidates, eliminate_pair(first, second, coordinate))
    end
  end
  return filter_projected_walls(candidates, target_vertices; deadline_epoch)
end

"""Visit all `k`-subsets of `1:n`; stop when `visit` returns `false`."""
function visit_combinations(visit, n::Int, k::Int)::Bool
  k < 0 && return true
  k == 0 && return visit(Int[])
  n < k && return true
  chosen = Vector{Int}(undef, k)
  function recurse(start::Int, depth::Int)::Bool
    depth > k && return visit(chosen)
    last = n - (k - depth)
    for value in start:last
      chosen[depth] = value
      recurse(value + 1, depth + 1) || return false
    end
    return true
  end
  return recurse(1, 1)
end

"""
Enumerate exactly every vertex of the subdivision induced by facets and walls.

Every arrangement vertex is the feasible intersection of `d` independent
boundary hyperplanes.  Thus the enumeration below is both elementary and
complete; Oscar/Nemo performs the exact rational linear algebra.
"""
function arrangement_integrality_combinations(
  state::ProjectionState; max_combinations::Union{Nothing,Int}=nothing,
  deadline_epoch::Union{Nothing,Float64}=nothing,
)::ArrangementAudit
  check_projection_deadline(deadline_epoch)
  facets = facet_rows(state.polytope)
  walls = canonical_walls(state.walls)
  hyperplanes = vcat(facets, walls)
  d = ambient_dim(state.polytope)
  total_big = binomial(big(length(hyperplanes)), d)
  total_big > typemax(Int) && throw(OverflowError("too many arrangement subsets"))
  total = Int(total_big)
  max_combinations !== nothing && total > max_combinations &&
    throw(CombinationLimitExceeded(total, max_combinations))

  nonsingular = 0
  feasible = 0
  vertices_seen = Set{Tuple}()
  integral_vertices_seen = Vector{Int}[]
  fractional = nothing
  visited = 0
  coefficients = reduce(vcat, [reshape(row[2:end], 1, :) for row in hyperplanes])
  offsets = [row[1] for row in hyperplanes]

  visit_combinations(length(hyperplanes), d) do indices
    visited += 1
    iszero(visited & 63) && check_projection_deadline(deadline_epoch)
    integer_A = matrix(ZZ, coefficients[indices, :])
    iszero(det(integer_A)) && return true
    nonsingular += 1
    A = matrix(QQ, integer_A)
    b = matrix(QQ, d, 1, QQFieldElem[-offsets[index] for index in indices])
    solution = solve(A, b; side=:right)
    point = QQFieldElem[solution[index, 1] for index in 1:d]
    all(row_value(facet, point) >= 0 for facet in facets) || return true
    feasible += 1
    key = Tuple(point)
    key in vertices_seen && return true
    push!(vertices_seen, key)
    if all(isone(denominator(value)) for value in point)
      push!(integral_vertices_seen, Int.(point))
      return true
    end
    fractional = point
    return false
  end

  sort!(integral_vertices_seen)
  return ArrangementAudit(
    fractional === nothing, total, nonsingular, feasible,
    unique!(integral_vertices_seen), fractional,
  )
end

"""Audit a wall-first prefix and record whether it exhausted every new vertex."""
function arrangement_integrality_prefix(
  state::ProjectionState; max_subsets::Int=50_000,
  deadline_epoch::Union{Nothing,Float64}=nothing,
)
  check_projection_deadline(deadline_epoch)
  max_subsets >= 0 || throw(ArgumentError("max_subsets must be nonnegative"))
  facets = facet_rows(state.polytope)
  walls = canonical_walls(state.walls)
  isempty(walls) && return (
    witness=nothing, complete=true, vertices=integer_vertices(state.polytope),
  )
  # Facet-only intersections are vertices of the (already lattice) target
  # polytope.  Only an intersection involving a carried wall can create a new,
  # fractional arrangement vertex, so spend the prefix budget on those.  Try
  # one-wall intersections first: these commonly detect a fractional bend of
  # a bound and avoid constructing the complete chamber fan.
  hyperplanes = vcat(walls, facets)
  d = ambient_dim(state.polytope)
  coefficients = reduce(vcat, [reshape(row[2:end], 1, :) for row in hyperplanes])
  offsets = [row[1] for row in hyperplanes]
  visited = 0
  witness = nothing
  complete = true
  vertices = Set{Tuple}(
    Tuple(point) for point in integer_vertices(state.polytope)
  )

  for wall_count in 1:min(length(walls), d)
    completed = visit_combinations(length(walls), wall_count) do wall_indices
      visit_combinations(length(facets), d - wall_count) do facet_indices
        visited += 1
        iszero(visited & 63) && check_projection_deadline(deadline_epoch)
        if visited > max_subsets
          complete = false
          return false
        end
        indices = vcat(
          wall_indices, length(walls) .+ facet_indices,
        )
        integer_A = matrix(ZZ, coefficients[indices, :])
        iszero(det(integer_A)) && return true
        A = matrix(QQ, integer_A)
        b = matrix(
          QQ, d, 1, QQFieldElem[-offsets[index] for index in indices],
        )
        solution = solve(A, b; side=:right)
        point = QQFieldElem[solution[index, 1] for index in 1:d]
        all(row_value(facet, point) >= 0 for facet in facets) || return true
        if all(isone(denominator(value)) for value in point)
          push!(vertices, Tuple(Int.(point)))
          return true
        end
        witness = point
        complete = false
        return false
      end
    end
    (!completed || witness !== nothing) && break
  end
  return (
    witness,
    complete,
    vertices=Vector{Int}[
      Int.(collect(point)) for point in sort!(collect(vertices))
    ],
  )
end

"""
Search an initial, deterministic wall-first prefix for a fractional arrangement
vertex. A returned witness is a complete exact obstruction. Absence of a
witness alone makes no claim; `arrangement_integrality` additionally checks
whether the prefix exhausted every wall-containing intersection.
"""
function fractional_arrangement_witness_prefix(
  state::ProjectionState; max_subsets::Int=50_000,
  deadline_epoch::Union{Nothing,Float64}=nothing,
)::Union{Nothing,Vector{QQFieldElem}}
  return arrangement_integrality_prefix(state; max_subsets, deadline_epoch).witness
end

"""
Enumerate arrangement vertices as rays of the exact chamber decomposition of
the homogenized polytope cone. This gives the same vertex set as the subset
audit above without repeatedly solving every hyperplane subset.
"""
function arrangement_integrality(
  state::ProjectionState; max_combinations::Union{Nothing,Int}=nothing,
  deadline_epoch::Union{Nothing,Float64}=nothing,
)::ArrangementAudit
  check_projection_deadline(deadline_epoch)
  facets = facet_rows(state.polytope)
  walls = canonical_walls(state.walls)
  d = ambient_dim(state.polytope)
  total_big = binomial(big(length(facets) + length(walls)), d)
  total_big > typemax(Int) && throw(OverflowError("too many arrangement subsets"))
  total = Int(total_big)

  # With no carried walls the arrangement is just the target polytope.  An
  # integer projection of a lattice polytope is again a lattice polytope, and
  # `integer_vertices` checks that fact directly.  No hyperplane-subset audit
  # is needed, so a combination cap must not discard this exact cheap case.
  if isempty(walls)
    vertices = integer_vertices(state.polytope)
    return ArrangementAudit(true, total, -1, length(vertices), vertices, nothing)
  end

  if total <= 250_000
    max_combinations !== nothing && total > max_combinations &&
      throw(CombinationLimitExceeded(total, max_combinations))
    return arrangement_integrality_combinations(state; max_combinations, deadline_epoch)
  end

  # Large arrangements are usually rejected by a fractional vertex long
  # before their complete chamber fan is needed.  The environment override is
  # useful for exhaustive batch searches: increasing it does more exact cheap
  # screening, while a missed witness still falls through to the same complete
  # polymake audit.  Thus this setting changes running time, never the answer.
  prefix_limit = parse(
    Int, get(ENV, "QTRI_ARRANGEMENT_PREFIX_SUBSETS", "50000"),
  )
  prefix_limit >= 0 || throw(ArgumentError(
    "QTRI_ARRANGEMENT_PREFIX_SUBSETS must be nonnegative",
  ))
  prefix = arrangement_integrality_prefix(
    state; max_subsets=prefix_limit, deadline_epoch,
  )
  prefix.witness === nothing || return ArrangementAudit(
    false, total, -1, -1, Vector{Int}[], prefix.witness,
  )
  prefix.complete && return ArrangementAudit(
    true, total, -1, length(prefix.vertices), prefix.vertices, nothing,
  )

  # A prefix witness is already a complete exact rejection, even when a
  # full positive audit would exceed the configured resource limit.  Apply
  # the cap only after this cheap negative screen has had that opportunity.
  max_combinations !== nothing && total > max_combinations &&
    throw(CombinationLimitExceeded(total, max_combinations))

  facet_matrix = reduce(vcat, [reshape(row, 1, :) for row in facets])
  wall_matrix = reduce(vcat, [reshape(row, 1, :) for row in walls])
  support = cone_from_inequalities(matrix(ZZ, facet_matrix))
  arrangement = Polymake.fan.HyperplaneArrangement(
    ; HYPERPLANES=matrix(ZZ, wall_matrix), SUPPORT=support.pm_cone,
  )
  rays = arrangement.CHAMBER_DECOMPOSITION.RAYS
  check_projection_deadline(deadline_epoch)
  points = Set{Tuple}()
  for row in axes(rays, 1)
    check_projection_deadline(deadline_epoch)
    scale_value = rays[row, 1]
    scale = QQ(numerator(scale_value), denominator(scale_value))
    iszero(scale) && error("a bounded support cone produced a ray at infinity")
    point = Tuple(
      begin
        value = rays[row, coordinate + 1]
        QQ(numerator(value), denominator(value)) / scale
      end for coordinate in 1:d
    )
    push!(points, point)
  end
  ordered = sort!(collect(points))
  integral_vertices_seen = Vector{Int}[]
  fractional = nothing
  for point in ordered
    check_projection_deadline(deadline_epoch)
    if all(isone(denominator(value)) for value in point)
      push!(integral_vertices_seen, Int.(collect(point)))
    elseif fractional === nothing
      fractional = collect(point)
    end
  end
  return ArrangementAudit(
    fractional === nothing, total, -1, length(ordered),
    integral_vertices_seen, fractional,
  )
end

"""Perform and audit one HPPS-admissible coordinate deletion."""
function project_state(
  state::ProjectionState, coordinate::Int;
  max_combinations::Union{Nothing,Int}=nothing,
  deadline_epoch::Union{Nothing,Float64}=nothing,
)
  check_projection_deadline(deadline_epoch)
  coordinate in valid_projection_coordinates(state) ||
    throw(ArgumentError("coordinate $coordinate is not HPPS-admissible"))
  target_polytope = project_polytope(state.polytope, coordinate; deadline_epoch)
  target_walls = push_forward_walls(
    state, target_polytope, coordinate; deadline_epoch,
  )
  target = ProjectionState(target_polytope, target_walls)
  return target, arrangement_integrality(target; max_combinations, deadline_epoch)
end

"""The original coordinate system, constructed without enumerating vertices."""
function input_normalization_candidate(P::Polyhedron)
  d = ambient_dim(P)
  identity_map = [Int(row == column) for row in 1:d, column in 1:d]
  return (
    kind=:input, map=identity_map, state=ProjectionState(P, IntRow[]),
    root_coordinates=nothing,
  )
end

function canonical_projection_direction(direction)::Vector{Int}
  result = Int.(direction)
  any(!iszero, result) || throw(ArgumentError("a projection direction is zero"))
  common = foldl(gcd, abs.(result); init=0)
  common == 1 || throw(ArgumentError("a projection direction is not primitive"))
  first_nonzero = findfirst(!iszero, result)
  result[first_nonzero] < 0 && (result .*= -1)
  return result
end

"""
    admissible_projection_directions(state)

Enumerate, up to sign, every primitive lattice direction `v` satisfying the
HPPS integral-bound condition `|a*v| <= 1` for every facet and carried-wall
normal `a`. The direction polytope is bounded because the facet normals of a
bounded full-dimensional polytope span the dual space.
"""
function admissible_projection_directions(state::ProjectionState)::Vector{Vector{Int}}
  normals = [
    row[2:end] for row in vcat(
      facet_rows(state.polytope), canonical_walls(state.walls),
    )
  ]
  direction_rows = IntRow[]
  for normal in normals
    push!(direction_rows, vcat(1, normal))
    push!(direction_rows, vcat(1, -normal))
  end
  direction_polytope = polyhedron_from_rows(direction_rows)
  directions = Set{Tuple}()
  for point in lattice_points(direction_polytope)
    direction = Int.(point)
    any(!iszero, direction) || continue
    foldl(gcd, abs.(direction); init=0) == 1 || continue
    push!(directions, Tuple(canonical_projection_direction(direction)))
  end
  return [collect(direction) for direction in sort!(collect(directions))]
end

"""A unimodular coordinate map sending a primitive direction to `e_1`."""
function direction_normalization_map(direction)::Matrix{Int}
  vector = canonical_projection_direction(direction)
  d = length(vector)
  map = identity_matrix(d)
  pivot = findfirst(!iszero, vector)
  if pivot != 1
    map[[1, pivot], :] = map[[pivot, 1], :]
    vector[1], vector[pivot] = vector[pivot], vector[1]
  end
  for index in 2:d
    iszero(vector[index]) && continue
    first_value, second_value = vector[1], vector[index]
    common, first_coefficient, second_coefficient = gcdx(
      first_value, second_value,
    )
    first_row = copy(@view map[1, :])
    second_row = copy(@view map[index, :])
    map[1, :] = first_coefficient .* first_row .+
                second_coefficient .* second_row
    map[index, :] = (-div(second_value, common)) .* first_row .+
                    div(first_value, common) .* second_row
    vector[1], vector[index] = common, 0
  end
  vector[1] == -1 && begin
    map[1, :] .*= -1
    vector[1] = 1
  end
  vector == vcat(1, zeros(Int, d - 1)) ||
    error("failed to complete a primitive direction unimodularly")
  map * canonical_projection_direction(direction) == vector ||
    error("direction normalization has the wrong kernel coordinate")
  abs(Int(det(matrix(ZZ, map)))) == 1 ||
    error("direction normalization is not unimodular")
  return map
end

"""Apply a unimodular coordinate change to a polytope and its carried walls."""
function transform_projection_state(
  state::ProjectionState, map::Matrix{Int},
)::ProjectionState
  d = ambient_dim(state.polytope)
  size(map) == (d, d) || throw(DimensionMismatch("wrong state-map size"))
  inverse = integer_inverse(map)
  transformed_walls = IntRow[]
  for wall in canonical_walls(state.walls)
    coefficients = [
      sum(wall[index + 1] * inverse[index, coordinate] for index in 1:d)
      for coordinate in 1:d
    ]
    push!(transformed_walls, vcat(wall[1], coefficients))
  end
  return ProjectionState(
    transform_polytope(state.polytope, map),
    canonical_walls(transformed_walls),
  )
end

function represented_projection_directions(candidates)
  result = Set{Tuple}()
  for candidate in candidates
    inverse = integer_inverse(candidate.map)
    for coordinate in axes(inverse, 2)
      direction = collect(@view inverse[:, coordinate])
      push!(result, Tuple(canonical_projection_direction(direction)))
    end
  end
  return result
end

function facet_basis_coordinate_score(
  facets::Vector{IntRow}, inverse::Matrix{Int},
)
  d = size(inverse, 1)
  column_scores = Tuple{Int,Int,Int}[]
  for coordinate in 1:d
    positive = 0
    negative = 0
    support = 0
    admissible = true
    for row in facets
      value = sum(row[source + 1] * inverse[source, coordinate] for source in 1:d)
      if abs(value) > 1
        admissible = false
        break
      end
      positive += value == 1
      negative += value == -1
      support += !iszero(value)
    end
    admissible || continue
    # Equal-sign bounds produce the first push-forward comparison walls.
    comparisons = div(positive * (positive - 1), 2) +
                  div(negative * (negative - 1), 2)
    push!(column_scores, (comparisons, support, coordinate))
  end
  sort!(column_scores)
  return column_scores
end

"""
    facet_matroid_normalization_candidates(P; ...)

Enumerate nonlocal arithmetic bases of the primitive facet-normal
configuration. A selected row basis `W` defines coordinates `y=-W*x`.
It is retained when at least one inverse column has every transformed facet
coefficient in `0`, `1`, or `-1`; those HPPS-admissible coordinates are put
first and ranked by the size of their predicted first comparison arrangement.
This permits useful partial bases outside the facet-unimodular cases.

For a quiver-flow presentation these are the cographic bases: the selected
facets are the complement of a spanning tree and the inverse columns are the
fundamental-cycle basis. In that special case every coordinate is admissible.
No graph presentation is assumed or trusted by this routine; the determinant
and coefficient conditions are checked directly.
"""
function facet_matroid_normalization_candidates(
  P::Polyhedron;
  max_candidates::Union{Nothing,Int}=256,
  max_basis_combinations::Union{Nothing,Int}=2_000_000,
)
  max_candidates === nothing || max_candidates > 0 ||
    throw(ArgumentError("max_candidates must be positive or nothing"))
  max_basis_combinations === nothing || max_basis_combinations > 0 ||
    throw(ArgumentError("max_basis_combinations must be positive or nothing"))
  facets = facet_rows(P)
  d = ambient_dim(P)
  vertex_bases = Set{Tuple}()
  for vertex in integer_vertices(P)
    active = findall(row -> iszero(row_value(row, vertex)), facets)
    length(active) == d && push!(vertex_bases, Tuple(active))
  end
  total_big = binomial(big(length(facets)), d)
  total_big > typemax(Int) && throw(OverflowError("too many facet-basis subsets"))
  total = Int(total_big)
  visit_limit = max_basis_combinations === nothing ? total :
                min(total, max_basis_combinations)
  tested = Ref(0)
  records = Any[]
  visit_combinations(length(facets), d) do indices
    tested[] += 1
    tested[] > visit_limit && return false
    Tuple(indices) in vertex_bases && return true
    basis = reduce(vcat, [reshape(facets[index][2:end], 1, :) for index in indices])
    abs(det(matrix(ZZ, basis))) == 1 || return true
    map = -Matrix{Int}(basis)
    inverse = integer_inverse(map)
    column_scores = facet_basis_coordinate_score(facets, inverse)
    isempty(column_scores) && return true

    # Put coordinates with the smallest predicted first-step wall arrangement
    # first, followed by the currently inadmissible coordinates. The quotient
    # search may make one of the latter admissible at a later step.
    admissible = last.(column_scores)
    order = vcat(admissible, setdiff(collect(1:d), admissible))
    ordered_map = map[order, :]
    ordered_scores = [(score[1], score[2]) for score in column_scores]
    push!(records, (
      map=ordered_map,
      facet_basis_indices=copy(indices),
      admissible_coordinates=length(admissible),
      score=(-length(admissible), sum(first, ordered_scores),
             sum(last, ordered_scores), Tuple(indices)),
    ))
    return true
  end
  sort!(records; by=record -> record.score)
  eligible_candidate_count = length(records)
  if max_candidates !== nothing && length(records) > max_candidates
    resize!(records, max_candidates)
  end
  candidates = Any[]
  for record in records
    state = ProjectionState(transform_polytope(P, record.map), IntRow[])
    valid_projection_coordinates(state) ==
      collect(1:record.admissible_coordinates) ||
      error("an audited facet-matroid basis lost HPPS admissibility")
    push!(candidates, (
      kind=:facet_matroid,
      map=record.map,
      state,
      root_coordinates=nothing,
      facet_basis_indices=record.facet_basis_indices,
      admissible_coordinates=record.admissible_coordinates,
      score=record.score,
    ))
  end
  return (
    candidates,
    eligible_candidate_count,
    tested_combinations=min(tested[], visit_limit),
    total_combinations=total,
    combination_cap_reached=visit_limit < total,
  )
end

"""
Identity and smooth-vertex unimodular coordinate systems, deterministically.

When `candidate_vertices` is supplied, only those verified vertices are used.
This permits a caller with an independently verified automorphism action to
retain one representative from each vertex orbit.
"""
function normalization_candidates(
  P::Polyhedron; candidate_vertices::Union{Nothing,Vector{Vector{Int}}}=nothing,
  include_admissible_directions::Bool=false,
  candidate_directions::Union{Nothing,Vector{Vector{Int}}}=nothing,
  include_facet_matroid_bases::Bool=false,
  max_facet_matroid_bases::Union{Nothing,Int}=256,
  max_facet_basis_combinations::Union{Nothing,Int}=2_000_000,
)
  input = input_normalization_candidate(P)
  # Direction candidates restrict their first search step to coordinate 1,
  # while input and smooth-vertex candidates have no such restriction.
  result = Any[input]
  identity_map = input.map
  d = ambient_dim(P)
  seen = Set{Tuple}([Tuple(vec(identity_map))])
  facets = facet_rows(P)
  all_vertices = integer_vertices(P)
  selected_vertices = if candidate_vertices === nothing
    all_vertices
  else
    candidates = sort!(unique!(deepcopy(candidate_vertices)))
    vertex_set = Set(Tuple(vertex) for vertex in all_vertices)
    all(Tuple(vertex) in vertex_set for vertex in candidates) ||
      throw(ArgumentError("a normalization candidate is not a vertex"))
    candidates
  end
  for vertex in selected_vertices
    active = [row for row in facets if iszero(row_value(row, vertex))]
    length(active) == d || continue
    normals = reduce(vcat, [reshape(row[2:end], 1, :) for row in active])
    abs(det(matrix(ZZ, normals))) == 1 || continue
    map = -Matrix{Int}(normals)
    key = Tuple(vec(map))
    key in seen && continue
    push!(seen, key)
    transformed = transform_polytope(P, map)
    push!(result, (kind=:smooth_vertex, map=map,
                   state=ProjectionState(transformed, IntRow[]),
                   root_coordinates=nothing))
  end
  if include_admissible_directions
    directions = candidate_directions === nothing ?
      admissible_projection_directions(ProjectionState(P, IntRow[])) :
      sort!(unique!([canonical_projection_direction(direction)
                     for direction in candidate_directions]))
    represented = represented_projection_directions(result)
    for direction in directions
      key = Tuple(direction)
      key in represented && continue
      map = direction_normalization_map(direction)
      transformed = transform_polytope(P, map)
      state = ProjectionState(transformed, IntRow[])
      1 in valid_projection_coordinates(state) ||
        throw(ArgumentError("a supplied direction is not HPPS-admissible"))
      push!(result, (
        kind=:admissible_direction, map, state, root_coordinates=[1],
      ))
      push!(represented, key)
    end
  end
  if include_facet_matroid_bases
    audit = facet_matroid_normalization_candidates(
      P;
      max_candidates=max_facet_matroid_bases,
      max_basis_combinations=max_facet_basis_combinations,
    )
    for candidate in audit.candidates
      key = Tuple(vec(candidate.map))
      key in seen && continue
      push!(seen, key)
      push!(result, candidate)
    end
  end
  return result
end
