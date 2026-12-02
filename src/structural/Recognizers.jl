# The structural recognizers.  Each one looks only at the exact facet system `b_i + ⟨a_i, x⟩ ≥ 0`
# (constants `b_i` rational, normals `a_i` integral and primitive), never at vertices or lattice
# points, and returns the smaller system(s) the construction reduces to together with a small
# `witness` that lets `Verification.jl` rerun the same recognizer deterministically.  The one
# exception is `recognize_simplex_fibers`, which may ask Oscar one bounded question.

"""The primitive integer generator of a one-dimensional kernel of `rows`, or `nothing` when the
kernel has another dimension.  Used by the interval-product recognizer: the direction annihilated
by every facet normal other than the two opposite ones."""
function rank_one_integer_kernel(rows::Matrix{Int}, dimension::Int)
  work = QQBig.(rows)
  pivot_columns = Int[]
  pivot_row = 1
  for column in 1:dimension
    pivot = findfirst(row -> work[row, column] != 0, pivot_row:size(work, 1))
    pivot === nothing && continue
    pivot += pivot_row - 1
    work[pivot_row, :], work[pivot, :] = copy(work[pivot, :]), copy(work[pivot_row, :])
    work[pivot_row, :] ./= work[pivot_row, column]
    for row in 1:size(work, 1)
      row == pivot_row && continue
      work[row, column] == 0 && continue
      work[row, :] .-= work[row, column] .* work[pivot_row, :]
    end
    push!(pivot_columns, column)
    pivot_row += 1
    pivot_row > size(work, 1) && break
  end
  free = setdiff(1:dimension, pivot_columns)
  length(free) == 1 || return nothing
  vector = zeros(QQBig, dimension); vector[only(free)] = 1
  for (row, column) in enumerate(pivot_columns)
    vector[column] = -work[row, only(free)]
  end
  return primitive_integer_vector(vector)
end

"""Recognize an exact lattice splitting `Q × [-1,1]`."""
function recognize_interval_product(system::FacetSystem)
  all(denominator(c) == 1 for c in system.constants) || return nothing
  d = dimension(system)
  for first in 1:nfacets(system)-1, second in first+1:nfacets(system)
    system.constants[first] == system.constants[second] == 1 || continue
    system.normals[first, :] == -system.normals[second, :] || continue
    sides = setdiff(1:nfacets(system), [first, second])
    direction = rank_one_integer_kernel(system.normals[sides, :], d)
    direction === nothing && continue
    pairing = dot(system.normals[first, :], direction)
    abs(pairing) == 1 || continue
    pairing < 0 && (direction .*= -1)
    map = QT.direction_normalization_map(direction)
    inverse = integer_inverse(map)
    transformed = system.normals * inverse
    all(iszero, transformed[sides, 1]) || error("interval kernel replay failed")
    base = canonical_system(system.constants[sides], transformed[sides, 2:end])
    return (
      base=base,
      witness=Dict{String,Any}(
        "upper_facet" => first, "lower_facet" => second,
        "primitive_direction" => direction,
        "normalization" => [collect(row) for row in eachrow(map)],
      ),
    )
  end
  return nothing
end

"""Connected components of the coordinates under "appear in a common facet normal" (union–find).
More than one component means the facet matrix is block-diagonal after reordering, i.e. the
polytope is a Cartesian product of the coordinate blocks.  Every coordinate must occur."""
function coordinate_components(system::FacetSystem)
  d = dimension(system); parent = collect(1:d); used = falses(d)
  function root(value)
    while parent[value] != value
      parent[value] = parent[parent[value]]; value = parent[value]
    end
    value
  end
  unite(first, second) = begin
    a, b = root(first), root(second); a == b || (parent[b] = a)
  end
  for row in 1:nfacets(system)
    support = findall(!iszero, system.normals[row, :])
    used[support] .= true
    for coordinate in support[2:end]
      unite(support[1], coordinate)
    end
  end
  all(used) || return Vector{Vector{Int}}()
  groups = Dict{Int,Vector{Int}}()
  for coordinate in 1:d
    push!(get!(groups, root(coordinate), Int[]), coordinate)
  end
  return sort!(collect(values(groups)); by=first)
end

"""Recognize a Cartesian product from disconnected facet supports."""
function recognize_cartesian_product(system::FacetSystem)
  components = coordinate_components(system)
  length(components) > 1 || return nothing
  factors = FacetSystem[]
  row_blocks = Vector{Vector{Int}}()
  for component in components
    rows = [row for row in 1:nfacets(system)
            if any(!iszero, system.normals[row, component])]
    all(count(!iszero, system.normals[row, setdiff(1:dimension(system), component)]) == 0
        for row in rows) || return nothing
    push!(row_blocks, rows)
    push!(factors, restrict_system(system, component, rows))
  end
  sort!(reduce(vcat, row_blocks)) == collect(1:nfacets(system)) || return nothing
  return (
    factors=factors,
    witness=Dict{String,Any}(
      "coordinate_blocks" => components, "row_blocks" => row_blocks,
    ),
  )
end

"""Delete one coordinate bounded by exactly two integral unit inequalities."""
function unit_coordinate_projection(system::FacetSystem, coordinate::Int)
  supported = findall(!iszero, system.normals[:, coordinate])
  length(supported) == 2 || return nothing
  values = system.normals[supported, coordinate]
  sort(values) == [-1, 1] || return nothing
  all(denominator(system.constants[row]) == 1 for row in supported) || return nothing
  negative = supported[findfirst(==(-1), values)]
  positive = supported[findfirst(==(1), values)]
  rows = setdiff(1:nfacets(system), supported)
  normals = system.normals[rows, setdiff(1:dimension(system), coordinate)]
  constants = copy(system.constants[rows])
  combined = system.normals[negative, :] + system.normals[positive, :]
  push!(constants, system.constants[negative] + system.constants[positive])
  normals = vcat(normals, reshape(combined[setdiff(1:length(combined), [coordinate])], 1, :))
  target = canonical_system(constants, normals)
  return (
    target=target,
    witness=Dict{String,Any}(
      "coordinate" => coordinate, "negative_facet" => negative,
      "positive_facet" => positive, "target_digest" => system_digest(target),
    ),
  )
end

# Classification of a base or factor.  A base is labelled `:smooth_reflexive` only when the
# parent was, and the base's canonical system has every constant equal to one (a distance-one
# presentation of a reflexive polytope).  That label is what allows a `known_smooth_reflexive_base`
# leaf below the cutoff; anything else is `:unknown` and must be proved by a further construction
# or a projection certificate.  `verify(...; audit_source_classification=true)` has Oscar
# independently confirm smoothness of a labelled root.
function child_class_after_unit_projection(source_class, target)
  source_class == :smooth_reflexive && all_unit_constants(target) ?
    :smooth_reflexive : :unknown
end

"""The classification a child must carry for the replay to accept it (see above)."""
expected_child_class(parent_class, target) =
  parent_class == :smooth_reflexive && all_unit_constants(target) ?
  :smooth_reflexive : :unknown

"""Row indices of a maximal independent set of facet normals, in order of first appearance."""
function independent_normal_basis(system::FacetSystem)
  selected = Int[]
  current_rank = 0
  for row in 1:nfacets(system)
    candidate = [selected; row]
    candidate_rank = rank(matrix(QQ, system.normals[candidate, :]))
    candidate_rank > current_rank || continue
    push!(selected, row); current_rank = candidate_rank
    current_rank == dimension(system) && return selected
  end
  return nothing
end

"""Enumerate every integral direction pairing nontrivially with two facets.

For an independent normal basis `B`, such a direction is a column of
`B^-1` or a difference of two columns.  This is the complete small candidate
set used by the historical arbitrary-direction unit-chimney search.
"""
function unit_chimney_directions(system::FacetSystem)
  d = dimension(system)
  basis_rows = independent_normal_basis(system)
  basis_rows === nothing && return Vector{Vector{Int}}()
  inverse = inv(matrix(QQ, system.normals[basis_rows, :]))
  columns = [[inverse[i, j] for i in 1:d] for j in 1:d]
  candidates = copy(columns)
  append!(candidates, [[columns[i][k] - columns[j][k] for k in 1:d]
                       for i in 1:d-1 for j in i+1:d])
  answers = Set{Tuple{Vararg{Int}}}()
  for candidate in candidates
    all(isone(denominator(value)) for value in candidate) || continue
    direction = Int.(candidate)
    any(!iszero, direction) || continue
    first_nonzero = findfirst(!iszero, direction)
    direction[first_nonzero] < 0 && (direction .*= -1)
    pairings = system.normals * direction
    support = findall(!iszero, pairings)
    length(support) == 2 || continue
    sort(pairings[support]) == [-1, 1] || continue
    all(denominator(system.constants[row]) == 1 for row in support) || continue
    push!(answers, Tuple(direction))
  end
  return [collect(direction) for direction in sort!(collect(answers))]
end

"""A unit chimney along a non-coordinate primitive `direction`: change coordinates unimodularly so
that the direction becomes `e₁` (`direction_normalization_map`), then apply
`unit_coordinate_projection` to coordinate 1.  The witness records both steps."""
function unit_direction_projection(system::FacetSystem, direction::Vector{Int})
  map = QT.direction_normalization_map(direction)
  inverse = integer_inverse(map)
  normalized = canonical_system(system.constants, system.normals * inverse)
  reduction = unit_coordinate_projection(normalized, 1)
  reduction === nothing && return nothing
  return (
    target=reduction.target,
    witness=Dict{String,Any}(
      "primitive_direction" => direction,
      "normalization" => [collect(row) for row in eachrow(map)],
      "normalized_step" => reduction.witness,
      "target_digest" => system_digest(reduction.target),
    ),
  )
end

"""Exact rational solution of a square linear system, or `nothing` when singular."""
function solve_square_rational(coefficients::Matrix{Int}, target::Vector{Int})
  n = length(target)
  size(coefficients) == (n, n) || return nothing
  work = hcat(QQBig.(coefficients), QQBig.(target))
  for column in 1:n
    pivot = findfirst(row -> work[row, column] != 0, column:n)
    pivot === nothing && return nothing
    pivot += column - 1
    work[column, :], work[pivot, :] = copy(work[pivot, :]), copy(work[column, :])
    work[column, :] ./= work[column, column]
    for row in 1:n
      row == column && continue
      work[row, column] == 0 && continue
      work[row, :] .-= work[row, column] .* work[column, :]
    end
  end
  return work[:, end]
end

"""A Farkas-type witness that `constant + ⟨normal, x⟩ > 0` holds strictly on the polytope `side`:
`d` of its facet normals with nonnegative weights summing to `normal`, whose weighted constants
stay strictly below `constant`.  Searched exhaustively over `d`-subsets; `nothing` if none."""
function strict_redundancy_dual(side::FacetSystem, constant::QQBig, normal::Vector{Int})
  d = dimension(side)
  chosen = zeros(Int, d)
  function search(start::Int, depth::Int)
    if depth > d
      indices = collect(chosen)
      weights = solve_square_rational(
        Matrix(transpose(side.normals[indices, :])), normal,
      )
      weights === nothing && return nothing
      all(>=(0), weights) || return nothing
      slack = constant - sum(weights[i] * side.constants[indices[i]] for i in 1:d)
      slack > 0 || return nothing
      return (indices=indices, weights=weights, slack=slack)
    end
    final = nfacets(side) - (d - depth)
    for index in start:final
      chosen[depth] = index
      answer = search(index + 1, depth + 1)
      answer === nothing || return answer
    end
    return nothing
  end
  return nfacets(side) >= d ? search(1, 1) : nothing
end

"""Is the simplex-gap inequality strictly redundant on `side`?  First by the small conical witness
above; failing that, by asking Oscar for the vertices of `side` and testing each (exact)."""
function strict_simplex_gap(side::FacetSystem, constant::QQBig, normal::Vector{Int})
  if all(iszero, normal)
    return constant > 0
  end
  strict_redundancy_dual(side, constant, normal) === nothing || return true
  # Completeness fallback for presentations whose strict inequality has no
  # small conical certificate.  This is reached only after a sparse positive
  # simplex-fiber pattern has already been found.
  P = oscar_polytope(side)
  is_bounded(P) || return false
  for vertex in vertices(P)
    constant + sum(normal[i] * QQBig(BigInt(numerator(vertex[i])), BigInt(denominator(vertex[i])))
                   for i in eachindex(normal)) > 0 ||
      return false
  end
  return true
end

"""Recognize the distinguished-coordinate unimodular-simplex fiber of the audit.

Only the rare positive candidate invokes Oscar, and then solely to check that
the combined simplex-gap inequality is strictly redundant on the smaller
side polytope.
"""
function recognize_simplex_fibers(
  system::FacetSystem;
  vertices::Union{Nothing,Matrix{Int}}=nothing,
)
  d = dimension(system)
  vertices === nothing || size(vertices, 2) == d ||
    throw(DimensionMismatch("source vertices have the wrong dimension"))
  distinguished = Dict{Int,Int}()
  for coordinate in 1:d
    target = -Matrix{Int}(I, d, d)[coordinate, :]
    matches = findall(row -> system.normals[row, :] == target, 1:nfacets(system))
    length(matches) == 1 || return NamedTuple[]
    distinguished[coordinate] = only(matches)
  end
  distinguished_rows = Set(values(distinguished))
  other_rows = [row for row in 1:nfacets(system) if row ∉ distinguished_rows]
  answers = NamedTuple[]
  for exceptional in other_rows
    exclusive = [coordinate for coordinate in 1:d
      if system.normals[exceptional, coordinate] == 1 &&
         all(system.normals[row, coordinate] == 0 for row in other_rows if row != exceptional)]
    for rank in min(d - 1, length(exclusive)):-1:2
      for mask in 0:(1 << length(exclusive))-1
        count_ones(mask) == rank || continue
        fiber = [exclusive[i] for i in eachindex(exclusive) if mask & (1 << (i - 1)) != 0]
        quotient = setdiff(1:d, fiber)
        exceptional_rows = [distinguished[c] for c in fiber]
        push!(exceptional_rows, exceptional)
        all(denominator(system.constants[row]) == 1 for row in exceptional_rows) ||
          continue
        side_rows = setdiff(1:nfacets(system), exceptional_rows)
        side = restrict_system(system, quotient, side_rows)
        gap_constant = sum(system.constants[exceptional_rows])
        gap_normal = vec(sum(system.normals[exceptional_rows, quotient]; dims=1))
        if vertices === nothing
          strict_simplex_gap(side, gap_constant, gap_normal) || continue
        else
          common_vertex = any(
            all(system.constants[row] + dot(system.normals[row, :], vertex) == 0
                for row in exceptional_rows)
            for vertex in eachrow(vertices)
          )
          common_vertex && continue
        end
        push!(answers, (
          base=side,
          witness=Dict{String,Any}(
            "fiber_coordinates" => fiber, "quotient_coordinates" => quotient,
            "exceptional_facets" => exceptional_rows,
            "gap_constant" => string(gap_constant), "gap_normal" => gap_normal,
            "base_digest" => system_digest(side),
            "source_vertices" => vertices === nothing ? nothing :
                                 [collect(vertex) for vertex in eachrow(vertices)],
          ),
        ))
      end
    end
  end
  return answers
end

"""List fast structural identifications without asserting that their bases work."""
function recognize(system::FacetSystem; exhaustive_type_a::Bool=true)
  answers = Dict{Symbol,Any}()
  type_a = recognize_type_a(system; exhaustive=exhaustive_type_a)
  type_a === nothing || (answers[:type_a] = type_a)
  interval = recognize_interval_product(system)
  interval === nothing || (answers[:interval_product] = interval)
  product = recognize_cartesian_product(system)
  product === nothing || (answers[:cartesian_product] = product)
  coordinates = [coordinate for coordinate in 1:dimension(system)
                 if unit_coordinate_projection(system, coordinate) !== nothing]
  isempty(coordinates) || (answers[:unit_chimney] = coordinates)
  simplex = recognize_simplex_fibers(system)
  isempty(simplex) || (answers[:simplex_fiber] = simplex)
  directions = unit_chimney_directions(system)
  isempty(directions) || (answers[:unit_chimney_direction] = directions)
  return answers
end
