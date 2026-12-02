"""
    lattice_polytope(facets)

Construct a rational Oscar polytope from facet rows
`[b, a₁, …, a_d]`, interpreted as `b + a⋅x ≥ 0`.
"""
function lattice_polytope(facets::AbstractVector{<:AbstractVector{<:Integer}})
  isempty(facets) && throw(ArgumentError("at least one facet is required"))
  d = length(first(facets)) - 1
  d > 0 || throw(ArgumentError("the ambient dimension must be positive"))
  all(length(row) == d + 1 for row in facets) ||
    throw(ArgumentError("facet rows have inconsistent lengths"))
  canonical = [primitive_row(row) for row in facets]
  length(unique(canonical)) == length(canonical) ||
    throw(ArgumentError("duplicate facet rows"))
  rows = reduce(vcat, [reshape(Int.(row), 1, :) for row in canonical])
  P = polyhedron(QQ, -rows[:, 2:end], rows[:, 1])
  validate_lattice_polytope(P)
  sort(canonical) == facet_rows(P) ||
    throw(ArgumentError("every input inequality must define a facet"))
  return P
end

"""Check the hypotheses common to every proof path."""
function validate_lattice_polytope(P::Polyhedron)
  is_bounded(P) || throw(ArgumentError("the input polyhedron is not bounded"))
  is_fulldimensional(P) ||
    throw(ArgumentError("the input polytope is not full-dimensional"))
  is_lattice_polytope(P) ||
    throw(ArgumentError("the input polytope has a nonintegral vertex"))
  ambient_dim(P) > 0 || throw(ArgumentError("dimension zero is not supported"))
  return P
end

"""Make an integer row primitive; orient hyperplanes canonically."""
function primitive_row(row; hyperplane::Bool=false)::IntRow
  qrow = QQFieldElem[QQ(value) for value in row]
  scale = foldl(lcm, (Int(denominator(value)) for value in qrow); init=1)
  integers = [Int(numerator(value * scale)) for value in qrow]
  common = foldl(gcd, abs.(integers); init=0)
  common == 0 && throw(ArgumentError("zero row"))
  integers .÷= common
  if hyperplane
    first_nonzero = findfirst(!iszero, integers)
    integers[first_nonzero] < 0 && (integers .*= -1)
  end
  return integers
end

"""Return the irredundant Oscar facets in the convention `b + a⋅x ≥ 0`."""
function facet_rows(P::Polyhedron)::Vector{IntRow}
  result = IntRow[]
  for inequality in facets(Pair, P)
    A, b = inequality
    push!(result, primitive_row(vcat(b, -vec(A))))
  end
  sort!(unique!(result))
  return result
end

"""Construct an Oscar polyhedron from rows `b + a⋅x ≥ 0`."""
function polyhedron_from_rows(rows::Vector{IntRow})
  isempty(rows) && throw(ArgumentError("empty inequality system"))
  data = reduce(vcat, [reshape(row, 1, :) for row in rows])
  return polyhedron(QQ, -data[:, 2:end], data[:, 1])
end

function integer_vertices(P::Polyhedron)::Vector{Vector{Int}}
  result = Vector{Int}[]
  for point in vertices(P)
    all(isone(denominator(value)) for value in point) ||
      throw(ArgumentError("a projected state has a nonintegral vertex"))
    push!(result, Int.(point))
  end
  sort!(result)
  return unique!(result)
end

function sorted_lattice_points(P::Polyhedron)::Matrix{Int}
  points = [Int.(point) for point in lattice_points(P)]
  sort!(points)
  isempty(points) && return Matrix{Int}(undef, 0, ambient_dim(P))
  return reduce(vcat, [reshape(point, 1, :) for point in points])
end

function canonical_walls(walls)::Vector{IntRow}
  result = [primitive_row(wall; hyperplane=true) for wall in walls if any(!iszero, wall)]
  sort!(unique!(result))
  return result
end

function snapshot(state::ProjectionState)::StateSnapshot
  return StateSnapshot(
    facet_rows(state.polytope), integer_vertices(state.polytope),
    canonical_walls(state.walls),
  )
end

function state_from_snapshot(data::StateSnapshot)::ProjectionState
  P = lattice_polytope(data.facets)
  integer_vertices(P) == data.vertices ||
    throw(ArgumentError("snapshot facets and vertices disagree"))
  return ProjectionState(P, canonical_walls(data.walls))
end

row_value(row, point) = row[1] + sum(row[i + 1] * point[i] for i in eachindex(point))

function affine_dimension(points)::Int
  length(points) <= 1 && return 0
  base = first(points)
  differences = [QQ(points[i][j] - base[j]) for i in 2:length(points), j in eachindex(base)]
  return rank(matrix(QQ, differences))
end

function transform_polytope(P::Polyhedron, map::Matrix{Int})
  d = ambient_dim(P)
  if size(map) == (d, d) &&
     all(map[row, column] == (row == column) for row in 1:d, column in 1:d)
    return P
  end
  if size(map) == (d, d)
    inverse = integer_inverse(map)
    transformed_rows = IntRow[]
    for row in facet_rows(P)
      coefficients = [
        sum(row[index + 1] * inverse[index, coordinate] for index in 1:d)
        for coordinate in 1:d
      ]
      push!(transformed_rows, vcat(row[1], coefficients))
    end
    return polyhedron_from_rows(transformed_rows)
  end
  V = matrix(QQ, vertices(P))
  transformed = V * transpose(matrix(QQ, map))
  return convex_hull(transformed)
end

function integer_inverse(map::Matrix{Int})::Matrix{Int}
  inverse = inv(matrix(QQ, map))
  all(isone(denominator(value)) for value in inverse) ||
    throw(ArgumentError("matrix is not unimodular"))
  return [Int(inverse[row, column])
          for row in 1:nrows(inverse), column in 1:ncols(inverse)]
end
