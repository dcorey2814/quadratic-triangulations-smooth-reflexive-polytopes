"""Construct a canonical exact facet system from homogeneous rows."""
function facet_system(rows::AbstractMatrix{<:Integer})
  size(rows, 2) >= 2 || throw(ArgumentError("facet rows must contain b and a"))
  return canonical_system(QQBig.(rows[:, 1]), Matrix{Int}(rows[:, 2:end]))
end

function facet_system(rows::AbstractVector{<:AbstractVector{<:Integer}})
  isempty(rows) && throw(ArgumentError("at least one row is required"))
  width = length(first(rows))
  all(length(row) == width for row in rows) || throw(ArgumentError("ragged rows"))
  return facet_system(reduce(vcat, [reshape(Int.(row), 1, :) for row in rows]))
end

"""Read Oscar's irredundant facets without recomputing an H-representation."""
function facet_system(polytope::Polyhedron)
  rows = Vector{Vector{QQFieldElem}}()
  for inequality in facets(Pair, polytope)
    A, b = inequality
    push!(rows, vcat(b, -vec(A)))
  end
  scale_row(row) = begin
    scale = foldl(lcm, (BigInt(denominator(x)) for x in row); init=big(1))
    values = BigInt[numerator(x * scale) for x in row]
    common = foldl(gcd, abs.(values); init=big(0))
    values .÷= common
    all(x -> typemin(Int) <= x <= typemax(Int), values) ||
      throw(OverflowError("facet coefficient exceeds Int"))
    Int.(values)
  end
  return facet_system(scale_row.(rows))
end

"""Normalize spatial normals and retain the strongest oriented parallel row."""
function canonical_system(constants, normals)
  strongest = Dict{Tuple{Vararg{Int}},QQBig}()
  for row in axes(normals, 1)
    normal = Int.(normals[row, :])
    any(!iszero, normal) || begin
      QQBig(constants[row]) < 0 && throw(ArgumentError("infeasible constant inequality"))
      continue
    end
    divisor = foldl(gcd, abs.(normal); init=0)
    primitive = Tuple(normal .÷ divisor)
    constant = QQBig(constants[row]) / divisor
    strongest[primitive] = min(constant, get(strongest, primitive, constant))
  end
  keys_sorted = sort!(collect(keys(strongest)))
  A = reduce(vcat, [reshape(collect(key), 1, :) for key in keys_sorted])
  return FacetSystem([strongest[key] for key in keys_sorted], A)
end

function homogeneous_rows(system::FacetSystem)
  return [[system.constants[i]; QQBig.(system.normals[i, :])]
          for i in 1:nfacets(system)]
end

function system_digest(system::FacetSystem)
  io = IOBuffer()
  for i in 1:nfacets(system)
    c = system.constants[i]
    print(io, numerator(c), '/', denominator(c))
    for value in system.normals[i, :]
      print(io, ' ', value)
    end
    write(io, '\n')
  end
  return bytes2hex(sha256(take!(io)))
end

function oscar_polytope(system::FacetSystem)
  constants = QQ.(system.constants)
  polyhedron(QQ, -system.normals, constants)
end

function integral_oscar_polytope(system::FacetSystem)
  P = oscar_polytope(system)
  is_bounded(P) || throw(ArgumentError("inequality system is unbounded"))
  is_fulldimensional(P) || throw(ArgumentError("inequality system is not full-dimensional"))
  is_lattice_polytope(P) || throw(ArgumentError("polytope has a nonintegral vertex"))
  return P
end

all_unit_constants(system::FacetSystem) = all(==(1), system.constants)

function matrix_determinant(matrix_data::AbstractMatrix{<:Integer})
  size(matrix_data, 1) == size(matrix_data, 2) || return big(0)
  return det(matrix(ZZ, BigInt.(matrix_data)))
end

function integer_inverse(matrix_data::AbstractMatrix{<:Integer})
  inverse = inv(matrix(QQ, matrix_data))
  all(isone(denominator(value)) for value in inverse) ||
    throw(ArgumentError("matrix is not unimodular"))
  return [Int(inverse[i, j]) for i in 1:nrows(inverse), j in 1:ncols(inverse)]
end

function primitive_integer_vector(vector)
  rationals = QQBig.(vector)
  scale = foldl(lcm, (denominator(x) for x in rationals); init=big(1))
  values = BigInt[numerator(x * scale) for x in rationals]
  common = foldl(gcd, abs.(values); init=big(0))
  common == 0 && throw(ArgumentError("zero vector"))
  values .÷= common
  first_nonzero = findfirst(!iszero, values)
  values[first_nonzero] < 0 && (values .*= -1)
  all(x -> typemin(Int) <= x <= typemax(Int), values) ||
    throw(OverflowError("primitive vector exceeds Int"))
  return Int.(values)
end

function restrict_system(system::FacetSystem, coordinates::Vector{Int}, rows=collect(1:nfacets(system)))
  return canonical_system(system.constants[rows], system.normals[rows, coordinates])
end
