# Elementary terminals: facet systems whose quadratic triangulation needs no further reduction.

"""A one-dimensional system that is a lattice interval `[lower, upper]`: its lattice points in order
are a quadratic triangulation.  Returns the two integer endpoints, or `nothing`."""
function interval_witness(system::FacetSystem)
  dimension(system) == 1 || return nothing
  lower = nothing
  upper = nothing
  for i in 1:nfacets(system)
    c, a = system.constants[i], system.normals[i, 1]
    if a > 0
      bound = -c // a
      lower = lower === nothing ? bound : max(lower, bound)
    elseif a < 0
      bound = c // (-a)
      upper = upper === nothing ? bound : min(upper, bound)
    elseif c < 0
      return nothing
    end
  end
  lower === nothing && return nothing
  upper === nothing && return nothing
  lower <= upper || return nothing
  denominator(lower) == denominator(upper) == 1 || return nothing
  return Dict{String,Any}("lower" => Int(lower), "upper" => Int(upper))
end

cross(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) -
                 (a[2] - o[2]) * (b[1] - o[1])

function convex_hull_2d(points::Vector{NTuple{2,Int}})
  ordered = sort!(unique(points))
  length(ordered) >= 3 || return NTuple{2,Int}[]
  lower = NTuple{2,Int}[]
  for point in ordered
    while length(lower) >= 2 && cross(lower[end - 1], lower[end], point) <= 0
      pop!(lower)
    end
    push!(lower, point)
  end
  upper = NTuple{2,Int}[]
  for point in reverse(ordered)
    while length(upper) >= 2 && cross(upper[end - 1], upper[end], point) <= 0
      pop!(upper)
    end
    push!(upper, point)
  end
  return vcat(lower[1:end - 1], upper[1:end - 1])
end

"""Exact HPPS polygon terminal test, without constructing an Oscar polytope."""
function polygon_witness(system::FacetSystem)
  dimension(system) == 2 || return nothing
  intersections = Set{Tuple{QQBig,QQBig}}()
  for i in 1:nfacets(system)-1, j in i+1:nfacets(system)
    a, b = system.normals[i, 1], system.normals[i, 2]
    u, v = system.normals[j, 1], system.normals[j, 2]
    determinant = a * v - b * u
    determinant == 0 && continue
    c, d = system.constants[i], system.constants[j]
    x = (b * d - c * v) / determinant
    y = (c * u - a * d) / determinant
    all(system.constants[k] + system.normals[k, 1] * x +
        system.normals[k, 2] * y >= 0 for k in 1:nfacets(system)) || continue
    push!(intersections, (x, y))
  end
  length(intersections) >= 3 || return nothing
  all(denominator(x) == denominator(y) == 1 for (x, y) in intersections) ||
    return nothing
  vertices = [(Int(x), Int(y)) for (x, y) in intersections]
  hull = convex_hull_2d(vertices)
  length(hull) == length(intersections) || return nothing
  area = sum(hull[i][1] * hull[mod1(i + 1, length(hull))][2] -
             hull[i][2] * hull[mod1(i + 1, length(hull))][1]
             for i in eachindex(hull))
  area > 0 || return nothing
  boundary = sum(gcd(abs(hull[mod1(i + 1, length(hull))][1] - hull[i][1]),
                     abs(hull[mod1(i + 1, length(hull))][2] - hull[i][2]))
                 for i in eachindex(hull))
  # A unimodular triangle is already a flag unimodular simplex.  Every other
  # accepted polygon uses HPPS Proposition 2.25.
  (area == 1 || boundary >= 4) || return nothing
  return Dict{String,Any}(
    "vertices" => [collect(vertex) for vertex in hull],
    "normalized_area" => area,
    "boundary_lattice_points" => boundary,
    "theorem" => area == 1 ? "unimodular simplex" : "HPPS Proposition 2.25",
  )
end

function terminal_certificate(identifier, system, source_class, method, witness)
  PortfolioCertificate(
    identifier, method, system, source_class, witness,
    PortfolioCertificate[], nothing,
  )
end

"""An interval or quadratic-polygon terminal node for `system`, or `nothing`."""
function elementary_terminal(identifier, system, source_class)
  interval = interval_witness(system)
  interval === nothing ||
    return terminal_certificate(identifier, system, source_class, :integral_interval, interval)
  polygon = polygon_witness(system)
  polygon === nothing ||
    return terminal_certificate(identifier, system, source_class, :quadratic_polygon, polygon)
  return nothing
end

# The sole excluded member of the assumed smooth-reflexive catalog through
# dimension eight is F.8D.196523 = T((5,5,5),(3,3,3,3,3)).  A polyDB
# identifier cannot be used here: reductions generally rename their children
# and may present them after a unimodular coordinate change.  The sorted
# absolute maximal minors of the primitive facet-normal matrix are invariant
# under such a change and provide a fast filter. A filtered match is accepted
# only after finding an explicit row permutation and integral unimodular
# coordinate transformation to the stored exception normals.
const DIM8_SMOOTH_REFLEXIVE_EXCEPTION_ID = "F.8D.196523"
const DIM8_SMOOTH_REFLEXIVE_EXCEPTION_FACETS = 15
const DIM8_SMOOTH_REFLEXIVE_EXCEPTION_MINOR_SIGNATURE =
  "459e839611a250380be94bc5254fd1c6c42ca87014e096d499c5af52230ffd62"
const DIM8_SMOOTH_REFLEXIVE_EXCEPTION_DEPENDENT_TRIPLES = 5
const DIM8_SMOOTH_REFLEXIVE_EXCEPTION_DEPENDENT_TRIPLE_DEGREES = fill(1, 15)
const EXCEPTION_PREFILTER_PRIME = 65_521
const DIM8_SMOOTH_REFLEXIVE_EXCEPTION_NORMALS = [
  -1  0 -1  0  0  1  1  1;
  -1  0  0  0  0  0  0  0;
   0 -1 -1  1 -1  1  1  0;
   0 -1  0  0  0  0  0  0;
   0  0 -1  0  0  0  0  0;
   0  0  0 -1  0  0  0  0;
   0  0  0  0 -1  0  0  0;
   0  0  0  0  0 -1  0  0;
   0  0  0  0  0  0 -1  0;
   0  0  0  0  0  0  0 -1;
   0  0  0  0  1  0  0  1;
   0  0  0  1  0  0  1  0;
   0  1  1 -1  1  0 -1  0;
   1  0  1  0  0  0  0  0;
   1  1  1  0  0 -1 -1 -1;
]

function modular_rank!(workspace::Matrix{Int64}, rows::Int, columns::Int, prime::Int)
  rank = 0
  for column in 1:columns
    pivot = findfirst(row -> workspace[row, column] != 0, (rank + 1):rows)
    pivot === nothing && continue
    pivot_row = rank + pivot
    rank += 1
    if pivot_row != rank
      for j in column:columns
        workspace[rank, j], workspace[pivot_row, j] =
          workspace[pivot_row, j], workspace[rank, j]
      end
    end
    inverse = powermod(workspace[rank, column], prime - 2, prime)
    for j in column:columns
      workspace[rank, j] = mod(workspace[rank, j] * inverse, prime)
    end
    for row in 1:rows
      row == rank && continue
      multiplier = workspace[row, column]
      multiplier == 0 && continue
      for j in column:columns
        workspace[row, j] = mod(
          workspace[row, j] - multiplier * workspace[rank, j], prime,
        )
      end
    end
    rank == rows && break
  end
  return rank
end

"""Cheap GL(Z)-invariant dependent-triple profile.

Besides the number of dependent triples, record how many such triples contain
each facet normal.  The sorted degree sequence is invariant under both a row
permutation and a unimodular change of coordinates.  For the excluded
dimension-eight polytope its five dependent triples form a perfect matching,
so every one of the fifteen rows has degree one.  This rejects most false
candidates before the substantially more expensive maximal-minor comparison.
"""
function dependent_triple_profile_mod(
  system::FacetSystem;
  prime::Int=EXCEPTION_PREFILTER_PRIME,
  stop_after::Int=typemax(Int),
)
  m, d = size(system.normals)
  m >= 3 || return (count=0, degrees=zeros(Int, m))
  workspace = Matrix{Int64}(undef, 3, d)
  degrees = zeros(Int, m)
  dependent = 0
  for first in 1:(m - 2), second in (first + 1):(m - 1), third in (second + 1):m
    for (local_row, source_row) in enumerate((first, second, third)), column in 1:d
      workspace[local_row, column] = mod(system.normals[source_row, column], prime)
    end
    modular_rank!(workspace, 3, d, prime) < 3 || continue
    dependent += 1
    degrees[first] += 1
    degrees[second] += 1
    degrees[third] += 1
    dependent > stop_after && return (count=dependent, degrees=sort!(degrees))
  end
  return (count=dependent, degrees=sort!(degrees))
end

"""Number of dependent triples, retained as the public lightweight helper."""
function dependent_triple_count_mod(
  system::FacetSystem;
  prime::Int=EXCEPTION_PREFILTER_PRIME,
  stop_after::Int=typemax(Int),
)
  return dependent_triple_profile_mod(
    system; prime=prime, stop_after=stop_after,
  ).count
end

function maximal_minor_signature(system::FacetSystem)
  d = dimension(system)
  m = nfacets(system)
  m >= d || return ""
  indices = collect(1:d)
  minors = BigInt[]
  while true
    push!(minors, abs(BigInt(matrix_determinant(system.normals[indices, :]))))
    pivot = d
    while pivot >= 1 && indices[pivot] == m - d + pivot
      pivot -= 1
    end
    pivot == 0 && break
    indices[pivot] += 1
    for j in pivot + 1:d
      indices[j] = indices[j - 1] + 1
    end
  end
  sort!(minors)
  return bytes2hex(sha256(join(minors, ',')))
end

function minor_color(values)
  sort!(values)
  return bytes2hex(sha256(join(values, ',')))
end

"""Vertex and pair colors induced by every absolute maximal minor.

These colors are invariant under row permutation and right multiplication by
a unimodular matrix. They prune the exact row-configuration equivalence check;
acceptance still requires an explicit integral unimodular transformation.
"""
function maximal_minor_incidence_colors(normals::Matrix{Int})
  m, d = size(normals)
  m >= d || return nothing
  vertex_values = [BigInt[] for _ in 1:m]
  pair_values = [BigInt[] for _ in 1:m, _ in 1:m]
  independent = nothing
  indices = collect(1:d)
  while true
    value = abs(BigInt(matrix_determinant(normals[indices, :])))
    value != 0 && independent === nothing && (independent = copy(indices))
    for row in indices
      push!(vertex_values[row], value)
    end
    for first in 1:(d - 1), second in (first + 1):d
      left, right = indices[first], indices[second]
      push!(pair_values[left, right], value)
    end
    pivot = d
    while pivot >= 1 && indices[pivot] == m - d + pivot
      pivot -= 1
    end
    pivot == 0 && break
    indices[pivot] += 1
    for j in pivot + 1:d
      indices[j] = indices[j - 1] + 1
    end
  end
  independent === nothing && return nothing
  vertex_colors = minor_color.(vertex_values)
  pair_colors = fill("", m, m)
  for first in 1:(m - 1), second in (first + 1):m
    color = minor_color(pair_values[first, second])
    pair_colors[first, second] = color
    pair_colors[second, first] = color
  end
  return (; vertex_colors, pair_colors, independent)
end

"""The integral unimodular `transform` with `reference * transform == candidate[mapping, :]`, or `nothing`."""
function explicit_unimodular_row_match(reference, candidate, mapping, basis_rows)
  reference_basis = matrix(QQ, reference[basis_rows, :])
  candidate_basis = matrix(QQ, candidate[mapping[basis_rows], :])
  transform = inv(reference_basis) * candidate_basis
  all(isone(denominator(value)) for value in transform) || return nothing
  integral_transform = [
    Int(transform[row, column]) for
    row in 1:nrows(transform), column in 1:ncols(transform)
  ]
  abs(matrix_determinant(integral_transform)) == 1 || return nothing
  reference * integral_transform == candidate[mapping, :] || return nothing
  return integral_transform
end

"""Exact GL(Z)-equivalence of two unordered primitive row configurations."""
unimodular_row_configuration_equivalent(reference, candidate) =
  unimodular_row_configuration_map(reference, candidate) !== nothing

"""
    unimodular_row_configuration_map(reference, candidate) -> (; mapping, transform) or nothing

An explicit row permutation `mapping` and integral unimodular matrix `transform` with
`reference * transform == candidate[mapping, :]`.  Consequently a point `x` of the candidate
system (`1 + candidate[mapping[i], :] ⋅ x ≥ 0`) corresponds to the point `y = transform * x` of
the reference system (`1 + reference[i, :] ⋅ y ≥ 0`).  `nothing` when the two configurations
are not equivalent.
"""
function unimodular_row_configuration_map(reference, candidate)
  size(reference) == size(candidate) || return nothing
  reference_colors = maximal_minor_incidence_colors(reference)
  candidate_colors = maximal_minor_incidence_colors(candidate)
  reference_colors === nothing && return nothing
  candidate_colors === nothing && return nothing
  m = size(reference, 1)
  choices = [
    [
      candidate_row for candidate_row in 1:m
      if candidate_colors.vertex_colors[candidate_row] ==
         reference_colors.vertex_colors[reference_row]
    ] for reference_row in 1:m
  ]
  any(isempty, choices) && return nothing
  order = sortperm(1:m; by=row -> (length(choices[row]), row))
  mapping = fill(0, m)
  used = falses(m)
  mapped_rows = Int[]
  found = Ref{Any}(nothing)

  function search(position)
    if position > m
      transform = explicit_unimodular_row_match(
        reference,
        candidate,
        mapping,
        reference_colors.independent,
      )
      transform === nothing && return false
      found[] = (; mapping=copy(mapping), transform)
      return true
    end
    reference_row = order[position]
    for candidate_row in choices[reference_row]
      used[candidate_row] && continue
      compatible = all(mapped_rows) do previous_reference_row
        previous_candidate_row = mapping[previous_reference_row]
        reference_colors.pair_colors[reference_row, previous_reference_row] ==
          candidate_colors.pair_colors[candidate_row, previous_candidate_row]
      end
      compatible || continue
      mapping[reference_row] = candidate_row
      used[candidate_row] = true
      push!(mapped_rows, reference_row)
      search(position + 1) && return true
      pop!(mapped_rows)
      used[candidate_row] = false
      mapping[reference_row] = 0
    end
    return false
  end
  search(1)
  return found[]
end

function excluded_smooth_reflexive_base(system::FacetSystem)
  dimension(system) == 8 || return false
  nfacets(system) == DIM8_SMOOTH_REFLEXIVE_EXCEPTION_FACETS || return false
  triple_profile = dependent_triple_profile_mod(
    system; stop_after=DIM8_SMOOTH_REFLEXIVE_EXCEPTION_DEPENDENT_TRIPLES,
  )
  triple_profile.count == DIM8_SMOOTH_REFLEXIVE_EXCEPTION_DEPENDENT_TRIPLES ||
    return false
  triple_profile.degrees ==
    DIM8_SMOOTH_REFLEXIVE_EXCEPTION_DEPENDENT_TRIPLE_DEGREES || return false
  maximal_minor_signature(system) ==
    DIM8_SMOOTH_REFLEXIVE_EXCEPTION_MINOR_SIGNATURE || return false
  return unimodular_row_configuration_equivalent(
    DIM8_SMOOTH_REFLEXIVE_EXCEPTION_NORMALS,
    system.normals,
  )
end

# The catalog through dimension eight is complete: the one polytope that was excluded while
# it was open, F.8D.196523 = T((5,5,5),(3,3,3,3,3)), has had a verified quadratic
# triangulation since 2026-09-26 (transportation/t35/runs/F.8D.196523.direct.json.gz).  `excluded_smooth_reflexive_base`
# is kept only as the identification test used by the special-case code.
function known_base_terminal(identifier, system, source_class, maximum_dimension)
  source_class == :smooth_reflexive || return nothing
  dimension(system) <= maximum_dimension || return nothing
  all_unit_constants(system) || return nothing
  witness = Dict{String,Any}(
    "maximum_dimension" => maximum_dimension,
    "theorem" => "verified smooth-reflexive quadratic-triangulation catalog through dimension $maximum_dimension",
    "dependency" => "the committed lower-dimensional computation cited by the application",
  )
  return terminal_certificate(
    identifier, system, source_class, :known_smooth_reflexive_base, witness,
  )
end
