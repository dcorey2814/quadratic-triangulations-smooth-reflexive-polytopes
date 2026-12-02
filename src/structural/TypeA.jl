"""Return true when a vector is a root of `A_d` after the last coordinate is dropped."""
function is_type_a_root(vector)
  lifted = [Int.(vector); -sum(vector)]
  nonzero = sort!(filter(!iszero, lifted))
  return nonzero == [-1, 1]
end

"""Check a type-A witness: `map` is a unimodular integer matrix (det ±1) and sends every facet normal
to a root `e_i − e_j` of `A_d` (the last coordinate being `−Σ` of the others), with all constants
integral.  Such a polytope is cut out by a root system and has a quadratic triangulation by the
lattice-dicing theorem (HPPS Thm 3.3).  This is the whole replay of a `type_a` node."""
function verify_type_a_map(system::FacetSystem, map::Matrix{Int})
  all(isone, denominator.(system.constants)) || return false
  size(map) == (dimension(system), dimension(system)) || return false
  abs(matrix_determinant(map)) == 1 || return false
  return all(is_type_a_root(map * system.normals[i, :])
             for i in 1:nfacets(system))
end

function direct_type_a_map(system::FacetSystem)
  d = dimension(system)
  identity = Matrix{Int}(I, d, d)
  verify_type_a_map(system, identity) && return identity
  return nothing
end

struct TypeAIndex
  trees::Vector{Tuple{Vararg{UInt16}}}
  paths::Vector{BitVector}
end

const TYPE_A_INDEX = Dict{Int,TypeAIndex}()

function tree_endpoints(stars, d)
  endpoints = NTuple{2,Int}[]
  for edge in 0:d-1
    incident = findall(mask -> mask & (UInt16(1) << edge) != 0, stars)
    length(incident) == 2 || error("invalid edge-labelled tree")
    push!(endpoints, (incident[1], incident[2]))
  end
  return endpoints
end

function tree_path_supports(stars, d)
  endpoints = tree_endpoints(stars, d)
  adjacency = [Tuple{Int,Int}[] for _ in 1:d+1]
  for (edge, (u, v)) in enumerate(endpoints)
    push!(adjacency[u], (v, edge - 1)); push!(adjacency[v], (u, edge - 1))
  end
  paths = fill(-1, d + 1); paths[1] = 0
  stack = [1]
  while !isempty(stack)
    u = pop!(stack)
    for (v, edge) in adjacency[u]
      paths[v] == -1 || continue
      paths[v] = paths[u] ⊻ (1 << edge)
      push!(stack, v)
    end
  end
  return Set(paths[u] ⊻ paths[v] for u in 1:d for v in u+1:d+1)
end

"""Index all edge-labelled trees up to vertex relabelling.

This is the complete network-matrix recognizer used for the historical
`A_8` pass.  It is built lazily, and only after the cheap entry and minor
filters pass.
"""
function type_a_index(d::Int)
  haskey(TYPE_A_INDEX, d) && return TYPE_A_INDEX[d]
  d <= 15 || throw(ArgumentError("the UInt16 type-A index supports d <= 15"))
  completed = Set{Tuple{Vararg{UInt16}}}()
  function visit(label::Int, vertex_count::Int, edges::Vector{NTuple{2,Int}})
    remaining = d - label
    (vertex_count > d + 1 || vertex_count + 2 * remaining < d + 1) && return
    if label == d
      vertex_count == d + 1 || return
      stars = fill(UInt16(0), d + 1)
      for (index, (u, v)) in enumerate(edges)
        bit = UInt16(1) << (index - 1)
        stars[u] |= bit; stars[v] |= bit
      end
      push!(completed, Tuple(sort!(stars)))
      return
    end
    parent = collect(1:vertex_count)
    root(x) = begin
      while parent[x] != x
        parent[x] = parent[parent[x]]; x = parent[x]
      end
      x
    end
    for (u, v) in edges
      parent[root(u)] = root(v)
    end
    candidates = Tuple{Int,Int,Int}[]
    for u in 1:vertex_count, v in u+1:vertex_count
      root(u) != root(v) && push!(candidates, (u, v, vertex_count))
    end
    if vertex_count < d + 1
      for u in 1:vertex_count
        push!(candidates, (u, vertex_count + 1, vertex_count + 1))
      end
    end
    vertex_count + 1 < d + 1 &&
      push!(candidates, (vertex_count + 1, vertex_count + 2, vertex_count + 2))
    for (u, v, count) in candidates
      push!(edges, (u, v)); visit(label + 1, count, edges); pop!(edges)
    end
  end
  visit(0, 0, NTuple{2,Int}[])
  trees = sort!(collect(completed))
  expected = (d + 1)^(d - 2)
  length(trees) == expected || error("type-A tree index is incomplete")
  paths = [falses(length(trees)) for _ in 0:(1 << d)-1]
  for (index, tree) in enumerate(trees), support in tree_path_supports(tree, d)
    paths[support + 1][index] = true
  end
  return TYPE_A_INDEX[d] = TypeAIndex(trees, paths)
end

function type_a_prefilter(system::FacetSystem)
  all(abs(value) <= 1 for value in system.normals) || return false
  normals = [Tuple(system.normals[i, :]) for i in 1:nfacets(system)]
  for (index, first) in enumerate(normals), second in normals[index+1:end]
    products = Set(first[k] * second[k] for k in eachindex(first)
                   if first[k] != 0 && second[k] != 0)
    length(products) <= 1 || return false
  end
  return true
end

function solve_tree_orientations(stars, system::FacetSystem)
  d = dimension(system)
  endpoints = tree_endpoints(stars, d)
  relations = [Tuple{Int,Int}[] for _ in 1:d]
  for row in 1:nfacets(system)
    coefficients = -system.normals[row, :]
    selected = findall(!iszero, coefficients)
    incident = [Int[] for _ in 1:d+1]
    for edge in selected
      u, v = endpoints[edge]; push!(incident[u], edge); push!(incident[v], edge)
    end
    count(==(1), length.(incident)) == 2 || return nothing
    any(length(edges) > 2 for edges in incident) && return nothing
    for (node, edges) in enumerate(incident)
      length(edges) == 2 || continue
      first, second = edges
      incidence_first = node == endpoints[first][1] ? -1 : 1
      incidence_second = node == endpoints[second][1] ? -1 : 1
      factor = -coefficients[first] * coefficients[second] *
               incidence_first * incidence_second
      push!(relations[first], (second, factor)); push!(relations[second], (first, factor))
    end
  end
  orientation = fill(0, d)
  for seed in 1:d
    orientation[seed] == 0 || continue
    orientation[seed] = 1; stack = [seed]
    while !isempty(stack)
      edge = pop!(stack)
      for (neighbor, factor) in relations[edge]
        required = orientation[edge] * factor
        if orientation[neighbor] == 0
          orientation[neighbor] = required; push!(stack, neighbor)
        elseif orientation[neighbor] != required
          return nothing
        end
      end
    end
  end
  directed = [orientation[i] == 1 ? endpoints[i] : reverse(endpoints[i])
              for i in 1:d]
  map = zeros(Int, d, d)
  for (coordinate, (tail, head)) in enumerate(directed)
    tail <= d && (map[tail, coordinate] = 1)
    head <= d && (map[head, coordinate] = -1)
  end
  return verify_type_a_map(system, map) ? (map, directed) : nothing
end

function recognize_type_a(system::FacetSystem; exhaustive::Bool=true)
  all(isone, denominator.(system.constants)) || return nothing
  map = direct_type_a_map(system)
  map === nothing || return Dict{String,Any}(
    "map" => [collect(row) for row in eachrow(map)], "node_count" => dimension(system) + 1,
  )
  exhaustive || return nothing
  d = dimension(system)
  d <= 8 || return nothing
  all(any(system.normals[row, :] == -Matrix{Int}(I, d, d)[coordinate, :]
          for row in 1:nfacets(system)) for coordinate in 1:d) || return nothing
  type_a_prefilter(system) || return nothing
  index = type_a_index(d)
  supports = unique(sum((system.normals[row, k] != 0) << (k - 1) for k in 1:d)
                    for row in 1:nfacets(system))
  candidates = trues(length(index.trees))
  for support in supports
    candidates .&= index.paths[support + 1]
    any(candidates) || return nothing
  end
  for tree_index in findall(candidates)
    answer = solve_tree_orientations(index.trees[tree_index], system)
    answer === nothing && continue
    map, directed = answer
    return Dict{String,Any}(
      "map" => [collect(row) for row in eachrow(map)],
      "oriented_tree_edges" => [collect(edge) for edge in directed],
      "node_count" => d + 1,
    )
  end
  return nothing
end
