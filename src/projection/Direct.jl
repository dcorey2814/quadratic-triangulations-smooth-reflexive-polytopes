# Direct certificates and the terminal criterion (Proposition 3.6 of the paper).
#
# A direct certificate is the complete lattice-point set A of a polytope (or of a projected
# terminal), an integer height vector h, and a graph G on A given as edges, as the 1-skeleton
# of listed maximal simplices, or — for height-only certificates — as the *winner graph* of h.
# The criterion checked here, in exact integer arithmetic and nothing else:
#
#   (1) every maximal clique of G has d+1 vertices and determinant ±1 (a unimodular simplex);
#   (2) the number of maximal cliques equals the normalized volume Vol(P);
#   (3) for every maximal clique σ and every a ∈ A ∖ σ,  h(a) > ℓ_{σ,h}(a)
#       (ℓ_{σ,h} is the affine function agreeing with h on σ; it is integral because σ is unimodular);
#   (4) no edge of G crosses an imposed wall strictly.
#
# Then the clique complex of G is a regular unimodular flag triangulation of A that refines
# the walls.  Lattice points and the normalized volume are the only quantities taken from
# Oscar; everything else is Int64/Int128 arithmetic in this file.

"""A direct certificate: points, heights, and a graph (edges and/or maximal simplices)."""
struct DirectCertificate
  identifier::String
  facets::Vector{IntRow}                       # b + a·x ≥ 0, any lattice-equivalent presentation
  points::Matrix{Int}                          # the complete lattice-point set, certificate order
  heights::Vector{Int}
  edges::Union{Nothing,Vector{NTuple{2,Int}}}  # one-based
  maximal_simplices::Union{Nothing,Vector{Vector{Int}}}
  walls::Vector{IntRow}
  normalized_volume::Int
  provenance::Dict{String,Any}
end

# ---------------------------------------------------------------------------
# bit-set adjacency
# ---------------------------------------------------------------------------
const Word = UInt64

words_for(n::Int) = (n + 63) >>> 6

@inline function setbit!(row::Vector{Word}, v::Int)
  row[(v - 1) >>> 6 + 1] |= Word(1) << ((v - 1) & 63)
end

@inline testbit(row::Vector{Word}, v::Int) = (row[(v - 1) >>> 6 + 1] >> ((v - 1) & 63)) & 1 == 1

function adjacency_from_edges(n::Int, edges)::Vector{Vector{Word}}
  W = words_for(n)
  adj = [zeros(Word, W) for _ in 1:n]
  for (u, v) in edges
    1 <= u <= n && 1 <= v <= n && u != v || throw(ArgumentError("edge ($u,$v) is not a pair of distinct point indices"))
    setbit!(adj[u], v); setbit!(adj[v], u)
  end
  return adj
end

function adjacency_from_simplices(n::Int, simplices)::Vector{Vector{Word}}
  W = words_for(n)
  adj = [zeros(Word, W) for _ in 1:n]
  for cell in simplices, a in 1:(length(cell) - 1), b in (a + 1):length(cell)
    u, v = cell[a], cell[b]
    1 <= u <= n && 1 <= v <= n && u != v || throw(ArgumentError("a simplex repeats or misindexes a vertex"))
    setbit!(adj[u], v); setbit!(adj[v], u)
  end
  return adj
end

function edges_of(adj::Vector{Vector{Word}})::Vector{NTuple{2,Int}}
  n = length(adj)
  result = NTuple{2,Int}[]
  for u in 1:n, v in (u + 1):n
    testbit(adj[u], v) && push!(result, (u, v))
  end
  return result
end

popcount_and(a::Vector{Word}, b::Vector{Word}) = sum(count_ones(a[i] & b[i]) for i in eachindex(a); init=0)

# ---------------------------------------------------------------------------
# maximal cliques: pivoted Bron–Kerbosch, each clique reported once, by its least vertex
# ---------------------------------------------------------------------------
"""
    foreach_maximal_clique(report, adj; vertices=1:n)

Call `report(clique::Vector{Int})` for every maximal clique of the graph whose least vertex
lies in `vertices`.  `report` must copy the vector if it keeps it.  Running the outer loop over
disjoint vertex ranges in different threads partitions the cliques.
"""
function foreach_maximal_clique(report, adj::Vector{Vector{Word}}; vertices=1:length(adj))
  n = length(adj)
  W = words_for(n)
  R = Int[]
  function extend!(P::Vector{Word}, X::Vector{Word})
    if all(iszero, P)
      all(iszero, X) && report(R)
      return
    end
    # pivot: a vertex of P ∪ X with the most neighbours in P
    pivot, best = 0, -1
    for w in 1:W
      pool = P[w] | X[w]
      while pool != 0
        t = trailing_zeros(pool)
        u = (w - 1) * 64 + t + 1
        c = popcount_and(P, adj[u])
        c > best && ((pivot, best) = (u, c))
        pool &= pool - 1
      end
    end
    candidates = [P[w] & ~adj[pivot][w] for w in 1:W]
    P2 = similar(P); X2 = similar(X)
    for w in 1:W
      bits = candidates[w]
      while bits != 0
        t = trailing_zeros(bits)
        v = (w - 1) * 64 + t + 1
        push!(R, v)
        @inbounds for k in 1:W
          P2[k] = P[k] & adj[v][k]
          X2[k] = X[k] & adj[v][k]
        end
        extend!(copy(P2), copy(X2))
        pop!(R)
        P[w] &= ~(Word(1) << t)
        X[w] |= Word(1) << t
        bits &= bits - 1
      end
    end
  end
  for v in vertices
    empty!(R); push!(R, v)
    P = copy(adj[v]); X = copy(adj[v])
    # P = later neighbours, X = earlier neighbours
    for w in 1:W
      base = (w - 1) * 64
      if base + 64 <= v
        P[w] = 0
      elseif base < v
        mask = ~Word(0) << (v - base)            # bits for vertices > v in this word
        P[w] &= mask
        X[w] &= ~mask
      else
        X[w] = 0
      end
    end
    extend!(P, X)
  end
  return nothing
end

"""All maximal cliques of a bit-set adjacency, sorted, as vectors of one-based indices (small graphs).

(Named apart from Oscar's `maximal_cliques(::Graph)`, which the carrier SAT uses.)"""
function bitset_maximal_cliques(adj::Vector{Vector{Word}})
  result = Vector{Int}[]
  foreach_maximal_clique(c -> push!(result, sort(copy(c))), adj)
  return sort!(result)
end

# ---------------------------------------------------------------------------
# exact linear algebra on a simplex
# ---------------------------------------------------------------------------
"""
    unimodular_solve!(M, b) -> (det, g)

Fraction-free Gaussian elimination (Bareiss) on the d×d integer matrix `M` with right-hand
side `b`, both `Int128` and both overwritten.  Returns the determinant and, when |det| = 1,
the integer solution `g` of `M g = b`; otherwise `g` is `nothing`.
"""
function unimodular_solve!(M::Matrix{Int128}, b::Vector{Int128})
  d = size(M, 1)
  sign = Int128(1)
  previous = Int128(1)
  for k in 1:(d - 1)
    pivot = 0
    for i in k:d
      M[i, k] != 0 && (pivot = i; break)
    end
    pivot == 0 && return (Int128(0), nothing)
    if pivot != k
      for j in 1:d
        M[k, j], M[pivot, j] = M[pivot, j], M[k, j]
      end
      b[k], b[pivot] = b[pivot], b[k]
      sign = -sign
    end
    p = M[k, k]
    for i in (k + 1):d
      m = M[i, k]
      for j in (k + 1):d
        M[i, j] = div(p * M[i, j] - m * M[k, j], previous)
      end
      b[i] = div(p * b[i] - m * b[k], previous)
      M[i, k] = 0
    end
    previous = p
  end
  determinant = sign * M[d, d]
  abs(determinant) == 1 || return (determinant, nothing)
  # back substitution; every division is exact because the system is unimodular
  g = zeros(Int128, d)
  for i in d:-1:1
    s = b[i]
    for j in (i + 1):d
      s -= M[i, j] * g[j]
    end
    q, r = divrem(s, M[i, i])
    r == 0 || return (determinant, nothing)
    g[i] = q
  end
  return (determinant, g)
end

# ---------------------------------------------------------------------------
# the winner graph of a height vector
# ---------------------------------------------------------------------------
struct PairRecord
  key::Int128
  height::Int128
  first::Int32
  second::Int32
end

"""
    winner_graph(points, heights) -> (edges, ties, square_failures)

The pair of strictly smallest height sum in every degree-two fiber (sums p_i + p_j, i ≤ j).
`ties` counts fibers whose minimum is attained twice; `square_failures` counts fibers of a
double point 2p_i not won by (i,i).  Edges are the off-diagonal winners, one-based.
"""
function winner_graph(points::Matrix{Int}, heights::Vector{Int})
  n, d = size(points)
  length(heights) == n || throw(DimensionMismatch("one height per point is required"))
  lo = [minimum(view(points, :, k)) for k in 1:d]
  hi = [maximum(view(points, :, k)) for k in 1:d]
  radix = Int128[2 * (hi[k] - lo[k]) + 1 for k in 1:d]
  prod(big.(radix)) < big(2)^126 || error("coordinate range too large for the pair key")
  records = Vector{PairRecord}(undef, n * (n + 1) ÷ 2)
  index = 0
  @inbounds for i in 1:n, j in i:n
    key = Int128(0)
    for k in d:-1:1
      key = key * radix[k] + (Int128(points[i, k] + points[j, k] - 2 * lo[k]))
    end
    index += 1
    records[index] = PairRecord(key, Int128(heights[i]) + Int128(heights[j]), Int32(i), Int32(j))
  end
  sort!(records; by=r -> (r.key, r.height))
  edges = NTuple{2,Int}[]
  ties = 0
  square_failures = 0
  start = 1
  while start <= length(records)
    stop = start
    while stop < length(records) && records[stop + 1].key == records[start].key
      stop += 1
    end
    winner = records[start]
    stop > start && records[start + 1].height == winner.height && (ties += 1)
    if winner.first == winner.second
      nothing                                   # a square wins its own fiber, as it must
    else
      # a double point 2p_i appears as the diagonal record (i,i) somewhere in this group
      diagonal = any(r -> r.first == r.second, view(records, start:stop))
      diagonal && (square_failures += 1)
      push!(edges, (Int(winner.first), Int(winner.second)))
    end
    start = stop + 1
  end
  return (; edges, ties, square_failures)
end

# ---------------------------------------------------------------------------
# the criterion
# ---------------------------------------------------------------------------
"""
    terminal_criterion(points, heights; edges=nothing, simplices=nothing, walls=IntRow[],
                       expected_volume) -> NamedTuple

Check Proposition 3.6 for the graph given by `edges`, or by the 1-skeleton of
`simplices`, or (neither given) by the winner graph of `heights`.  When `simplices` are given
they must be exactly the maximal cliques.  Returns `(; passed, message, cliques, min_slack,
edges, ties, square_failures)`.  Multithreaded over the least vertex of the cliques.
"""
function terminal_criterion(
  points::Matrix{Int}, heights::Vector{Int};
  edges=nothing, simplices=nothing, walls::Vector{IntRow}=IntRow[], expected_volume::Int,
)
  n, d = size(points)
  length(heights) == n || return (; passed=false, message="one height per point is required",
                                   cliques=0, min_slack=nothing, edges=0, ties=0, square_failures=0)
  ties = 0; square_failures = 0
  if edges === nothing && simplices === nothing
    winners = winner_graph(points, heights)
    ties, square_failures = winners.ties, winners.square_failures
    (ties == 0 && square_failures == 0) || return (; passed=false,
      message="heights have $ties tied fibers and $square_failures lost squares",
      cliques=0, min_slack=nothing, edges=length(winners.edges), ties, square_failures)
    edges = winners.edges
  end
  adj = edges === nothing ? adjacency_from_simplices(n, simplices) :
                            adjacency_from_edges(n, [(Int(u), Int(v)) for (u, v) in edges])
  edge_list = edges === nothing ? edges_of(adj) : [(Int(u), Int(v)) for (u, v) in edges]

  # (4) no edge strictly crosses a wall
  for wall in walls
    values = [row_value(wall, view(points, v, :)) for v in 1:n]
    for (u, v) in edge_list
      values[u] * values[v] < 0 && return (; passed=false,
        message="edge ($u,$v) crosses the wall $wall", cliques=0, min_slack=nothing,
        edges=length(edge_list), ties, square_failures)
    end
  end

  expected_set = simplices === nothing ? nothing :
    Set{Vector{Int}}(sort(Int.(cell)) for cell in simplices)
  simplices === nothing || length(expected_set) == length(simplices) ||
    return (; passed=false, message="repeated maximal simplex", cliques=0, min_slack=nothing,
            edges=length(edge_list), ties, square_failures)

  # per-thread tallies
  T = Threads.nthreads()
  counts = zeros(Int, T)
  min_slack = fill(typemax(Int128), T)
  failures = [String[] for _ in 1:T]
  found = [Set{Vector{Int}}() for _ in 1:T]
  pts128 = Int128.(points)
  h128 = Int128.(heights)
  max_abs_h = maximum(abs, h128; init=Int128(0))
  max_abs_p = maximum(abs, pts128; init=Int128(0))

  chunks = [v:T:n for v in 1:T]     # interleaved so that busy low-index vertices spread out
  Threads.@threads for t in 1:T
    M = Matrix{Int128}(undef, d, d)
    b = Vector{Int128}(undef, d)
    g64 = Vector{Int}(undef, d)
    foreach_maximal_clique(adj; vertices=chunks[t]) do clique
      length(failures[t]) >= 5 && return
      counts[t] += 1
      if length(clique) != d + 1
        push!(failures[t], "maximal clique $(sort(clique)) has $(length(clique)) vertices")
        return
      end
      v0 = clique[1]
      for k in 1:d, j in 1:d
        M[k, j] = pts128[clique[k + 1], j] - pts128[v0, j]
      end
      for k in 1:d
        b[k] = h128[clique[k + 1]] - h128[v0]
      end
      determinant, g = unimodular_solve!(M, b)
      if g === nothing
        push!(failures[t], "clique $(sort(clique)) has determinant $determinant")
        return
      end
      # ℓ(x) = c + g·x on the clique's vertices; slack(a) = h(a) − ℓ(a)
      c = h128[v0]
      for j in 1:d
        c -= g[j] * pts128[v0, j]
      end
      local_min = typemax(Int128)
      bound = max_abs_h + abs(c) + sum(abs(g[j]) for j in 1:d) * max_abs_p
      if bound < Int128(typemax(Int)) ÷ 4
        # Int64 fast path (every intermediate value is bounded by `bound`)
        c64 = Int(c)
        for j in 1:d
          g64[j] = Int(g[j])
        end
        @inbounds for a in 1:n
          s = heights[a] - c64
          for j in 1:d
            s -= g64[j] * points[a, j]
          end
          if s <= 0
            if a in clique
              s == 0 || (push!(failures[t], "clique $(sort(clique)): vertex $a is not on its own hyperplane"); return)
            else
              push!(failures[t], "clique $(sort(clique)): point $a is not strictly above (slack $s)")
              return
            end
          else
            s < local_min && (local_min = s)
          end
        end
      else
        @inbounds for a in 1:n
          s = h128[a] - c
          for j in 1:d
            s -= g[j] * pts128[a, j]
          end
          if s <= 0
            if a in clique
              s == 0 || (push!(failures[t], "clique $(sort(clique)): vertex $a is not on its own hyperplane"); return)
            else
              push!(failures[t], "clique $(sort(clique)): point $a is not strictly above (slack $s)")
              return
            end
          else
            s < local_min && (local_min = s)
          end
        end
      end
      local_min < min_slack[t] && (min_slack[t] = local_min)
      if expected_set !== nothing
        sorted = sort(clique)
        sorted in expected_set || (push!(failures[t], "maximal clique $sorted is not a listed simplex"); return)
        push!(found[t], sorted)
      end
    end
  end

  cliques = sum(counts)
  slack = minimum(min_slack)
  min_slack_value = slack == typemax(Int128) ? nothing : Int(slack)   # nothing: no point outside any simplex
  all_failures = reduce(vcat, failures)
  isempty(all_failures) || return (; passed=false, message=first(all_failures), cliques,
    min_slack=min_slack_value, edges=length(edge_list), ties, square_failures)
  cliques == expected_volume || return (; passed=false,
    message="$cliques maximal cliques but normalized volume $expected_volume", cliques,
    min_slack=min_slack_value, edges=length(edge_list), ties, square_failures)
  if expected_set !== nothing
    total = sum(length, found)
    total == length(expected_set) || return (; passed=false,
      message="$(length(expected_set) - total) listed simplices are not maximal cliques", cliques,
      min_slack=min_slack_value, edges=length(edge_list), ties, square_failures)
  end
  return (; passed=true,
    message="$cliques unimodular maximal cliques = Vol, strict lower facets (minimum slack $(min_slack_value)), $(length(walls)) walls respected",
    cliques, min_slack=min_slack_value, edges=length(edge_list), ties, square_failures)
end

# ---------------------------------------------------------------------------
# verification of a direct certificate
# ---------------------------------------------------------------------------
"""
    verify_direct(certificate; cross_check_winners=true) -> VerificationReport

Rebuild the polytope from the certificate's facets, recompute its lattice points and
normalized volume with Oscar, and check the criterion.  When edges are stored and
`cross_check_winners` is set, the stored edges must also equal the winner graph of the
heights (not needed for the proof; it ties the two descriptions together).
"""
function verify_direct(certificate::DirectCertificate; cross_check_winners::Bool=true)
  try
    P = lattice_polytope(certificate.facets)
    expected = sorted_lattice_points(P)
    stored = sortslices(certificate.points; dims=1)
    size(stored) == size(expected) && stored == expected ||
      return VerificationReport(false, "stored points are not the complete lattice-point set")
    length(unique(eachrow(certificate.points))) == size(certificate.points, 1) ||
      return VerificationReport(false, "stored points repeat")
    volume = Int(normalized_volume(P))
    certificate.normalized_volume == volume ||
      return VerificationReport(false, "stored normalized volume $(certificate.normalized_volume) ≠ $volume")
    result = terminal_criterion(
      certificate.points, certificate.heights;
      edges=certificate.edges, simplices=certificate.maximal_simplices,
      walls=canonical_walls(certificate.walls), expected_volume=volume,
    )
    result.passed || return VerificationReport(false, result.message)
    if cross_check_winners && certificate.edges !== nothing
      winners = winner_graph(certificate.points, certificate.heights)
      (winners.ties == 0 && winners.square_failures == 0 &&
       Set(minmax(u, v) for (u, v) in winners.edges) == Set(minmax(u, v) for (u, v) in certificate.edges)) ||
        return VerificationReport(false, "stored edges are not the winner graph of the heights")
    end
    return VerificationReport(true, "direct certificate: " * result.message)
  catch error
    return VerificationReport(false, sprint(showerror, error))
  end
end

# ---------------------------------------------------------------------------
# JSON
# ---------------------------------------------------------------------------
const DIRECT_SCHEMA = "direct_quadratic_triangulation_v1"

function direct_certificate_dict(certificate::DirectCertificate)
  data = Dict{String,Any}(
    "schema" => DIRECT_SCHEMA,
    "decision" => "PROVED_YES",
    "polytope_id" => certificate.identifier,
    "facets" => certificate.facets,
    "indexing" => "one-based",
    "points" => [collect(row) for row in eachrow(certificate.points)],
    "regular_height_vector" => certificate.heights,
    "walls" => certificate.walls,
    "expected_normalized_volume" => certificate.normalized_volume,
    "provenance" => certificate.provenance,
    "criterion" => "paper Proposition 3.6: maximal cliques are unimodular simplices, their number is Vol(P), strict lower-facet inequalities, no edge crosses a wall",
  )
  certificate.edges === nothing || (data["edges"] = [[u, v] for (u, v) in certificate.edges])
  certificate.maximal_simplices === nothing || (data["maximal_simplices"] = certificate.maximal_simplices)
  return data
end

function write_direct_certificate(path::AbstractString, certificate::DirectCertificate)
  write_json_text(path) do io
    JSON3.pretty(io, direct_certificate_dict(certificate))
    println(io)
  end
  return path
end

function read_direct_certificate(path::AbstractString)::DirectCertificate
  data = JSON3.read(read_json_text(path))
  String(data["schema"]) == DIRECT_SCHEMA || error("not a direct certificate")
  points = parse_matrix(data["points"])
  edges = haskey(data, "edges") ? [(Int(e[1]), Int(e[2])) for e in data["edges"]] : nothing
  simplices = haskey(data, "maximal_simplices") ?
    [Int.(collect(cell)) for cell in data["maximal_simplices"]] : nothing
  return DirectCertificate(
    String(data["polytope_id"]),
    [Int.(collect(row)) for row in data["facets"]],
    points,
    Int.(collect(data["regular_height_vector"])),
    edges, simplices,
    [Int.(collect(row)) for row in get(data, "walls", [])],
    Int(data["expected_normalized_volume"]),
    haskey(data, "provenance") ?
      Dict{String,Any}(String(k) => v for (k, v) in pairs(data["provenance"])) : Dict{String,Any}(),
  )
end
