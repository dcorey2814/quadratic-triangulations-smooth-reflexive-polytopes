# The diversified metric seed (paper §"Initial height functions"), as a terminal strategy of the
# engine.  It proved the 319 metric-seed cases of dimension 9 and, in dimension 8, nine of the
# twelve exceptional terminals.
#
#     h(x) = L · Σ_j w_j |l_j(x)|  +  x' Q x,     Q = U' D U,  U a random unimodular shear
#
# with the wall term dominating so that the carried walls survive as a coarsening.  Two
# acceptance routes per seed, both audited by the package exactly as every other terminal:
#
#   A. lower hull: `subdivision_of_points(points, h)`, then `certificate_if_valid`;
#   B. seeded carrier SAT: the seed's heights pick the initial carrier (`seed_carriers`), and
#      `carrier_sat_triangulation` runs from there (`seed_edges`).
#
# Nothing here is trusted: a seed's success is a `TerminalCertificate` that went through the
# same `audit_terminal`/criterion as a deterministic-recipe or SAT terminal.

const SEED_FAMILIES = [
  "unimodular_delaunay", "wall_weighted_unimodular_delaunay",
  "wall_protected_generic", "wall_protected_pulling",
]

"""Default seed options: `candidates=0` disables the strategy."""
const DEFAULT_SEED_OPTIONS = (;
  candidates=0, keep=8, families=SEED_FAMILIES, rng_seed=0,
  hull_fraction=0.6, race_rounds=2000, race_timeout=300.0, budget_seconds=1800.0,
)

seed_options(; keywords...) = merge(DEFAULT_SEED_OPTIONS, (; keywords...))

"""Shear-only random unimodular matrix: `moves` row additions `U[i] += c U[j]`, `|c| ≤ bound`."""
function shear_unimodular(rng::AbstractRNG, dimension::Int, moves::Int, bound::Int)
  matrix = Matrix{Int}(I, dimension, dimension)
  for _ in 1:moves
    first, second = randperm(rng, dimension)[1:2]
    matrix[first, :] .+= rand(rng, -bound:bound) .* matrix[second, :]
  end
  return matrix
end

# The quadratic term is multiplied by K and a value uniform in [0, K) is added per point, so
# the noise can only break ties inside a level set of x'Qx and never reorders distinct values.
const SEED_TIEBREAK = 1 << 13

function metric_heights(rng::AbstractRNG, points::Matrix{Int}, transform::Matrix{Int}, weights)
  result = BigInt[]
  for point in eachrow(points)
    transformed = transform * collect(point)
    quadratic = sum(big(weights[i]) * big(transformed[i])^2 for i in eachindex(weights))
    push!(result, SEED_TIEBREAK * quadratic + rand(rng, 0:(SEED_TIEBREAK - 1)))
  end
  return result
end

wall_scores(points::Matrix{Int}, walls, weights) = [
  sum((big(weights[i]) * abs(row_value(wall, point)) for (i, wall) in enumerate(walls)); init=big(0))
  for point in eachrow(points)
]

"""Add a dominant positive convex wall term, so the walls survive as a coarsening."""
function protect_walls(points::Matrix{Int}, walls, base::Vector{BigInt}, weights)
  isempty(walls) && return copy(base)
  scores = wall_scores(points, walls, weights)
  scale = 2 * (maximum(base) - minimum(base)) + 1
  return scale .* scores .+ base
end

function narrow_heights(heights::Vector{BigInt})
  all(typemin(Int) <= value <= typemax(Int) for value in heights) || return nothing
  return Int.(heights)
end

"""One seed: a family name, its height vector (or `nothing` on overflow), and its parameters."""
function seed_heights(
  rng::AbstractRNG, points::Matrix{Int}, walls, family::String;
  move_choices=(3, 5, 7, 10), bound_choices=(1, 2, 3, 4), metric_range=1:20, wall_range=1:11,
)
  dimension = size(points, 2)
  count = size(points, 1)
  transform = shear_unimodular(rng, dimension, rand(rng, move_choices), rand(rng, bound_choices))
  metric_weights = rand(rng, metric_range, dimension)
  wall_weights = isempty(walls) ? Int[] : rand(rng, wall_range, length(walls))
  metric = metric_heights(rng, points, transform, metric_weights)
  heights = if family == "unimodular_delaunay"
    metric
  elseif family == "wall_weighted_unimodular_delaunay"
    protect_walls(points, walls, metric, wall_weights)
  elseif family == "wall_protected_generic"
    protect_walls(points, walls, big.(randperm(rng, count)), wall_weights)
  elseif family == "wall_protected_pulling"
    permutation = randperm(rng, count)
    ranks = zeros(BigInt, count)
    for (rank, index) in enumerate(permutation)
      ranks[index] = big(rank)^3
    end
    protect_walls(points, walls, ranks, wall_weights)
  else
    error("unsupported seed family $family")
  end
  return (; family, heights=narrow_heights(heights), transform,
          metric_weights=collect(metric_weights), wall_weights=collect(wall_weights))
end

seed_metadata(seed, index) = Dict{String,Any}(
  "family" => seed.family,
  "seed_index" => index,
  "transform" => [collect(row) for row in eachrow(seed.transform)],
  "metric_weights" => seed.metric_weights,
  "wall_weights" => seed.wall_weights,
)

"""Route A: the seed's own lower hull, screened by the two cheap integers first."""
function hull_attempt(state::ProjectionState, points::Matrix{Int}, heights::Vector{Int},
                      expected_volume::Int, metadata)
  dimension = size(points, 2)
  subdivision = subdivision_of_points(points, heights)
  cells = canonical_cells(collect(maximal_cells(subdivision)))
  simplicial = !isempty(cells) && all(cell -> length(cell) == dimension + 1, cells)
  (simplicial && length(cells) == expected_volume) || return nothing
  return certificate_if_valid(
    state, points, cells, heights;
    discovery_method=:diversified_metric_seed, discovery_metadata=merge(metadata, Dict("route" => "hull")),
  )
end

"""Route B's ranking: how good an initial carrier does this seed choose?"""
function seed_screen(points, data, forbidden, walls, heights::Vector{Int})
  unrestricted = seed_carriers(points, data, Set{CarrierPair}(), walls; seed_heights=heights)
  restricted = seed_carriers(points, data, forbidden, walls; seed_heights=heights)
  restricted === nothing && return nothing
  replacements = unrestricted === nothing ? typemax(Int) :
    count(i -> unrestricted[i] != restricted[i], eachindex(restricted))
  audit = cubic_duplicate_audit(points, restricted)
  multiplicities = length.(values(audit.duplicates))
  return (
    edges=restricted,
    key=(length(audit.duplicates), sum((m - 1 for m in multiplicities); init=0), replacements,
         maximum(multiplicities; init=1), -audit.carrier_count),
  )
end

"""
    metric_seed_triangulation(state; options=seed_options(candidates=200), deadline_epoch=nothing,
                              sat_statistics=nothing, skip_coherence_backend_errors=true)

Try `options.candidates` diversified metric seeds on the terminal `state`: each seed first by
its lower hull, then the `options.keep` best-ranked seeds as starting carriers of the carrier
SAT.  Returns a `TerminalCertificate` or `nothing`.  The random stream is `MersenneTwister(
options.rng_seed)`, so a success is reproducible from the recorded seed index.
"""
function metric_seed_triangulation(
  state::ProjectionState;
  options::NamedTuple=seed_options(candidates=200),
  deadline_epoch::Union{Nothing,Float64}=nothing,
  sat_statistics::Union{Nothing,Vector{CarrierSATStatistics}}=nothing,
  skip_coherence_backend_errors::Bool=true,
)
  options = merge(DEFAULT_SEED_OPTIONS, options)
  options.candidates > 0 || return nothing
  started = time()
  budget_end = started + options.budget_seconds
  deadline = deadline_epoch === nothing ? budget_end : min(budget_end, deadline_epoch)
  points = sorted_lattice_points(state.polytope)
  walls = canonical_walls(state.walls)
  expected_volume = Int(normalized_volume(state.polytope))
  data = degree_two_carriers(points)
  forbidden = intersect(forbidden_wall_edges(points, walls), keys(data.pair_to_variable))
  rng = MersenneTwister(options.rng_seed)
  families = collect(String.(options.families))

  hull_deadline = min(deadline, started + options.hull_fraction * (deadline - started))
  ranked = Tuple{Any,Int}[]           # (rank key, seed index)
  kept = Dict{Int,Any}()
  for index in 1:options.candidates
    time() > hull_deadline && break
    seed = seed_heights(rng, points, walls, families[mod1(index, length(families))])
    seed.heights === nothing && continue
    metadata = seed_metadata(seed, index)
    certificate = try
      hull_attempt(state, points, seed.heights, expected_volume, metadata)
    catch error
      error isa InterruptException && rethrow()
      nothing
    end
    certificate === nothing || return certificate
    screen = seed_screen(points, data, forbidden, walls, seed.heights)
    screen === nothing && continue
    push!(ranked, (screen.key, index))
    kept[index] = (seed, screen.edges)
  end
  sort!(ranked; by=first)
  for (_, index) in ranked[1:min(options.keep, length(ranked))]
    time() > deadline && break
    seed, edges = kept[index]
    outcome = carrier_sat_triangulation(
      state;
      seed_edges=[Tuple(Int.(edge)) for edge in edges],
      max_rounds=options.race_rounds,
      timeout_seconds=min(options.race_timeout, max(1.0, deadline - time())),
      skip_coherence_backend_errors,
    )
    sat_statistics === nothing || push!(sat_statistics, outcome.statistics)
    outcome.certificate === nothing && continue
    certificate = outcome.certificate
    return TerminalCertificate(
      certificate.points, certificate.maximal_simplices, certificate.heights, certificate.walls,
      certificate.normalized_volume, :diversified_metric_seed,
      merge(seed_metadata(seed, index), Dict("route" => "seeded_sat")),
    )
  end
  return nothing
end
