canonical_cells(cells) = sort!(unique!([sort!(Int.(cell)) for cell in cells]))

function simplex_normalized_volume(points::Matrix{Int}, simplex::Vector{Int})::Int
  d = size(points, 2)
  length(simplex) == d + 1 || return 0
  differences = [
    points[simplex[row + 1], column] - points[simplex[1], column]
    for row in 1:d, column in 1:d
  ]
  return abs(Int(det(matrix(ZZ, differences))))
end

function wall_compatible(
  points::Matrix{Int}, cells::Vector{Vector{Int}}, walls::Vector{IntRow},
)::Bool
  for cell in cells, wall in walls
    values = [row_value(wall, view(points, vertex, :)) for vertex in cell]
    minimum(values) < 0 < maximum(values) && return false
  end
  return true
end

"""
Audit the five defining properties of a terminal quadratic triangulation.

Oscar verifies regularity and computes minimal nonfaces; normalized simplex
volumes are exact determinants and are compared with Oscar's normalized
volume of the polytope.
"""
function audit_terminal(
  state::ProjectionState,
  points::Matrix{Int},
  cells::Vector{Vector{Int}},
  heights::Vector{Int},
)
  d = ambient_dim(state.polytope)
  cells = canonical_cells(cells)
  simplicial = !isempty(cells) && all(length(cell) == d + 1 for cell in cells)
  indices_valid = all(all(1 <= vertex <= size(points, 1) for vertex in cell) for cell in cells)
  all_points_used = simplicial && indices_valid &&
                    sort!(unique!(vcat(cells...))) == collect(1:size(points, 1))

  regular = false
  height_induces_cells = false
  if simplicial && indices_valid
    induced = subdivision_of_points(points, heights)
    height_induces_cells = canonical_cells(collect(maximal_cells(induced))) == cells
    # An explicit height vector inducing exactly these cells is itself the
    # definition (and a stronger certificate) of regularity.
    regular = height_induces_cells
  end

  volumes = simplicial && indices_valid ?
    [simplex_normalized_volume(points, cell) for cell in cells] : Int[]
  unimodular = !isempty(volumes) && all(==(1), volumes)
  expected_volume = Int(normalized_volume(state.polytope))
  volume_closes = sum(volumes) == expected_volume

  flag = false
  if simplicial && all_points_used
    nonfaces = minimal_nonfaces(simplicial_complex(cells))
    flag = all(length(nonface) == 2 for nonface in nonfaces)
  end
  compatible = indices_valid && wall_compatible(points, cells, canonical_walls(state.walls))
  success = all((simplicial, all_points_used, regular, height_induces_cells,
                 unimodular, volume_closes, flag, compatible))
  return (;
    success, simplicial, all_points_used, regular, height_induces_cells,
    unimodular, volume_closes, flag, compatible, expected_volume,
  )
end

function polymake_regular_triangulation(points::Matrix{Int})
  homogeneous = hcat(ones(Int, size(points, 1)), points)
  configuration = Polymake.polytope.PointConfiguration(
    ; POINTS=Polymake.Matrix{Polymake.Rational}(homogeneous),
  )
  triangulations = Polymake.polytope.topcom_fine_and_regular_triangulations(configuration)
  isempty(triangulations) && error("polymake found no fine regular triangulation")
  triangulation = first(triangulations)
  return canonical_cells([
    Polymake.to_one_based_indexing(Vector{Int}(cell)) for cell in triangulation
  ])
end

"""Use Oscar's high-level triangulation routine, with a direct Polymake fallback.

The returned label records which entry point produced the candidate.  Both
candidates still pass through the same exact terminal audit.
"""
function backend_regular_triangulation(points::Matrix{Int})
  try
    return (
      cells=canonical_cells(only(regular_triangulation(points; full=true))),
      method=:oscar_regular_triangulation,
    )
  catch
    return (
      cells=polymake_regular_triangulation(points),
      method=:polymake_topcom_regular_triangulation,
    )
  end
end

function deterministic_noise(point, trial::Int, radius::Int)::Int
  payload = join(
    ("sha256_mod_v1", "820260817", string(trial), string.(collect(point))...),
    "|",
  )
  residue = zero(UInt64)
  for byte in sha256(payload)[1:8]
    residue = (residue << 8) | UInt64(byte)
  end
  return Int(residue % UInt64(2 * radius + 1)) - radius
end

function recipe_heights(
  points::Matrix{Int}, walls::Vector{IntRow}, coarse_scale::Int,
  trial::Int, noise_radius::Int,
)::Vector{Int}
  fine_scale = 2 * noise_radius + 1
  result = Int[]
  for point in eachrow(points)
    coarse = sum(abs(row_value(wall, point)) for wall in walls)
    quadratic = sum(big(coordinate)^2 for coordinate in point)
    value = big(coarse_scale) * coarse + big(fine_scale) * quadratic +
            deterministic_noise(point, trial, noise_radius)
    typemin(Int) <= value <= typemax(Int) || throw(OverflowError("terminal height overflow"))
    push!(result, Int(value))
  end
  return result
end

function certificate_if_valid(
  state::ProjectionState, points::Matrix{Int}, cells, heights,
  ; discovery_method::Symbol=:unspecified,
  discovery_metadata::AbstractDict=Dict{String,Any}(),
)
  canonical = canonical_cells(cells)
  integer_heights = Int.(heights)
  audit = audit_terminal(state, points, canonical, integer_heights)
  audit.success || return nothing
  return TerminalCertificate(
    points, canonical, integer_heights, canonical_walls(state.walls),
    audit.expected_volume, discovery_method,
    Dict{String,Any}(String(key) => value for (key, value) in discovery_metadata),
  )
end

function interval_terminal(state::ProjectionState)::TerminalCertificate
  points = sorted_lattice_points(state.polytope)
  cells = [[index, index + 1] for index in 1:(size(points, 1) - 1)]
  heights = [points[index, 1]^2 for index in 1:size(points, 1)]
  certificate = certificate_if_valid(
    state, points, cells, heights;
    discovery_method=:integral_interval,
    discovery_metadata=Dict("height_formula" => "x^2"),
  )
  certificate === nothing && error("the integral interval audit failed")
  return certificate
end

"""
    find_terminal_triangulation(state; max_lattice_points=250, sat_fallback=true)

Find and certify a regular unimodular flag triangulation using every lattice
point of a terminal of dimension at most four.  Oscar performs the standard
polyhedral computations; deterministic wall-refining heights are tried when a
generic backend triangulation is incompatible with the carried subdivision.
"""
function find_terminal_triangulation(
  state::ProjectionState;
  max_lattice_points::Int=250,
  height_trials::Int=24,
  sat_fallback::Bool=true,
  sat_first::Bool=false,
  sat_only::Bool=false,
  sat_neighborhood::Symbol=:support,
  sat_eager_cubic::Bool=false,
  sat_skip_coherence_backend_errors::Bool=false,
  sat_max_rounds::Int=500,
  sat_timeout_seconds::Union{Nothing,Real}=60.0,
  sat_statistics::Union{Nothing,Vector{CarrierSATStatistics}}=nothing,
  deadline_epoch::Union{Nothing,Float64}=nothing,
  seed_options::NamedTuple=DEFAULT_SEED_OPTIONS,
)
  check_terminal_deadline() = begin
    deadline_epoch === nothing || time() <= deadline_epoch || throw(InterruptException())
    nothing
  end
  remaining_sat_timeout() = begin
    deadline_epoch === nothing && return sat_timeout_seconds
    remaining = max(0.001, deadline_epoch - time())
    sat_timeout_seconds === nothing ? remaining : min(Float64(sat_timeout_seconds), remaining)
  end
  check_terminal_deadline()
  d = ambient_dim(state.polytope)
  d == 1 && return interval_terminal(state)
  d in (2, 3, 4) || return nothing
  points = sorted_lattice_points(state.polytope)
  size(points, 1) <= max_lattice_points || return nothing

  sat_attempted = false
  if sat_fallback && sat_first && d >= 3
    check_terminal_deadline()
    outcome = carrier_sat_triangulation(
      state; max_rounds=sat_max_rounds, timeout_seconds=remaining_sat_timeout(),
      neighborhood=sat_neighborhood,
      eager_cubic=sat_eager_cubic,
      skip_coherence_backend_errors=sat_skip_coherence_backend_errors,
    )
    sat_attempted = true
    sat_statistics === nothing || push!(sat_statistics, outcome.statistics)
    outcome.certificate !== nothing && return outcome.certificate
    sat_only && return nothing
  end

  try
    check_terminal_deadline()
    candidate = backend_regular_triangulation(points)
    subdivision = subdivision_of_points(points, candidate.cells)
    heights = min_weights(subdivision)
    certificate = certificate_if_valid(
      state, points, candidate.cells, heights;
      discovery_method=candidate.method,
    )
    certificate !== nothing && return certificate
  catch
    # A backend failure is a search failure, never a mathematical conclusion.
  end

  # In dimensions three and four, testing hundreds of generic heights can require many
  # large lower-hull computations.  The carrier method is usually both more
  # direct and faster, and its positive result is audited in exactly the same
  # way below.
  if sat_fallback && d >= 3 && !sat_attempted
    check_terminal_deadline()
    outcome = carrier_sat_triangulation(
      state; max_rounds=sat_max_rounds, timeout_seconds=remaining_sat_timeout(),
      neighborhood=sat_neighborhood,
      eager_cubic=sat_eager_cubic,
      skip_coherence_backend_errors=sat_skip_coherence_backend_errors,
    )
    sat_attempted = true
    sat_statistics === nothing || push!(sat_statistics, outcome.statistics)
    outcome.certificate !== nothing && return outcome.certificate
  end

  walls = canonical_walls(state.walls)
  coarse_scales = (1, 10^2, 10^4, 10^6, 10^8, 10^10, 10^12, 10^15, 10^18)
  for trial in 0:(height_trials - 1), coarse_scale in coarse_scales
    check_terminal_deadline()
    try
      heights = recipe_heights(points, walls, coarse_scale, trial, 1000)
      subdivision = subdivision_of_points(points, heights)
      cells = collect(maximal_cells(subdivision))
      certificate = certificate_if_valid(
        state, points, cells, heights;
        discovery_method=:deterministic_height_recipe,
        discovery_metadata=Dict(
          "trial" => trial,
          "coarse_scale" => coarse_scale,
          "noise_radius" => 1000,
        ),
      )
      certificate !== nothing && return certificate
    catch
      # Continue with the next exact integer height vector.
    end
  end

  if sat_fallback && !sat_attempted
    check_terminal_deadline()
    outcome = carrier_sat_triangulation(
      state; max_rounds=sat_max_rounds, timeout_seconds=remaining_sat_timeout(),
      neighborhood=sat_neighborhood,
      eager_cubic=sat_eager_cubic,
      skip_coherence_backend_errors=sat_skip_coherence_backend_errors,
    )
    sat_statistics === nothing || push!(sat_statistics, outcome.statistics)
    outcome.certificate !== nothing && return outcome.certificate
  end

  # The diversified metric seed (MetricSeed.jl): lower hulls of random wall-protected
  # quadratic heights, then the best-ranked seeds as starting carriers of the SAT.  Off
  # unless `seed_options.candidates > 0`; it is the strategy that settled the metric-seed
  # cases of dimensions 8 and 9.
  if seed_options.candidates > 0
    check_terminal_deadline()
    certificate = metric_seed_triangulation(
      state; options=seed_options, deadline_epoch, sat_statistics,
      skip_coherence_backend_errors=sat_skip_coherence_backend_errors,
    )
    certificate !== nothing && return certificate
  end
  return nothing
end
