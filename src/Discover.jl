# The discovery pipeline: one program for every smooth Fano polytope of dimension ≤ 9.
#
#   stage 1  structural constructions (type A, interval and Cartesian products, unit chimneys,
#            simplex fibers, one noncoordinate chimney), children recursively, leaves citing the
#            catalog only below the polytope's dimension                        (portfolio layer)
#   stage 2  projection search — input coordinates, smooth-vertex coordinates, admissible
#            directions — with the terminal battery (carrier SAT, Oscar/polymake regular
#            triangulation, deterministic height recipe) at every state of low dimension, in
#            three passes of increasing budget (`PROJECTION_PASSES`): dimension-3 terminals
#            with the 2026 dimension-8 run's caps, dimension-4 terminals with the dimension-9
#            search lane's caps, then the escalation caps of the dimension-9 descent lanes
#                                                                                   (HPPS engine)
#   stage 3  seed escalation: the lowest states (dimension ≤ 4) once more, each with the
#            diversified metric seed (MetricSeed.jl) under the dimension-9 seed lane's budget
#   stage 4  hard: the lowest states (dimension ≤ 6) are written as qtn problem files for the
#            height search in src/height_search; `certificate_from_heights` turns its answer into a
#            projection certificate                                              (HPPS.QTNBridge)
#
# The stages are the campaign's lanes in the order they were run: stage 2 is the main lane
# (median 15 s per case), stage 3 the seed lane that settled 319 of the cases it left open, and
# stage 4 the 37 hardest.  The two transportation polytopes T(3,4) and T(3,5) are not searched
# here: their direct certificates are recorded once (special/Transportation.jl).  `reproduce`
# redoes a case from its ledger row: the recorded normalization and chain are replayed and only
# the terminal is searched again, so a reproduction costs seconds to minutes, not the search.

"""
Stage 2, first pass: the 2026 dimension-8 run's caps (the HPPS engine's defaults) — terminals
of dimension ≤ 3 only, so the search descends one step further before it tries anything
expensive.  This pass alone settled every nonquick eight-dimensional case.
"""
const MAIN_LANE_3 = (;
  terminal_dimension=3,
  max_search_nodes=1_000,
  max_combinations=2_000_000,
  max_lattice_points=250,
  smooth_normalizations=true,
  recursive_direction_search=false,
  height_trials=24,
  sat_fallback=true,
  sat_max_rounds=500,
  sat_timeout_seconds=60.0,
  sat_skip_coherence_backend_errors=true,
  seed_options=QT.seed_options(candidates=0),
)

"""Stage 2, second pass: the dimension-9 search lane: dimension-4 terminals, 30 s SAT."""
const MAIN_LANE_4 = merge(MAIN_LANE_3, (; terminal_dimension=4, sat_timeout_seconds=30.0))

"""
Stage 2, third pass: the escalation caps of the dimension-9 descent and portfolio lanes:
10,000 search states, 5,000,000 arrangement subsets, terminals of
≤ 3,000 points, 20,000 SAT rounds / 30 minutes, admissible directions recursively.  Also the
caps `reproduce` uses for a terminal search and stages 3–4 use for the descent.
"""
const DEFAULT_PROJECTION_OPTIONS = (;
  terminal_dimension=4,
  max_search_nodes=10_000,
  max_combinations=5_000_000,
  max_lattice_points=3_000,
  smooth_normalizations=true,
  recursive_direction_search=true,
  height_trials=24,
  sat_fallback=true,
  sat_max_rounds=20_000,
  sat_timeout_seconds=1800.0,
  sat_skip_coherence_backend_errors=true,
  seed_options=QT.seed_options(candidates=0),
)

"""The passes of stage 2 in order, each with its wall-clock budget per case."""
const PROJECTION_PASSES = (
  (; name="main lane, dimension-3 terminals", options=MAIN_LANE_3, seconds=120.0),
  (; name="main lane, dimension-4 terminals", options=MAIN_LANE_4, seconds=120.0),
  (; name="escalation", options=DEFAULT_PROJECTION_OPTIONS, seconds=14_400.0),
)

"""
    with_budget(f, deadline_epoch, seconds) -> f's value, or `nothing` when the budget ran out

Run `f(local_deadline)` with `local_deadline = min(deadline_epoch, now + seconds)`.  The engine
signals a passed deadline with `InterruptException`; one that arrives at the local deadline is
this pass's budget running out, one that arrives earlier (a real interrupt) or after the
caller's own deadline is rethrown.
"""
function with_budget(f, deadline_epoch::Union{Nothing,Float64}, seconds::Union{Nothing,Real})
  local_deadline = seconds === nothing ? deadline_epoch :
    (deadline_epoch === nothing ? time() + Float64(seconds) : min(deadline_epoch, time() + Float64(seconds)))
  try
    return f(local_deadline)
  catch error
    error isa InterruptException || rethrow()
    local_deadline !== nothing && time() >= local_deadline - 0.5 || rethrow()
    deadline_epoch !== nothing && time() >= deadline_epoch - 0.5 && rethrow()
    return nothing
  end
end

"""
The seed lane (stage 3): up to `max_states` lowest states of dimension ≤ `terminal_dimension`
and ≤ `max_lattice_points` points, each given the diversified metric seed with the lane's
settings (200 candidates, the 8 best as SAT carriers, 30 minutes per state).
"""
const DEFAULT_SEED_ESCALATION = (;
  max_states=4,
  max_lattice_points=3_000,
  options=QT.seed_options(candidates=200, keep=8),
)

"""
    discover(input; identifier="input", dimension=nothing, source_class=:smooth_reflexive,
             stages=4, projection=(;), passes=PROJECTION_PASSES, seed_escalation=(;),
             hard_directory=nothing, deadline_epoch=nothing, export_only=false)

Run the pipeline on a facet system (rows `b + a·x ≥ 0`, a `FacetSystem`, or an Oscar
polytope).  `dimension` is the dimension the case belongs to (the catalog is cited only below
it); it defaults to the input's dimension.  `stages` = 1 (structural only), 2 (+ the projection
search, `passes` in order), 3 (+ metric seeds on the lowest states), 4 (+ export of hard states
to `hard_directory`).  `projection` overrides entries of every pass's options (and of the caps
stages 3–4 use), `seed_escalation` entries of `DEFAULT_SEED_ESCALATION`.  Each pass stops at its
budget and the next one starts; `deadline_epoch` bounds the whole run.  `export_only` runs stage 4
alone (for a case whose search already ran out of budget).  Returns `(; status, kind,
certificate, result, problems)` with `status` ∈ `:proved`, `:needs_qtn`, `:inconclusive`.
"""
function discover(
  input;
  identifier::AbstractString="input",
  dimension::Union{Nothing,Int}=nothing,
  source_class::Symbol=:smooth_reflexive,
  stages::Int=4,
  projection::NamedTuple=(;),
  passes=PROJECTION_PASSES,
  seed_escalation::NamedTuple=(;),
  hard_directory::Union{Nothing,AbstractString}=nothing,
  hard_max_dimension::Int=6,
  deadline_epoch::Union{Nothing,Float64}=nothing,
  export_only::Bool=false,
)
  system = input isa FacetSystem ? input : facet_system(input)
  d = dimension === nothing ? QuadraticTriangulations.dimension(system) : dimension
  problems = String[]
  inconclusive(result) = (; status=:inconclusive, kind=nothing, certificate=nothing, result, problems)
  full = nothing
  caps = merge(DEFAULT_PROJECTION_OPTIONS, projection)

  # `export_only`: stage 4 alone (the lowest states of a case whose stages 1-3 already ran out of
  # budget are written for the qtn height search without searching again)
  if !export_only
  # stage 1
  quick = prove(system; identifier=String(identifier), source_class,
                options=discovery_options(d; fallback=false, deadline_epoch))
  quick.decision == :proved_yes &&
    return (; status=:proved, kind=:structural, certificate=quick.certificate, result=quick, problems)
  stages >= 2 || return inconclusive(quick)

  # stage 2: the passes in order, each within its budget
  for pass in passes
    options = merge(pass.options, projection)
    result = with_budget(deadline_epoch, pass.seconds) do local_deadline
      prove(system; identifier=String(identifier), source_class,
            options=discovery_options(d; fallback=true, deadline_epoch=local_deadline,
                                      fallback_options=(; options..., deadline_epoch=local_deadline)))
    end
    result === nothing && continue          # budget spent
    full = result
    full.decision == :proved_yes &&
      return (; status=:proved, kind=:projection, certificate=full.certificate, result=full, problems)
  end
  stages >= 3 || return inconclusive(full)

  # stage 3
  P = integral_oscar_polytope(system)
  escalation = merge(DEFAULT_SEED_ESCALATION, seed_escalation)
  floor = QT.lowest_states(P; max_dimension=caps.terminal_dimension,
                           max_combinations=caps.max_combinations, deadline_epoch)
  hpps = seed_escalation_certificate(P, String(identifier), floor; escalation,
                                     max_combinations=caps.max_combinations, deadline_epoch)
  hpps !== nothing && return (; status=:proved, kind=:projection,
    certificate=wrap_projection(system, source_class, hpps; note="terminal by the diversified metric seed (stage 3)"),
    result=full, problems)
  stages >= 4 && hard_directory !== nothing || return inconclusive(full)
  end  # !export_only
  hard_directory === nothing && return inconclusive(full)

  # stage 4
  P = integral_oscar_polytope(system)
  states = QT.lowest_states(P; max_dimension=hard_max_dimension,
                            max_combinations=caps.max_combinations, deadline_epoch)
  isempty(states) && return inconclusive(full)
  mkpath(hard_directory)
  for (k, entry) in enumerate(states[1:min(3, length(states))])
    path = joinpath(hard_directory, "$(identifier).state$(k).qtn_problem.json")
    QT.write_qtn_problem(path, P, identifier, entry.maps, entry.state)
    push!(problems, path)
  end
  return (; status=:needs_qtn, kind=nothing, certificate=nothing, result=full, problems)
end

"""
Stage 3: the metric seed on the lowest states, in order of (dimension, lattice points); the
first terminal found is chained back to `P` and replayed.  `nothing` when no state yields one.
"""
function seed_escalation_certificate(P::Polyhedron, identifier::String, states;
                                     escalation::NamedTuple=DEFAULT_SEED_ESCALATION,
                                     max_combinations::Int=5_000_000,
                                     deadline_epoch::Union{Nothing,Float64}=nothing)
  tried = 0
  for entry in states
    tried >= escalation.max_states && break
    size(QT.sorted_lattice_points(entry.state.polytope), 1) <= escalation.max_lattice_points || continue
    tried += 1
    terminal = QT.metric_seed_triangulation(entry.state; options=escalation.options, deadline_epoch)
    terminal === nothing && continue
    hpps = QT.chain_certificate(P, identifier, entry.maps, terminal; max_combinations)
    report = QT.verify_certificate(P, hpps; max_combinations)
    report.passed || error("$identifier: the seed-lane certificate failed replay: " * report.message)
    return hpps
  end
  return nothing
end

"""Wrap a projection certificate as the portfolio's fallback node (the uniform on-disk kind)."""
function wrap_projection(system::FacetSystem, source_class::Symbol, hpps::QT.HPPSCertificate; note="")
  return PortfolioCertificate(
    hpps.identifier, :hpps_dlfmr_fallback, system, source_class,
    Dict{String,Any}("engine" => "QuadraticTriangulations.jl 0.3", "note" => note),
    PortfolioCertificate[], hpps,
  )
end

"""
    finish_qtn(problem_path, heights_path; max_combinations=5_000_000) -> PortfolioCertificate

Complete a hard case: read the qtn problem written by `discover` and the height vector qtn
produced, build and replay the projection certificate, and wrap it.
"""
function finish_qtn(problem_path::AbstractString, heights_path::AbstractString;
                    source_class::Symbol=:smooth_reflexive, max_combinations::Int=5_000_000)
  problem = QT.read_qtn_problem(problem_path)
  heights = QT.read_qtn_heights(heights_path)
  hpps = QT.certificate_from_heights(problem.polytope, problem.identifier, problem.maps, heights;
                                     max_combinations, metadata=Dict("heights_file" => basename(heights_path)))
  report = QT.verify_certificate(problem.polytope, hpps; max_combinations)
  report.passed || error("the assembled certificate failed replay: " * report.message)
  return wrap_projection(facet_system(problem.polytope), source_class, hpps; note="terminal heights from the qtn search")
end

"""
    reproduce(input, row; identifier, source_class=:smooth_reflexive, projection=(;))

Redo a case from its ledger row.  Structural rows rerun the structural stage; projection rows
replay the recorded normalization and chain and search only the terminal again.
"""
function reproduce(input, row::AbstractDict; identifier::AbstractString=String(row["id"]),
                   source_class::Symbol=:smooth_reflexive, projection::NamedTuple=(;),
                   deadline_epoch::Union{Nothing,Float64}=nothing)
  system = input isa FacetSystem ? input : facet_system(input)
  d = dimension(system)
  class = String(row["class"])
  if class == "structural"
    return discover(system; identifier, dimension=d, source_class, stages=1, deadline_epoch)
  elseif class == "projection"
    normalization, coordinates = parse_chain(String(row["chain"]), d)
    P = integral_oscar_polytope(system)
    options = merge(DEFAULT_PROJECTION_OPTIONS, projection)
    initial = QT.ProjectionState(QT.transform_polytope(P, normalization), QT.IntRow[])
    state = initial
    for coordinate in coordinates
      target, audit = QT.project_state(state, coordinate; max_combinations=options.max_combinations, deadline_epoch)
      audit.integral || error("the recorded chain has a nonintegral step")
      state = target
    end
    seeds = get(row, "terminal_method", "") == "diversified_metric_seed" ?
      DEFAULT_SEED_ESCALATION.options : options.seed_options
    terminal = with_budget(deadline_epoch, nothing) do local_deadline
      QT.find_terminal_triangulation(
        state; max_lattice_points=options.max_lattice_points, height_trials=options.height_trials,
        sat_fallback=options.sat_fallback, sat_max_rounds=options.sat_max_rounds,
        sat_timeout_seconds=options.sat_timeout_seconds,
        sat_skip_coherence_backend_errors=options.sat_skip_coherence_backend_errors,
        deadline_epoch=local_deadline, seed_options=seeds,
      )
    end
    terminal === nothing && return (; status=:inconclusive, kind=nothing, certificate=nothing, result=nothing, problems=String[])
    kind_text = strip(get(row, "normalization", ""))
    kind = Symbol(isempty(kind_text) ? "input" : kind_text)
    hpps = QT.build_certificate(P, String(identifier), kind, normalization,
                                initial, coordinates, terminal; max_combinations=options.max_combinations)
    report = QT.verify_certificate(P, hpps; max_combinations=options.max_combinations)
    report.passed || error("replay of the reproduced certificate failed: " * report.message)
    return (; status=:proved, kind=:projection, certificate=wrap_projection(system, source_class, hpps; note="reproduced from the ledger chain"),
            result=nothing, problems=String[])
  else
    error("direct certificates are recorded, not searched: see transportation/")
  end
end

# ---------------------------------------------------------------------------
# ledger rows
# ---------------------------------------------------------------------------
"""The ledger's `route` token of a projection certificate's normalization kind."""
const ROUTE_OF_NORMALIZATION = Dict(
  "input" => "coordinates", "smooth_vertex" => "smooth_vertex",
  "admissible_direction_chain" => "admissible_directions", "facet_matroid" => "facet_matroid",
)
route_of(kind::Symbol) = get(ROUTE_OF_NORMALIZATION, String(kind), String(kind))
"""`chain` column: `<normalization rows, ';'-separated, ','-separated entries>|<deleted coordinates>` (matrix part empty for the identity)."""
function format_chain(hpps::QT.HPPSCertificate)
  d = size(hpps.normalization, 1)
  identity = hpps.normalization == [Int(i == j) for i in 1:d, j in 1:d]
  matrix_part = identity ? "" : join((join(row, ',') for row in eachrow(hpps.normalization)), ';')
  return matrix_part * "|" * join((step.deleted_coordinate for step in hpps.steps), ',')
end

function parse_chain(text::AbstractString, d::Int)
  matrix_part, coordinate_part = split(text, '|'; limit=2)
  normalization = isempty(matrix_part) ? [Int(i == j) for i in 1:d, j in 1:d] :
    reduce(vcat, [permutedims(parse.(Int, split(row, ','))) for row in split(matrix_part, ';')])
  coordinates = isempty(strip(coordinate_part)) ? Int[] : parse.(Int, split(coordinate_part, ','))
  return normalization, coordinates
end

"""The ledger row of a verified certificate at `path` (relative path as stored)."""
function ledger_row(certificate, path::AbstractString; sha256_hex::AbstractString="")
  row = Dict{String,String}(column => "" for column in LEDGER_COLUMNS)
  row["certificate"] = path
  row["sha256"] = sha256_hex
  if certificate isa QT.DirectCertificate
    row["id"] = certificate.identifier
    row["class"] = "direct"
    row["route"] = String(get(certificate.provenance, "route", "direct_search"))
    row["terminal_dim"] = string(size(certificate.points, 2))
    row["terminal_method"] = "direct"
  elseif certificate isa QT.HPPSCertificate
    row["id"] = certificate.identifier
    row["class"] = "projection"
    row["route"] = route_of(certificate.normalization_kind)
    row["normalization"] = String(certificate.normalization_kind)
    row["chain"] = format_chain(certificate)
    row["terminal_dim"] = string(size(certificate.terminal.points, 2))
    row["terminal_method"] = String(certificate.terminal.discovery_method)
  else
    row["id"] = certificate.identifier
    if certificate.hpps === nothing
      row["class"] = "structural"
      row["route"] = String(certificate.method)
    else
      inner = ledger_row(certificate.hpps, path; sha256_hex)
      for key in ("class", "route", "normalization", "chain", "terminal_dim", "terminal_method")
        row[key] = inner[key]
      end
    end
  end
  return row
end
