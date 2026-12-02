const CarrierPair = NTuple{2,Int}
const CarrierSum = Tuple{Vararg{Int}}
const CarrierSupport = Tuple{Vararg{Int}}

struct CoherenceBackendError <: Exception
  status
end

Base.showerror(io::IO, error::CoherenceBackendError) =
  print(io, "HiGHS returned ", error.status, " for quadratic coherence")

"""Level-2 fibers and their Boolean edge variables."""
struct DegreeTwoCarriers
  pair_fibers::Dict{CarrierSum,Vector{CarrierPair}}
  choices::Vector{Vector{CarrierPair}}
  pair_to_fiber::Dict{CarrierPair,Int}
  pair_to_variable::Dict{CarrierPair,Int}
  variable_to_pair::Vector{CarrierPair}
end

point_sum(a, b) = Tuple(a[k] + b[k] for k in eachindex(a))
point_sum(a, b, c) = Tuple(a[k] + b[k] + c[k] for k in eachindex(a))

function degree_two_carriers(points::Matrix{Int})
  fibers = Dict{CarrierSum,Vector{CarrierPair}}()
  n = size(points, 1)
  for i in 1:n, j in i:n
    target = point_sum(view(points, i, :), view(points, j, :))
    push!(get!(fibers, target, CarrierPair[]), (i, j))
  end
  diagonal_sums = Set(Tuple(2 .* collect(point)) for point in eachrow(points))
  choices = Vector{CarrierPair}[]
  pair_to_fiber = Dict{CarrierPair,Int}()
  pair_to_variable = Dict{CarrierPair,Int}()
  variable_to_pair = CarrierPair[]
  for target in sort!(collect(keys(fibers)))
    target in diagonal_sums && continue # its unique carrier is a vertex
    candidates = [pair for pair in fibers[target] if pair[1] != pair[2]]
    isempty(candidates) && error("level-2 fiber $target has no edge carrier")
    push!(choices, candidates)
    fiber = length(choices)
    for pair in candidates
      pair_to_fiber[pair] = fiber
      push!(variable_to_pair, pair)
      pair_to_variable[pair] = length(variable_to_pair)
    end
  end
  return DegreeTwoCarriers(
    fibers, choices, pair_to_fiber, pair_to_variable, variable_to_pair,
  )
end

"""Incremental clause store solved by a crash-isolated command-line SAT process."""
mutable struct IncrementalPicoSAT
  clause_data::Vector{Vector{Int}}
  variables::Int
  clauses::Int
  preferred_true::BitSet
  model::BitVector
  propagations::UInt64
  handle::Ptr{Cvoid}
  synced_clauses::Int
  phase_snapshot::BitSet
end

IncrementalPicoSAT() = IncrementalPicoSAT(
  Vector{Int}[], 0, 0, BitSet(), BitVector(), UInt64(0),
  C_NULL, 0, BitSet(),
)

function Base.close(solver::IncrementalPicoSAT)
  solver.handle == C_NULL || ccall(
    (:picosat_reset, PicoSAT_jll.libpicosat), Cvoid, (Ptr{Cvoid},), solver.handle,
  )
  solver.handle = C_NULL
  return nothing
end

function add_clause!(solver::IncrementalPicoSAT, clause)
  parsed = Int[]
  for literal in collect(clause)
    literal == 0 && throw(ArgumentError("zero is not a SAT literal"))
    solver.variables = max(solver.variables, abs(Int(literal)))
    push!(parsed, Int(literal))
  end
  push!(solver.clause_data, parsed)
  solver.clauses += 1
end

sat_propagations(solver::IncrementalPicoSAT) = solver.propagations

function initialize_incremental_picosat!(solver::IncrementalPicoSAT)
  solver.handle == C_NULL || return
  solver.handle = ccall(
    (:picosat_init, PicoSAT_jll.libpicosat), Ptr{Cvoid}, (),
  )
  solver.handle == C_NULL && error("PicoSAT failed to initialize")
  solver.phase_snapshot = copy(solver.preferred_true)
end

function solve_incremental_picosat!(solver::IncrementalPicoSAT, timeout_seconds)
  initialize_incremental_picosat!(solver)
  solver.preferred_true == solver.phase_snapshot || error(
    "incremental PicoSAT phases cannot change after the first solve",
  )
  for clause in @view solver.clause_data[(solver.synced_clauses + 1):end]
    for literal in clause
      mapped = abs(literal) in solver.phase_snapshot ? -literal : literal
      ccall(
        (:picosat_add, PicoSAT_jll.libpicosat), Cint,
        (Ptr{Cvoid}, Cint), solver.handle, mapped,
      )
    end
    ccall(
      (:picosat_add, PicoSAT_jll.libpicosat), Cint,
      (Ptr{Cvoid}, Cint), solver.handle, 0,
    )
  end
  solver.synced_clauses = length(solver.clause_data)
  propagation_limit = if timeout_seconds === nothing
    typemax(UInt64)
  else
    current = ccall(
      (:picosat_propagations, PicoSAT_jll.libpicosat), UInt64,
      (Ptr{Cvoid},), solver.handle,
    )
    additional = UInt64(max(1, round(Int, timeout_seconds * 10_000_000)))
    current > typemax(UInt64) - additional ? typemax(UInt64) : current + additional
  end
  ccall(
    (:picosat_set_propagation_limit, PicoSAT_jll.libpicosat), Cvoid,
    (Ptr{Cvoid}, UInt64), solver.handle, propagation_limit,
  )
  status = ccall(
    (:picosat_sat, PicoSAT_jll.libpicosat), Cint,
    (Ptr{Cvoid}, Cint), solver.handle, -1,
  )
  solver.propagations = ccall(
    (:picosat_propagations, PicoSAT_jll.libpicosat), UInt64,
    (Ptr{Cvoid},), solver.handle,
  )
  if status == 10
    solver.model = falses(solver.variables)
    for variable in 1:solver.variables
      value = ccall(
        (:picosat_deref, PicoSAT_jll.libpicosat), Cint,
        (Ptr{Cvoid}, Cint), solver.handle, variable,
      )
      solver.model[variable] = value > 0
    end
    return :satisfiable
  end
  empty!(solver.model)
  return status == 20 ? :unsatisfiable : :unknown
end

function run_sat_backend(path::AbstractString, timeout_seconds)
  backend = lowercase(get(ENV, "QTRI_SAT_SOLVER", "picosat"))
  if backend == "picosat"
    arguments = String[PicoSAT_jll.picosat_path, "-v", "--plain", "-i", "0"]
    timeout_seconds === nothing || append!(arguments, ["-L", string(max(1, ceil(Int, timeout_seconds)))])
    push!(arguments, path)
    return read(ignorestatus(Cmd(arguments)), String)
  elseif backend == "cryptominisat"
    executable_override = get(ENV, "QTRI_CRYPTOMINISAT_PATH", "")
    library_path = get(ENV, "QTRI_CRYPTOMINISAT_LIBRARY_PATH", "")
    if !isempty(executable_override)
      arguments = String[executable_override, "--verb=1", "--threads=1"]
      timeout_seconds === nothing || append!(
        arguments, ["--maxtime", string(timeout_seconds)],
      )
      push!(arguments, path)
      command = Cmd(arguments)
      isempty(library_path) || (command = addenv(
        command, "DYLD_LIBRARY_PATH" => library_path,
      ))
      return read(ignorestatus(command), String)
    end
    # Load this optional backend only when requested.  Keeping it out of module
    # initialization lets the PicoSAT path work on platforms without CMS.
    cms = Base.require(Base.PkgId(
      Base.UUID("cf02a7a8-8cd0-5932-97be-477f95a4d9ce"), "CryptoMiniSat_jll",
    ))
    callback = function(executable)
      arguments = String[executable, "--verb=1", "--threads=1"]
      timeout_seconds === nothing || append!(arguments, ["--maxtime", string(timeout_seconds)])
      push!(arguments, path)
      read(ignorestatus(Cmd(arguments)), String)
    end
    return Base.invokelatest(cms.cryptominisat5, callback)
  end
  throw(ArgumentError("QTRI_SAT_SOLVER must be picosat or cryptominisat"))
end

function solve!(solver::IncrementalPicoSAT; timeout_seconds::Union{Nothing,Real}=60.0)::Symbol
  timeout_seconds === nothing || timeout_seconds > 0 ||
    throw(ArgumentError("SAT timeout must be positive"))
  lowercase(get(ENV, "QTRI_SAT_SOLVER", "picosat")) == "picosat_incremental" &&
    return solve_incremental_picosat!(solver, timeout_seconds)
  output = mktemp() do path, io
    println(io, "p cnf $(solver.variables) $(solver.clauses)")
    for clause in solver.clause_data
      # Substitute x = !y for variables whose preferred x-phase is true;
      # PicoSAT's all-false initial phase for y then reproduces the seed graph.
      mapped = [abs(literal) in solver.preferred_true ? -literal : literal for literal in clause]
      println(io, join(mapped, ' '), " 0")
    end
    Base.close(io)
    return run_sat_backend(path, timeout_seconds)
  end
  for line in eachline(IOBuffer(output))
    matched = match(r"^c ([0-9]+) propagations$", strip(line))
    matched === nothing || (solver.propagations += parse(UInt64, matched.captures[1]))
  end
  if occursin("s SATISFIABLE", output)
    ymodel = falses(solver.variables)
    for line in eachline(IOBuffer(output))
      startswith(line, "v ") || continue
      for token in split(line)[2:end]
        literal = parse(Int, token)
        iszero(literal) && continue
        ymodel[abs(literal)] = literal > 0
      end
    end
    solver.model = ymodel
    return :satisfiable
  end
  empty!(solver.model)
  return occursin("s UNSATISFIABLE", output) ? :unsatisfiable : :unknown
end

sat_value(solver::IncrementalPicoSAT, variable::Int) =
  (variable in solver.preferred_true) ? !solver.model[variable] : solver.model[variable]

function set_phase!(solver::IncrementalPicoSAT, variable::Int, value::Bool)
  value ? push!(solver.preferred_true, variable) : delete!(solver.preferred_true, variable)
end

function seed_carriers(
  points, data, forbidden, walls;
  seed_edges=nothing,
  seed_heights=nothing,
  height_features=nothing,
  height_seed_coefficients=nothing,
)
  if seed_edges !== nothing
    selected = Set(canonical_pair(Tuple(Int.(edge))) for edge in seed_edges)
    result = CarrierPair[]
    for (fiber, choices) in enumerate(data.choices)
      matches = [pair for pair in choices if pair in selected && !(pair in forbidden)]
      length(matches) == 1 || throw(ArgumentError(
        "seed edges must select exactly one allowed carrier in fiber $fiber",
      ))
      push!(result, only(matches))
    end
    return result
  end
  seed_heights === nothing || length(seed_heights) == size(points, 1) ||
    throw(DimensionMismatch("seed height count must match the lattice points"))
  primary = if seed_heights !== nothing
    big.(seed_heights)
  elseif height_features === nothing
    quadratic = [sum(big(x)^2 for x in point) for point in eachrow(points)]
    wall_term = [sum((abs(row_value(wall, point)) for wall in walls); init=big(0))
                 for point in eachrow(points)]
    scale = 1 + 2 * (maximum(quadratic; init=big(0)) - minimum(quadratic; init=big(0)))
    # This coherent height refines every carried wall.  The quadratic term is
    # Delaunay and the powers-of-two term is only an infinitesimal tie breaker.
    [scale * wall_term[index] + quadratic[index] for index in eachindex(quadratic)]
  else
    coefficient_count = size(height_features, 2)
    coefficients = if height_seed_coefficients === nothing
      # A lexicographically generic point of the supplied height space.  The
      # base is larger than every possible digit difference between two
      # degree-two height sums, so distinct feature sums cannot tie.
      maximum_entry = maximum(abs, height_features; init=0)
      base = big(4maximum_entry + 3)
      [base^(index - 1) for index in 1:coefficient_count]
    else
      length(height_seed_coefficients) == coefficient_count ||
        throw(DimensionMismatch(
          "height seed coefficient count must match the height feature columns",
        ))
      big.(height_seed_coefficients)
    end
    [sum(big(height_features[row, column]) * coefficients[column]
         for column in 1:coefficient_count)
     for row in axes(height_features, 1)]
  end
  secondary = [-(big(1) << i) for i in 1:size(points, 1)]
  result = CarrierPair[]
  for fiber in data.choices
    allowed = [pair for pair in fiber if !(pair in forbidden)]
    isempty(allowed) && return nothing
    push!(result, argmin(pair -> (
      primary[pair[1]] + primary[pair[2]],
      secondary[pair[1]] + secondary[pair[2]],
    ), allowed))
  end
  return result
end

support_edges(support::CarrierSupport) = collect(combinations(collect(support), 2))
canonical_pair(pair) = pair[1] < pair[2] ? (pair[1], pair[2]) : (pair[2], pair[1])

function all_degree_three_sums(points, data)
  result = Set{CarrierSum}()
  for pair_sum in keys(data.pair_fibers), point in eachrow(points)
    push!(result, Tuple(pair_sum[k] + point[k] for k in eachindex(point)))
  end
  return result
end

"""Visit every irreducible degree-three monomial of the selected graph."""
function foreach_cubic_carrier(visit, points, edges)
  n, d = size(points)
  adjacency = [Set{Int}() for _ in 1:n]
  for (i, j) in edges
    push!(adjacency[i], j)
    push!(adjacency[j], i)
    visit(Tuple(2points[i, k] + points[j, k] for k in 1:d), (i, j))
    visit(Tuple(points[i, k] + 2points[j, k] for k in 1:d), (i, j))
  end
  for i in 1:n
    visit(Tuple(3points[i, k] for k in 1:d), (i,))
  end
  triangles = 0
  for (i, j) in edges
    # Iterating the smaller neighborhood avoids allocating an intersection
    # set for every edge.  The condition k > j visits each triangle once.
    smaller, larger = length(adjacency[i]) <= length(adjacency[j]) ?
      (adjacency[i], adjacency[j]) : (adjacency[j], adjacency[i])
    for k in smaller
      k > j && k in larger || continue
      triangles += 1
      visit(
        point_sum(view(points, i, :), view(points, j, :), view(points, k, :)),
        (i, j, k),
      )
    end
  end
  return triangles
end

"""List missing and repeated degree-three carriers for neighborhood setup."""
function cubic_audit(points, edges, all_sums)
  carriers = Dict{CarrierSum,Vector{CarrierSupport}}()
  triangles = foreach_cubic_carrier(points, edges) do target, support
    push!(get!(carriers, target, CarrierSupport[]), support)
  end
  missing = sort!(collect(setdiff(all_sums, keys(carriers))))
  duplicates = Dict(
    target => supports for (target, supports) in carriers if length(supports) > 1
  )
  return (; carriers, missing, duplicates, triangles)
end

"""
    cubic_duplicate_audit(points, edges)

Find repeated irreducible degree-three carriers without constructing all of
`3A`.  Only the first carrier of a sum is retained unless a repetition occurs.
"""
function cubic_duplicate_audit(points, edges)
  first_carrier = Dict{CarrierSum,CarrierSupport}()
  duplicates = Dict{CarrierSum,Vector{CarrierSupport}}()
  triangles = foreach_cubic_carrier(points, edges) do target, support
    if haskey(first_carrier, target)
      supports = get!(duplicates, target) do
        CarrierSupport[first_carrier[target]]
      end
      push!(supports, support)
    else
      first_carrier[target] = support
    end
  end
  return (; duplicates, triangles, carrier_count=length(first_carrier))
end

function supports_for_sum(target, points, data)
  found = Set{CarrierSupport}()
  for k in 1:size(points, 1)
    needed = Tuple(target[c] - points[k, c] for c in 1:size(points, 2))
    for (i, j) in get(data.pair_fibers, needed, CarrierPair[])
      push!(found, Tuple(sort!(unique([i, j, k]))))
    end
  end
  return found
end

"""Level-2 fibers occurring in a possible carrier of a level-3 defect."""
function flexible_neighborhood(audit, points, data; carrier_only::Bool=false)
  flexible = Set{Int}()
  if carrier_only
    for supports in values(audit.duplicates), support in supports,
        edge in support_edges(support)
      fiber = get(data.pair_to_fiber, canonical_pair(edge), 0)
      iszero(fiber) || push!(flexible, fiber)
    end
    return flexible
  end
  for target in Iterators.flatten((keys(audit.duplicates), audit.missing))
    for support in supports_for_sum(target, points, data)
      fibers = [get(data.pair_to_fiber, canonical_pair(edge), 0)
                for edge in support_edges(support)]
      all(!iszero, fibers) || continue
      union!(flexible, fibers)
    end
  end
  return flexible
end

"""Greedily open a small set of quadratic fibers hitting every seed conflict.

Each repeated cubic carrier contributes one conflict between its first support
and every other support. Changing any selected quadratic edge in the union of
those two supports destroys at least one conflicting carrier. A greedy set
cover therefore gives a much smaller exact initial SAT neighborhood than
opening every edge fiber occurring in every support.
"""
function duplicate_hitting_neighborhood(audit, data; multiplicity::Int=1)
  multiplicity > 0 || throw(ArgumentError("hitting multiplicity must be positive"))
  conflicts = Vector{Vector{Int}}()
  incidence = Dict{Int,Vector{Int}}()
  for supports in values(audit.duplicates), other in supports[2:end]
    fibers = Set{Int}()
    for support in (supports[1], other), edge in support_edges(support)
      fiber = get(data.pair_to_fiber, canonical_pair(edge), 0)
      iszero(fiber) || push!(fibers, fiber)
    end
    isempty(fibers) && error("a duplicate cubic carrier has no mutable edge fiber")
    push!(conflicts, sort!(collect(fibers)))
    conflict = length(conflicts)
    for fiber in fibers
      push!(get!(incidence, fiber, Int[]), conflict)
    end
  end

  # A cubic conflict can involve fewer distinct mutable fibers than the
  # requested neighborhood depth.  In that case opening every one of its
  # fibers is the strongest possible local relaxation.
  remaining = [min(multiplicity, length(conflict)) for conflict in conflicts]
  chosen = Set{Int}()
  while any(>(0), remaining)
    best_fiber = 0
    best_cover = -1
    best_choices = typemax(Int)
    for (fiber, members) in incidence
      fiber in chosen && continue
      cover = count(conflict -> remaining[conflict] > 0, members)
      choices = length(data.choices[fiber])
      if cover > best_cover ||
         (cover == best_cover && (choices, fiber) < (best_choices, best_fiber))
        best_fiber, best_cover, best_choices = fiber, cover, choices
      end
    end
    best_cover > 0 || error(
      "greedy duplicate hitting set stalled at multiplicity $multiplicity",
    )
    push!(chosen, best_fiber)
    for conflict in incidence[best_fiber]
      remaining[conflict] = max(0, remaining[conflict] - 1)
    end
  end
  return chosen
end

mutable struct CarrierEncoding
  solver::IncrementalPicoSAT
  points::Matrix{Int}
  data::DegreeTwoCarriers
  next_variable::Int
  pair_variables::Dict{CarrierPair,Int}
  fixed_true::Set{CarrierPair}
  seed::Vector{CarrierPair}
  flexible::Set{Int}
  forbidden::Set{CarrierPair}
  encoded_missing::Set{CarrierSum}
  duplicate_clauses::Set{Tuple{Vararg{Int}}}
end

function new_variable!(encoding::CarrierEncoding)
  encoding.next_variable = max(
    encoding.next_variable, encoding.solver.variables + 1,
  )
  result = encoding.next_variable
  encoding.next_variable += 1
  return result
end

function at_most_one!(encoding, literals)
  length(literals) <= 1 && return
  sequential = [new_variable!(encoding) for _ in 1:(length(literals) - 1)]
  add_clause!(encoding.solver, [-literals[1], sequential[1]])
  for i in 2:(length(literals) - 1)
    add_clause!(encoding.solver, [-literals[i], sequential[i]])
    add_clause!(encoding.solver, [-sequential[i - 1], sequential[i]])
    add_clause!(encoding.solver, [-literals[i], -sequential[i - 1]])
  end
  add_clause!(encoding.solver, [-literals[end], -sequential[end]])
end

function CarrierEncoding(solver, points, data, seed, flexible, forbidden)
  requested_fibers = sort!(collect(flexible))
  encoding = CarrierEncoding(
    solver, points, data, 1, Dict{CarrierPair,Int}(), Set(seed), seed,
    Set{Int}(), forbidden,
    Set{CarrierSum}(), Set{Tuple{Vararg{Int}}}(),
  )
  # Frozen fibers are constants, not SAT variables.  This distinction is
  # essential for large point configurations, where a local repair may touch
  # only a small fraction of millions of candidate carriers.
  for fiber in requested_fibers
    open_fiber!(encoding, fiber)
  end
  if isempty(requested_fibers)
    sentinel = new_variable!(encoding)
    add_clause!(solver, [sentinel])
    set_phase!(solver, sentinel, true)
  end
  return encoding
end

"""Move one frozen quadratic fiber into the compact live SAT neighborhood."""
function open_fiber!(encoding::CarrierEncoding, fiber::Int)
  fiber in encoding.flexible && return false
  1 <= fiber <= length(encoding.data.choices) || throw(BoundsError(
    encoding.data.choices, fiber,
  ))
  # The in-process backend retains phase state.  Restarting it here preserves
  # the clause store while permitting newly opened variables to inherit the
  # framing seed as their preferred phase.
  if encoding.solver.handle != C_NULL
    close(encoding.solver)
    encoding.solver.synced_clauses = 0
    empty!(encoding.solver.phase_snapshot)
  end
  push!(encoding.flexible, fiber)
  delete!(encoding.fixed_true, encoding.seed[fiber])
  choices = encoding.data.choices[fiber]
  literals = Int[]
  for pair in choices
    variable = get!(encoding.pair_variables, pair) do
      new_variable!(encoding)
    end
    push!(literals, variable)
    pair in encoding.forbidden && add_clause!(encoding.solver, [-variable])
    set_phase!(encoding.solver, variable, pair == encoding.seed[fiber])
  end
  add_clause!(encoding.solver, literals)
  at_most_one!(encoding, literals)
  return true
end

"""Open exactly the frozen fibers occurring in a certified obstruction."""
function open_blocker_fibers!(encoding::CarrierEncoding, edges)
  opened = false
  for edge in edges
    pair = canonical_pair(edge)
    fiber = get(encoding.data.pair_to_fiber, pair, 0)
    iszero(fiber) || fiber in encoding.flexible ||
      (opened |= open_fiber!(encoding, fiber))
  end
  return opened
end

function selected_edges(encoding)
  result = CarrierPair[]
  for (fiber, choices) in enumerate(encoding.data.choices)
    if !(fiber in encoding.flexible)
      push!(result, encoding.seed[fiber])
      continue
    end
    selected = [pair for pair in choices if
                sat_value(encoding.solver, encoding.pair_variables[pair])]
    length(selected) == 1 || error("SAT model violates a level-2 exactly-one constraint")
    push!(result, only(selected))
  end
  return result
end

function fixed_false(encoding, pair)
  pair in encoding.forbidden && return true
  fiber = get(encoding.data.pair_to_fiber, pair, 0)
  iszero(fiber) && return true
  return !(fiber in encoding.flexible) && pair != encoding.seed[fiber]
end

function add_duplicate!(encoding, first, second)
  first_term = support_term(encoding, first)
  second_term = support_term(encoding, second)
  (first_term === nothing || second_term === nothing) && return false
  variables = union(Set(first_term), Set(second_term))
  clause = Tuple(sort!([-variable for variable in variables]))
  clause in encoding.duplicate_clauses && return false
  push!(encoding.duplicate_clauses, clause)
  add_clause!(encoding.solver, clause)
  return true
end

"""Ensure a newly discovered duplicate clause contains a live SAT variable."""
function open_duplicate_fiber!(encoding::CarrierEncoding, first, second)
  candidates = Set{Int}()
  for support in (first, second), edge in support_edges(support)
    fiber = get(encoding.data.pair_to_fiber, canonical_pair(edge), 0)
    iszero(fiber) && continue
    fiber in encoding.flexible && return false
    push!(candidates, fiber)
  end
  isempty(candidates) && return false
  fiber = argmin(index -> (length(encoding.data.choices[index]), index), candidates)
  return open_fiber!(encoding, fiber)
end

function support_term(encoding, support)
  literals = Set{Int}()
  for edge in support_edges(support)
    pair = canonical_pair(edge)
    (!haskey(encoding.data.pair_to_variable, pair) || fixed_false(encoding, pair)) && return nothing
    pair in encoding.fixed_true || push!(literals, encoding.pair_variables[pair])
  end
  return Tuple(sort!(collect(literals)))
end

function add_missing!(encoding, target)
  target in encoding.encoded_missing && return false
  push!(encoding.encoded_missing, target)
  terms = Set{Tuple{Vararg{Int}}}()
  for support in supports_for_sum(target, encoding.points, encoding.data)
    term = support_term(encoding, support)
    term === nothing || push!(terms, term)
  end
  witnesses = Int[]
  for term in sort!(collect(terms))
    isempty(term) && return true
    if length(term) == 1
      push!(witnesses, only(term))
    else
      witness = new_variable!(encoding)
      push!(witnesses, witness)
      for literal in term
        add_clause!(encoding.solver, [-witness, literal])
      end
      add_clause!(encoding.solver, [witness; [-literal for literal in term]])
    end
  end
  add_clause!(encoding.solver, witnesses)
  return true
end

function block_edges!(encoding, edges)
  variables = unique([
    encoding.pair_variables[canonical_pair(edge)] for edge in edges
    if haskey(encoding.pair_variables, canonical_pair(edge))
  ])
  if isempty(variables)
    # The obstruction may involve only frozen carriers.  In that case this
    # local neighborhood is exhausted, represented by the empty SAT clause.
    variables = [
      encoding.pair_variables[pair] for pair in selected_edges(encoding)
      if !(pair in encoding.fixed_true)
    ]
  end
  add_clause!(encoding.solver, sort!(-variables))
end

"""Require a currently maximal undersized clique to break or acquire an extension."""
function add_nonmaximal_clique_cut!(encoding, clique)
  clause = Int[]
  for edge in support_edges(Tuple(clique))
    pair = canonical_pair(edge)
    pair in encoding.fixed_true && continue
    haskey(encoding.data.pair_to_variable, pair) || error(
      "a reported clique contains an unavailable edge",
    )
    push!(clause, -encoding.pair_variables[pair])
  end
  clique_set = Set(clique)
  for vertex in 1:size(encoding.points, 1)
    vertex in clique_set && continue
    term = Int[]
    possible = true
    for member in clique
      pair = canonical_pair((vertex, member))
      if !haskey(encoding.data.pair_to_variable, pair) ||
         fixed_false(encoding, pair)
        possible = false
        break
      end
      pair in encoding.fixed_true ||
        push!(term, encoding.pair_variables[pair])
    end
    possible || continue
    isempty(term) && return false
    if length(term) == 1
      push!(clause, only(term))
    else
      witness = new_variable!(encoding)
      push!(clause, witness)
      for literal in term
        add_clause!(encoding.solver, [-witness, literal])
      end
      add_clause!(encoding.solver, [witness; -term])
    end
  end
  add_clause!(encoding.solver, unique(clause))
  return true
end

function forbidden_wall_edges(points, walls)
  forbidden = Set{CarrierPair}()
  for i in 1:size(points, 1), j in (i + 1):size(points, 1), wall in walls
    row_value(wall, view(points, i, :)) * row_value(wall, view(points, j, :)) < 0 || continue
    push!(forbidden, (i, j))
    break
  end
  return forbidden
end

function affine_basis_indices(points)
  basis = [1]
  current_rank = 0
  for i in 2:size(points, 1)
    candidate = [points[j, :] .- points[1, :] for j in [basis[2:end]; i]]
    A = reduce(vcat, [reshape(row, 1, :) for row in candidate])
    new_rank = rank(matrix(QQ, A))
    new_rank > current_rank || continue
    push!(basis, i)
    current_rank = new_rank
    current_rank == size(points, 2) && break
  end
  length(basis) == size(points, 2) + 1 || error("point configuration is not full-dimensional")
  return basis
end

function coherence_rows(points, data, edges)
  selected = Set(edges)
  rows = Vector{Vector{Int}}()
  variables = Int[]
  for pairs in values(data.pair_fibers)
    carriers = [pair for pair in pairs if pair[1] == pair[2] || pair in selected]
    length(carriers) == 1 || error("level-2 fiber does not have a unique carrier")
    chosen = only(carriers)
    chosen_variable = get(data.pair_to_variable, chosen, 0)
    for competitor in pairs
      competitor == chosen && continue
      row = zeros(Int, size(points, 1))
      row[chosen[1]] += 1; row[chosen[2]] += 1
      row[competitor[1]] -= 1; row[competitor[2]] -= 1
      push!(rows, row)
      push!(variables, chosen_variable)
    end
  end
  return rows, variables
end

function integer_vector(point)
  scale = foldl(
    lcm, (BigInt(denominator(value)) for value in point); init=BigInt(1),
  )
  values = [BigInt(numerator(value * scale)) for value in point]
  common = foldl(gcd, abs.(values); init=0)
  common > 1 && (values .÷= common)
  return all(typemin(Int) <= value <= typemax(Int) for value in values) ?
         Int.(values) : values
end

function affine_function(row, variables)
  terms = MOI.ScalarAffineTerm{Float64}[]
  for column in eachindex(row)
    iszero(row[column]) ||
      push!(terms, MOI.ScalarAffineTerm(Float64(row[column]), variables[column]))
  end
  return MOI.ScalarAffineFunction(terms, 0.0)
end

"""Apply the optional per-solve limit for large numerical coherence LPs."""
function set_coherence_time_limit!(model)
  solver = get(ENV, "QTRI_COHERENCE_HIGHS_SOLVER", "")
  isempty(solver) || MOI.set(
    model, MOI.RawOptimizerAttribute("solver"), solver,
  )
  raw = get(ENV, "QTRI_COHERENCE_SOLVE_TIMEOUT_SECONDS", "")
  isempty(raw) && return model
  seconds = parse(Float64, raw)
  seconds > 0 || throw(ArgumentError(
    "QTRI_COHERENCE_SOLVE_TIMEOUT_SECONDS must be positive",
  ))
  MOI.set(model, MOI.TimeLimitSec(), seconds)
  return model
end

function highs_height_with_ray(A, basis)
  model = HiGHS.Optimizer()
  MOI.set(model, MOI.Silent(), true)
  set_coherence_time_limit!(model)
  variables = MOI.add_variables(model, size(A, 2))
  inequalities = Any[]
  for row in eachrow(A)
    push!(inequalities, MOI.add_constraint(
      model, affine_function(row, variables), MOI.LessThan(-1.0),
    ))
  end
  for index in basis
    MOI.add_constraint(model, variables[index], MOI.EqualTo(0.0))
  end
  MOI.optimize!(model)
  status = MOI.get(model, MOI.TerminationStatus())
  status == MOI.OPTIMAL &&
    return (
      [MOI.get(model, MOI.VariablePrimal(), variable) for variable in variables],
      nothing,
    )
  if status == MOI.INFEASIBLE
    ray = if isempty(basis) &&
             MOI.get(model, MOI.DualStatus()) == MOI.INFEASIBILITY_CERTIFICATE
      [-MOI.get(model, MOI.ConstraintDual(), constraint)
       for constraint in inequalities]
    else
      nothing
    end
    return nothing, ray
  end
  throw(CoherenceBackendError(status))
end

highs_height(A, basis) = first(highs_height_with_ray(A, basis))

function integerize_heights(heights, A)
  scale = 1_000
  while scale <= 10^12
    candidate = round.(Int, scale .* heights)
    all(A * candidate .<= -1) && begin
      common = foldl(gcd, abs.(candidate); init=0)
      if common > 1
        reduced = candidate .÷ common
        all(A * reduced .<= -1) && return reduced
      end
      return candidate
    end
    scale *= 10
  end
  error("could not reconstruct exact integer coherence heights")
end

function highs_positive_dependence(A; solver_override=nothing)
  m, n = size(A)
  model = HiGHS.Optimizer()
  MOI.set(model, MOI.Silent(), true)
  set_coherence_time_limit!(model)
  solver_override === nothing || MOI.set(
    model, MOI.RawOptimizerAttribute("solver"), solver_override,
  )
  lambda = MOI.add_variables(model, m)
  for variable in lambda
    MOI.add_constraint(model, variable, MOI.GreaterThan(0.0))
  end
  for column in 1:n
    MOI.add_constraint(
      model,
      MOI.ScalarAffineFunction([
        MOI.ScalarAffineTerm(Float64(A[row, column]), lambda[row])
        for row in 1:m if !iszero(A[row, column])
      ], 0.0),
      MOI.EqualTo(0.0),
    )
  end
  MOI.add_constraint(
    model,
    MOI.ScalarAffineFunction([
      MOI.ScalarAffineTerm(1.0, variable) for variable in lambda
    ], 0.0),
    MOI.EqualTo(1.0),
  )
  MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
  MOI.set(model, MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(),
          MOI.ScalarAffineFunction([
            MOI.ScalarAffineTerm(1e-9 * row, lambda[row]) for row in 1:m
          ], 0.0))
  MOI.optimize!(model)
  MOI.get(model, MOI.TerminationStatus()) == MOI.OPTIMAL ||
    error("HiGHS could not find a Farkas dependence")
  return [MOI.get(model, MOI.VariablePrimal(), variable) for variable in lambda]
end

function try_exact_positive_dependence(A, numerical)
  for tolerance in (1e-7, 1e-9, 1e-11, 1e-13)
    support = findall(>(tolerance), numerical)
    isempty(support) && continue
    nullity, kernel = nullspace(matrix(QQ, transpose(A[support, :])))
    nullity == 1 || continue
    vector = [kernel[row, 1] for row in 1:nrows(kernel)]
    all(<(0), vector) && (vector .*= -1)
    all(>(0), vector) || continue
    multipliers = integer_vector(vector)
    balance = transpose(A[support, :]) * multipliers
    all(iszero, balance) || continue
    return support, multipliers
  end
  return nothing
end

function exact_positive_dependence(A, numerical)
  result = try_exact_positive_dependence(A, numerical)
  result === nothing || return result
  error("the numerical Farkas support could not be reconstructed exactly")
end

function carrier_inequality_terms(chosen, competitor)
  coefficients = Dict{Int,Int}()
  coefficients[chosen[1]] = get(coefficients, chosen[1], 0) + 1
  coefficients[chosen[2]] = get(coefficients, chosen[2], 0) + 1
  coefficients[competitor[1]] = get(coefficients, competitor[1], 0) - 1
  coefficients[competitor[2]] = get(coefficients, competitor[2], 0) - 1
  return sort!([index => value for (index, value) in coefficients if !iszero(value)])
end

function exact_carrier_rows(specifications, point_count)
  rows = zeros(Int, length(specifications), point_count)
  for (row, specification) in enumerate(specifications)
    chosen, competitor, _ = specification
    for (index, value) in carrier_inequality_terms(chosen, competitor)
      rows[row, index] = value
    end
  end
  return rows
end

"""Solve a very large quadratic secondary cone by adding violated rows lazily.

Every row has at most four nonzero coefficients.  Keeping the millions of
unneeded rows out of both Julia and HiGHS is what makes transportation-scale
regularity checks practical.  An infeasible answer is returned only after an
exact positive dependence has been reconstructed on the small active support.
"""
function incremental_quadratic_coherence(
  points, data, edges;
  batch_size::Int=1_000,
)
  batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
  selected = Set(edges)
  chosen_by_sum = Dict{CarrierSum,CarrierPair}()
  for (target, pairs) in data.pair_fibers
    carriers = [pair for pair in pairs if pair[1] == pair[2] || pair in selected]
    length(carriers) == 1 || error("level-2 fiber does not have a unique carrier")
    chosen_by_sum[target] = only(carriers)
  end

  model = HiGHS.Optimizer()
  MOI.set(model, MOI.Silent(), true)
  set_coherence_time_limit!(model)
  heights = MOI.add_variables(model, size(points, 1))
  # Carrier inequalities annihilate every affine height function, leaving a
  # (d+1)-dimensional lineality space.  Fix one affine basis to zero.  Every
  # feasible height vector has a unique gauge-equivalent representative with
  # these values, while the bounded numerical model is much more stable.
  basis = affine_basis_indices(points)
  for index in basis
    MOI.add_constraint(model, heights[index], MOI.EqualTo(0.0))
  end
  # The gauge removes lineality but the feasible secondary cone still has
  # unbounded recession directions.  Minimize an L-infinity radius so every
  # incremental LP has a bounded optimal face.  The radius is unrestricted
  # above, hence this changes neither feasibility nor the carrier inequalities.
  radius = MOI.add_variable(model)
  MOI.add_constraint(model, radius, MOI.GreaterThan(0.0))
  for height in heights
    MOI.add_constraint(
      model,
      MOI.ScalarAffineFunction([
        MOI.ScalarAffineTerm(1.0, height),
        MOI.ScalarAffineTerm(-1.0, radius),
      ], 0.0),
      MOI.LessThan(0.0),
    )
    MOI.add_constraint(
      model,
      MOI.ScalarAffineFunction([
        MOI.ScalarAffineTerm(-1.0, height),
        MOI.ScalarAffineTerm(-1.0, radius),
      ], 0.0),
      MOI.LessThan(0.0),
    )
  end
  MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
  MOI.set(
    model,
    MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(),
    MOI.ScalarAffineFunction([MOI.ScalarAffineTerm(1.0, radius)], 0.0),
  )
  active = Set{Tuple{CarrierPair,CarrierPair}}()
  specifications = Tuple{CarrierPair,CarrierPair,Int}[]
  constraints = Any[]
  iteration = 0
  progress = lowercase(get(ENV, "QTRI_COHERENCE_PROGRESS", "false")) in
             ("true", "1", "yes")

  while true
    iteration += 1
    MOI.optimize!(model)
    status = MOI.get(model, MOI.TerminationStatus())
    if status == MOI.OTHER_ERROR
      primary = lowercase(get(ENV, "QTRI_COHERENCE_HIGHS_SOLVER", ""))
      fallback = primary == "ipm" ? "simplex" : "ipm"
      source = isempty(primary) ? "choose" : primary
      progress && begin
        println(
          "quadratic_coherence_backend_retry iteration=$iteration " *
          "from=$source to=$fallback",
        )
        flush(stdout)
      end
      MOI.set(model, MOI.RawOptimizerAttribute("solver"), fallback)
      MOI.optimize!(model)
      status = MOI.get(model, MOI.TerminationStatus())
    end
    progress && (iteration == 1 || iteration % 10 == 0) && begin
      println("quadratic_coherence_iteration=$iteration active_rows=$(length(constraints)) status=$status")
      flush(stdout)
    end
    if status == MOI.INFEASIBLE
      # Gauge and radius constraints make the model numerically stable but
      # their dual multipliers are irrelevant to a carrier-only Farkas cut.
      # Recover that cut in a separate dependence LP, then accept it only
      # after exact rational nullspace reconstruction below.
      all_rows = exact_carrier_rows(specifications, size(points, 1))
      numerical = highs_positive_dependence(all_rows; solver_override="simplex")
      for tolerance in (1e-7, 1e-9, 1e-11, 1e-13)
        support = findall(>(tolerance), numerical)
        isempty(support) && continue
        A = exact_carrier_rows(specifications[support], size(points, 1))
        dependence = try_exact_positive_dependence(A, numerical[support])
        dependence === nothing && continue
        local_support, multipliers = dependence
        exact_support = support[local_support]
        blockers = unique(specifications[index][3] for index in exact_support)
        filter!(!iszero, blockers)
        return (; feasible=false, heights=Int[], blockers)
      end
      throw(CoherenceBackendError(:uncertified_infeasibility_ray))
    end
    status == MOI.OPTIMAL || throw(CoherenceBackendError(status))
    values = [MOI.get(model, MOI.VariablePrimal(), height) for height in heights]

    added = 0
    for (target, pairs) in data.pair_fibers
      chosen = chosen_by_sum[target]
      for competitor in pairs
        competitor == chosen && continue
        key = (chosen, competitor)
        key in active && continue
        lhs = values[chosen[1]] + values[chosen[2]] -
              values[competitor[1]] - values[competitor[2]]
        lhs <= -1 + 1e-7 && continue
        terms = carrier_inequality_terms(chosen, competitor)
        constraint = MOI.add_constraint(
          model,
          MOI.ScalarAffineFunction([
            MOI.ScalarAffineTerm(Float64(coefficient), heights[index])
            for (index, coefficient) in terms
          ], 0.0),
          MOI.LessThan(-1.0),
        )
        variable = get(data.pair_to_variable, chosen, 0)
        push!(active, key)
        push!(specifications, (chosen, competitor, variable))
        push!(constraints, constraint)
        added += 1
        added == batch_size && break
      end
      added == batch_size && break
    end
    iszero(added) || continue

    # A rational point exists with strict margin one.  Scaling and rounding a
    # floating solution is accepted only after every inequality is rechecked
    # in exact integer arithmetic.
    for scale in (10^3, 10^4, 10^5, 10^6, 10^8, 10^10, 10^12)
      candidate = round.(Int, scale .* values)
      valid = true
      for (target, pairs) in data.pair_fibers
        chosen = chosen_by_sum[target]
        for competitor in pairs
          competitor == chosen && continue
          lhs = candidate[chosen[1]] + candidate[chosen[2]] -
                candidate[competitor[1]] - candidate[competitor[2]]
          if lhs > -1
            valid = false
            break
          end
        end
        valid || break
      end
      valid && return (; feasible=true, heights=candidate, blockers=Int[])
    end
    error("could not reconstruct exact incremental coherence heights")
  end
end

"""Return exact coherent heights, or SAT variables in an exact Farkas obstruction."""
function quadratic_coherence(points, data, edges; height_features=nothing)
  # The dense MOI model becomes both memory-heavy and numerically fragile well
  # before transportation scale.  The incremental solver checks the same
  # inequalities exactly while materializing only currently violated rows.
  if height_features === nothing && length(data.variable_to_pair) > 10_000
    batch_size = parse(Int, get(ENV, "QTRI_COHERENCE_BATCH_SIZE", "1000"))
    batch_size > 0 || throw(ArgumentError(
      "QTRI_COHERENCE_BATCH_SIZE must be positive",
    ))
    return incremental_quadratic_coherence(points, data, edges; batch_size)
  end
  row_vectors, selected_variables = coherence_rows(points, data, edges)
  isempty(row_vectors) && return (; feasible=true, heights=zeros(Int, size(points, 1)), blockers=Int[])
  A = reduce(vcat, [reshape(row, 1, :) for row in row_vectors])
  constrained = height_features === nothing ? A : A * height_features
  # The zero objective does not require fixing an affine gauge.  Leaving the
  # lineality free lets HiGHS return a dual infeasibility ray directly; gauge
  # equalities suppress that ray and force a much larger auxiliary Farkas LP.
  basis = Int[]
  height, numerical_ray = highs_height_with_ray(constrained, basis)
  if height !== nothing
    vector = integerize_heights(height, constrained)
    heights = height_features === nothing ? vector : height_features * vector
    return (; feasible=true, heights, blockers=Int[])
  end

  dependence = numerical_ray === nothing ? nothing :
    try_exact_positive_dependence(constrained, numerical_ray)
  support, multipliers = dependence === nothing ? exact_positive_dependence(
    constrained, highs_positive_dependence(constrained),
  ) : dependence
  all(>(0), multipliers) || error("Farkas multipliers are not positive")
  all(iszero, transpose(constrained[support, :]) * multipliers) ||
    error("invalid exact Farkas dependence")
  blockers = unique(selected_variables[support])
  filter!(!iszero, blockers)
  return (; feasible=false, heights=Int[], blockers)
end

"""Replay the computational part of a quadratic Gröbner certificate exactly.

The return value certifies the carrier and height data only.  The conclusion
that the full toric ideal has this quadratic Gröbner basis also uses the
external quadratic-generation result named in the certificate.
"""
function verify_quadratic_groebner_data(
  state::ProjectionState, certificate::QuadraticGroebnerCertificate;
  degree_two_data=nothing,
)
  isempty(certificate.quadratic_generation_reference) && return VerificationReport(
    false, "the quadratic-generation reference is empty",
  )
  points = sorted_lattice_points(state.polytope)
  points == certificate.points || return VerificationReport(
    false, "certificate points do not match the polytope lattice points",
  )
  length(certificate.heights) == size(points, 1) || return VerificationReport(
    false, "height count does not match the lattice-point count",
  )
  canonical_walls(state.walls) == canonical_walls(certificate.walls) ||
    return VerificationReport(false, "certificate walls do not match the projection state")
  all(edge == canonical_pair(edge) for edge in certificate.edges) ||
    return VerificationReport(false, "certificate contains a noncanonical edge")
  edges = sort!(unique(certificate.edges))
  length(edges) == length(certificate.edges) ||
    return VerificationReport(false, "certificate contains duplicate edges")

  selected = Set(edges)
  data = degree_two_data === nothing ? degree_two_carriers(points) : degree_two_data
  for pairs in values(data.pair_fibers)
    carriers = [pair for pair in pairs if pair[1] == pair[2] || pair in selected]
    length(carriers) == 1 || return VerificationReport(
      false, "a quadratic fiber does not have exactly one carrier",
    )
    chosen = only(carriers)
    chosen_weight = certificate.heights[chosen[1]] + certificate.heights[chosen[2]]
    for competitor in pairs
      competitor == chosen && continue
      competitor_weight = certificate.heights[competitor[1]] +
                          certificate.heights[competitor[2]]
      chosen_weight < competitor_weight || return VerificationReport(
        false, "the height vector does not strictly orient a quadratic fiber",
      )
    end
  end
  isempty(intersect(selected, forbidden_wall_edges(points, state.walls))) ||
    return VerificationReport(false, "a selected edge crosses a carried wall")
  isempty(cubic_duplicate_audit(points, edges).duplicates) ||
    return VerificationReport(false, "a cubic fiber has two irreducible carriers")
  return VerificationReport(
    true,
    "carrier and height data verified exactly; the conclusion also uses " *
    certificate.quadratic_generation_reference,
  )
end

function candidate_clique_complex(points, edges, expected_volume)
  d = size(points, 2)
  cliques = [sort!(collect(clique)) for clique in maximal_cliques(graph_from_edges(edges, size(points, 1)))]
  oversized = [collect(combinations(clique, 2)) for clique in cliques if length(clique) > d + 1]
  !isempty(oversized) && return (
    ; valid=false, cells=Vector{Int}[], blockers=oversized[1:min(end, 100)],
    nonmaximal_clique=nothing, reason=:oversized,
  )
  nonmaximal = findfirst(clique -> length(clique) < d + 1, cliques)
  nonmaximal === nothing || return (
    ; valid=false, cells=Vector{Int}[], blockers=Vector{CarrierPair}[],
    nonmaximal_clique=cliques[nonmaximal], reason=:nonmaximal,
  )
  nonunimodular = [
    collect(combinations(clique, 2)) for clique in cliques
    if simplex_normalized_volume(points, clique) != 1
  ]
  !isempty(nonunimodular) && return (
    ; valid=false, cells=Vector{Int}[], blockers=nonunimodular[1:min(end, 100)],
    nonmaximal_clique=nothing, reason=:nonunimodular,
  )
  length(cliques) == expected_volume || return (
    ; valid=false, cells=Vector{Int}[], blockers=[edges],
    nonmaximal_clique=nothing, reason=:volume,
  )
  return (
    ; valid=true, cells=canonical_cells(cliques), blockers=Vector{CarrierPair}[],
    nonmaximal_clique=nothing, reason=:valid,
  )
end

"""Solve the full lower-facet cone of a unimodular candidate complex."""
function full_secondary_heights(points, cells; height_features=nothing)
  n, d = size(points)
  rows = Vector{Vector{Int}}()
  row_simplices = Vector{Vector{Int}}()
  for simplex in cells
    lifted = hcat(points[simplex, :], ones(Int, d + 1))
    inverse = inv(matrix(QQ, lifted))
    all(isone(denominator(value)) for value in inverse) ||
      error("a purported unimodular simplex has a nonintegral lifted inverse")
    integer_inverse = [Int(inverse[i, j]) for i in 1:(d + 1), j in 1:(d + 1)]
    simplex_set = Set(simplex)
    for point in 1:n
      point in simplex_set && continue
      barycentric = vcat(points[point, :], 1)' * integer_inverse
      row = zeros(Int, n)
      for (local_index, vertex) in enumerate(simplex)
        row[vertex] += barycentric[local_index]
      end
      row[point] -= 1
      push!(rows, row)
      push!(row_simplices, simplex)
    end
  end
  isempty(rows) && return (; heights=zeros(Int, n), blockers=CarrierPair[])
  A = reduce(vcat, [reshape(row, 1, :) for row in rows])
  constrained = height_features === nothing ? A : A * height_features
  basis = height_features === nothing ? affine_basis_indices(points) : Int[]
  height, numerical_ray = highs_height_with_ray(constrained, basis)
  if height === nothing
    dependence = numerical_ray === nothing ? nothing :
      try_exact_positive_dependence(constrained, numerical_ray)
    support, multipliers = dependence === nothing ? exact_positive_dependence(
      constrained, highs_positive_dependence(constrained),
    ) : dependence
    all(>(0), multipliers) || error("secondary-cone Farkas multipliers are not positive")
    all(iszero, transpose(constrained[support, :]) * multipliers) ||
      error("invalid exact secondary-cone Farkas dependence")
    blockers = unique(collect(Iterators.flatten(
      collect(combinations(row_simplices[row], 2)) for row in support
    )))
    return (; heights=nothing, blockers)
  end
  vector = integerize_heights(height, constrained)
  heights = height_features === nothing ? vector : height_features * vector
  return (; heights, blockers=CarrierPair[])
end

function mip_affine(terms)
  return MOI.ScalarAffineFunction(
    MOI.ScalarAffineTerm{Float64}[
      MOI.ScalarAffineTerm(Float64(coefficient), variable)
      for (coefficient, variable) in terms if !iszero(coefficient)
    ],
    0.0,
  )
end

"""
    carrier_mip_triangulation(state; height_features, ...)

Search the carrier axioms together with height-space coherence in a single
mixed-integer model.  Duplicate degree-three carriers and exact secondary-cone
cuts are added lazily.  Every positive result is independently checked by
`audit_terminal`; floating-point MIP output is never used as a certificate.
"""
function carrier_mip_triangulation(
  state::ProjectionState;
  height_features::Matrix{Int},
  max_rounds::Int=10_000,
  timeout_seconds::Union{Nothing,Real}=300.0,
  coefficient_bound::Real=10_000,
)
  coefficient_bound > 0 || throw(ArgumentError("coefficient bound must be positive"))
  started = time()
  points = sorted_lattice_points(state.polytope)
  size(height_features, 1) == size(points, 1) ||
    throw(DimensionMismatch("height feature rows must match the lattice points"))
  data = degree_two_carriers(points)
  forbidden = intersect(
    forbidden_wall_edges(points, state.walls), keys(data.pair_to_variable),
  )
  isempty(forbidden) || throw(ArgumentError(
    "the height-space MIP backend does not yet support carried walls",
  ))
  expected_volume = Int(normalized_volume(state.polytope))

  model = HiGHS.Optimizer()
  MOI.set(model, MOI.Silent(), true)
  MOI.set(model, MOI.ObjectiveSense(), MOI.FEASIBILITY_SENSE)
  coefficients = MOI.add_variables(model, size(height_features, 2))
  for variable in coefficients
    MOI.add_constraint(
      model, variable,
      MOI.Interval(-Float64(coefficient_bound), Float64(coefficient_bound)),
    )
  end
  edge_variables = MOI.add_variables(model, length(data.variable_to_pair))
  for variable in edge_variables
    MOI.add_constraint(model, variable, MOI.ZeroOne())
  end
  constraint_count = length(coefficients) + length(edge_variables)
  for choices in data.choices
    MOI.add_constraint(
      model,
      mip_affine((1, edge_variables[data.pair_to_variable[pair]]) for pair in choices),
      MOI.EqualTo(1.0),
    )
    constraint_count += 1
  end

  # Couple each selected degree-two carrier to strict inequalities in the
  # common height-feature coefficient vector.  Per-row big-M constants are
  # exact upper bounds on the boxed continuous coefficient space.
  for pairs in values(data.pair_fibers)
    diagonal = findfirst(pair -> pair[1] == pair[2], pairs)
    chosen_pairs = diagonal === nothing ? pairs : [pairs[diagonal]]
    for chosen in chosen_pairs, competitor in pairs
      chosen == competitor && continue
      row = (
        height_features[chosen[1], :] .+ height_features[chosen[2], :] .-
        height_features[competitor[1], :] .- height_features[competitor[2], :]
      )
      if diagonal !== nothing
        MOI.add_constraint(
          model,
          mip_affine((row[index], coefficients[index]) for index in eachindex(row)),
          MOI.LessThan(-1.0),
        )
      else
        edge = edge_variables[data.pair_to_variable[chosen]]
        relaxation = 1 + coefficient_bound * sum(abs, row)
        terms = [(row[index], coefficients[index]) for index in eachindex(row)]
        push!(terms, (relaxation, edge))
        MOI.add_constraint(
          model, mip_affine(terms), MOI.LessThan(Float64(relaxation - 1)),
        )
      end
      constraint_count += 1
    end
  end

  blocked_terms = Set{Tuple{Vararg{Int}}}()

  function support_variables(support)
    variables = Int[]
    for edge in support_edges(support)
      pair = canonical_pair(edge)
      haskey(data.pair_to_variable, pair) || return nothing
      push!(variables, data.pair_to_variable[pair])
    end
    return sort!(unique!(variables))
  end

  function block_supports!(supports)
    indices = Int[]
    for support in supports
      variables = support_variables(support)
      variables === nothing && return false
      append!(indices, variables)
    end
    unique!(sort!(indices))
    key = Tuple(indices)
    key in blocked_terms && return false
    push!(blocked_terms, key)
    isempty(indices) && begin
      MOI.add_constraint(model, mip_affine(Tuple{Int,MOI.VariableIndex}[]), MOI.LessThan(-1.0))
      constraint_count += 1
      return true
    end
    MOI.add_constraint(
      model,
      mip_affine((1, edge_variables[index]) for index in indices),
      MOI.LessThan(Float64(length(indices) - 1)),
    )
    constraint_count += 1
    return true
  end

  function selected_edges_mip()
    result = CarrierPair[]
    for choices in data.choices
      selected = [
        pair for pair in choices
        if MOI.get(
          model, MOI.VariablePrimal(),
          edge_variables[data.pair_to_variable[pair]],
        ) > 0.5
      ]
      length(selected) == 1 || error("MIP solution violates a level-two choice")
      push!(result, only(selected))
    end
    return result
  end

  status = :round_limit
  defect_counts = Dict{Symbol,Int}()
  for round in 1:max_rounds
    remaining = timeout_seconds === nothing ? nothing : timeout_seconds - (time() - started)
    if remaining !== nothing && remaining <= 0
      status = :timeout
      break
    end
    remaining === nothing || MOI.set(model, MOI.TimeLimitSec(), max(0.001, remaining))
    MOI.optimize!(model)
    termination = MOI.get(model, MOI.TerminationStatus())
    if termination != MOI.OPTIMAL
      status = termination == MOI.INFEASIBLE ? :unsatisfiable : :timeout
      break
    end
    edges = selected_edges_mip()
    # Coherence is built into this model.  Strict height descent therefore
    # guarantees existence of a cubic carrier; only uniqueness must be cut.
    audit = cubic_duplicate_audit(points, edges)
    added = false
    for supports in values(audit.duplicates)
      for (first, second) in combinations(supports, 2)
        added |= block_supports!((first, second))
      end
    end
    if added
      defect_counts[:cubic] = get(defect_counts, :cubic, 0) + 1
      continue
    end

    complex = candidate_clique_complex(points, edges, expected_volume)
    if !complex.valid
      defect_counts[complex.reason] = get(defect_counts, complex.reason, 0) + 1
      if complex.nonmaximal_clique === nothing
        for blocker in complex.blockers
          block_supports!([Tuple(edge) for edge in blocker])
        end
      end
      # The structural blocker above can be empty after fixed-edge
      # simplification.  A full current-model no-good is always safe.
      current_supports = [CarrierSupport((edge[1], edge[2])) for edge in edges]
      block_supports!(current_supports)
      continue
    end
    secondary = full_secondary_heights(points, complex.cells; height_features)
    if secondary.heights !== nothing
      certificate = certificate_if_valid(
        state, points, complex.cells, secondary.heights;
        discovery_method=:height_space_mip,
      )
      if certificate !== nothing
        return (
          ; certificate, status=:proved, rounds=round,
          variables=length(coefficients) + length(edge_variables),
          constraints=constraint_count, defect_counts,
          elapsed_seconds=time() - started,
        )
      end
    end
    defect_counts[:secondary] = get(defect_counts, :secondary, 0) + 1
    blocker_supports = [(edge[1], edge[2]) for edge in secondary.blockers]
    block_supports!(blocker_supports)
  end
  return (
    ; certificate=nothing, status, rounds=max_rounds,
    variables=length(coefficients) + length(edge_variables),
    constraints=constraint_count, defect_counts,
    elapsed_seconds=time() - started,
  )
end

"""
    carrier_sat_triangulation(state; max_rounds=500)

Implement Algorithm 1 of De Loera--Ferroni--Morales--Rambau at levels 2 and
3.  The configured SAT backend searches for a carrier graph, and Oscar
supplies exact quadratic coherence/Farkas checks.  Ordinarily `audit_terminal`
independently verifies every positive result.  If
`quadratic_generation_reference` names a separate proof that the toric ideal
is generated by quadrics, Buchberger's criterion instead gives the compact
`QuadraticGroebnerCertificate`.  Set `complete_seed=true` only when a separate theorem or
audit proves that the supplied seed has a carrier in every cubic fiber; this
avoids materializing all of `3A` for very large configurations.  The return
value has fields `certificate` and `statistics`.  `degree_two_data` may reuse
the result of `degree_two_carriers(points)` when a large seed construction has
already computed it; independent certificate replay recomputes those fibers.
"""
function carrier_sat_triangulation(
  state::ProjectionState;
  max_rounds::Int=500,
  neighborhood::Symbol=:support,
  timeout_seconds::Union{Nothing,Real}=60.0,
  eager_cubic::Bool=false,
  coherent_seed::Bool=false,
  complete_seed::Bool=false,
  seed_edges=nothing,
  seed_heights::Union{Nothing,AbstractVector}=nothing,
  height_features::Union{Nothing,Matrix{Int}}=nothing,
  height_seed_coefficients::Union{Nothing,AbstractVector}=nothing,
  quadratic_generation_reference::Union{Nothing,AbstractString}=nothing,
  degree_two_data=nothing,
  skip_coherence_backend_errors::Bool=false,
)
  started = time()
  statistics = CarrierSATStatistics()
  points = sorted_lattice_points(state.polytope)
  height_features === nothing || size(height_features, 1) == size(points, 1) ||
    throw(DimensionMismatch("height feature rows must match the lattice points"))
  height_features === nothing && height_seed_coefficients !== nothing &&
    throw(ArgumentError("height seed coefficients require height features"))
  data = degree_two_data === nothing ? degree_two_carriers(points) : degree_two_data
  statistics.choice_fibers = length(data.choices)
  forbidden = intersect(forbidden_wall_edges(points, state.walls), keys(data.pair_to_variable))
  seed = seed_carriers(
    points, data, forbidden, canonical_walls(state.walls);
    seed_edges, seed_heights, height_features, height_seed_coefficients,
  )
  seed === nothing && begin
    statistics.status = :wall_incompatible
    statistics.elapsed_seconds = time() - started
    return (; certificate=nothing, statistics)
  end
  coherent_seed && !isempty(forbidden) && throw(ArgumentError(
    "coherent_seed=true is not available when carried walls override height minima",
  ))
  skip_missing_seed_audit = coherent_seed || complete_seed
  all_sums = eager_cubic || !skip_missing_seed_audit ?
             all_degree_three_sums(points, data) : nothing
  initial = if skip_missing_seed_audit
    audit = cubic_duplicate_audit(points, seed)
    (; missing=CarrierSum[], duplicates=audit.duplicates, triangles=audit.triangles)
  else
    cubic_audit(points, seed, all_sums)
  end
  statistics.initial_missing = length(initial.missing)
  statistics.initial_duplicates = length(initial.duplicates)
  # The Buchberger certificate never enumerates maximal cells and therefore
  # does not need what can be a very expensive normalized-volume calculation.
  expected_volume = quadratic_generation_reference === nothing ?
                    Int(normalized_volume(state.polytope)) : 0
  flexible = if neighborhood == :carrier
    flexible_neighborhood(initial, points, data; carrier_only=true)
  elseif startswith(String(neighborhood), "hitting")
    suffix = String(neighborhood)[(length("hitting") + 1):end]
    multiplicity = isempty(suffix) ? 1 : parse(Int, suffix)
    duplicate_hitting_neighborhood(initial, data; multiplicity)
  elseif neighborhood == :support
    flexible_neighborhood(initial, points, data)
  elseif neighborhood == :global
    Set(eachindex(data.choices))
  else
    throw(ArgumentError(
      "neighborhood must be :hittingN, :carrier, :support, or :global",
    ))
  end
  statistics.flexible_fibers = length(flexible)

  solver = IncrementalPicoSAT()
  complex_reasons = Dict{Symbol,Int}()
  progress = lowercase(get(ENV, "QTRI_SAT_PROGRESS", "false")) in
    ("true", "1", "yes")
  try
    encoding = CarrierEncoding(solver, points, data, seed, flexible, forbidden)
    if eager_cubic
      for target in something(all_sums)
        add_missing!(encoding, target)
        supports = sort!(collect(supports_for_sum(target, points, data)))
        for first in 1:(length(supports) - 1), second in (first + 1):length(supports)
          add_duplicate!(encoding, supports[first], supports[second])
        end
      end
    else
      for target in initial.missing
        add_missing!(encoding, target)
      end
      for supports in values(initial.duplicates), other in supports[2:end]
        startswith(String(neighborhood), "hitting") &&
          open_duplicate_fiber!(encoding, supports[1], other)
        add_duplicate!(encoding, supports[1], other)
      end
    end
    for round in 0:max_rounds
      statistics.rounds = round + 1
      remaining = timeout_seconds === nothing ? nothing : timeout_seconds - (time() - started)
      if remaining !== nothing && remaining <= 0
        statistics.status = :timeout
        break
      end
      status = solve!(solver; timeout_seconds=remaining)
      if status != :satisfiable
        statistics.status = status == :unknown ? :timeout : status
        break
      end
      edges = selected_edges(encoding)
      audit = cubic_duplicate_audit(points, edges)
      clauses_added = false
      for supports in values(audit.duplicates), other in supports[2:end]
        startswith(String(neighborhood), "hitting") &&
          open_duplicate_fiber!(encoding, supports[1], other)
        clauses_added |= add_duplicate!(encoding, supports[1], other)
      end
      clauses_added && continue

      # The transportation-scale cubic audit creates a large amount of
      # short-lived support data.  Reclaim it before building the secondary
      # cone so incremental coherence does not repeatedly rescan that garbage.
      GC.gc()
      checkpoint = get(ENV, "QTRI_COHERENCE_CANDIDATE_CHECKPOINT", "")
      if !isempty(checkpoint)
        mkpath(dirname(checkpoint))
        temporary = checkpoint * ".tmp"
        open(temporary, "w") do io
          JSON3.pretty(io, Dict(
            "schema_version" => 1,
            "round" => round + 1,
            "edges" => edges,
            "flexible_fibers" => sort!(collect(encoding.flexible)),
          ))
          println(io)
        end
        mv(temporary, checkpoint; force=true)
      end
      progress && begin
        println(
          "carrier_sat_coherence_candidate round=$(round + 1) " *
          "edges=$(length(edges)) flexible=$(length(encoding.flexible))",
        )
        flush(stdout)
      end

      # A coherent level-two choice cannot miss a cubic carrier: replacing a
      # noncarrier pair strictly lowers the total height, and descent in the
      # finite fiber ends at an irreducible (clique) monomial.  We therefore
      # check coherence instead of materializing 3A on every SAT round.
      coherence = try
        quadratic_coherence(points, data, edges; height_features)
      catch error
        if skip_coherence_backend_errors && error isa CoherenceBackendError
          # This is a discovery-only no-good, not a mathematical cut.  It may
          # lose completeness, but cannot create a false positive: every
          # returned certificate is replayed independently and exactly.
          block_edges!(encoding, edges)
          statistics.coherence_backend_skips += 1
          continue
        end
        rethrow()
      end
      if !coherence.feasible
        # Finitely many local fibers are represented in SAT.  Convert an
        # exact Farkas obstruction back to its edges before blocking it, so a
        # frozen carrier can never be mistaken for a live Boolean variable.
        blocker_edges = [data.variable_to_pair[variable]
                         for variable in coherence.blockers]
        open_blocker_fibers!(encoding, blocker_edges) ||
          block_edges!(encoding, blocker_edges)
        statistics.flexible_fibers = length(encoding.flexible)
        statistics.coherence_cuts += 1
        continue
      end

      if quadratic_generation_reference !== nothing
        # If I_A is independently known to be generated by quadrics, these
        # rules generate I_A.  Their S-pairs have coprime leading terms or
        # degree three, so unique coherent cubic normal forms prove by
        # Buchberger that they are a Gröbner basis.  Without that external
        # hypothesis the implication is false (see the circuit regression
        # test), hence the mandatory reference stored in the certificate.
        certificate = QuadraticGroebnerCertificate(
          points, edges, coherence.heights, canonical_walls(state.walls),
          String(quadratic_generation_reference),
        )
        verification = verify_quadratic_groebner_data(
          state, certificate; degree_two_data=data,
        )
        verification.passed || error(
          "quadratic Gröbner data failed exact replay: $(verification.message)",
        )
        statistics.status = :proved
        statistics.flexible_fibers = length(encoding.flexible)
        statistics.variables = max(solver.variables, encoding.next_variable - 1)
        statistics.clauses = solver.clauses
        statistics.propagations = sat_propagations(solver)
        statistics.elapsed_seconds = time() - started
        return (; certificate, statistics)
      end

      complex = candidate_clique_complex(points, edges, expected_volume)
      if !complex.valid
        complex_reasons[complex.reason] = get(complex_reasons, complex.reason, 0) + 1
        progress && round > 0 && round % 100 == 0 && println(
          "carrier_sat_round=$round variables=$(max(solver.variables, encoding.next_variable - 1)) " *
          "clauses=$(solver.clauses) reasons=$complex_reasons",
        )
        if complex.nonmaximal_clique !== nothing
          add_nonmaximal_clique_cut!(encoding, complex.nonmaximal_clique)
          statistics.complex_cuts += 1
          continue
        end
        for blocker in complex.blockers
          block_edges!(encoding, blocker)
        end
        statistics.complex_cuts += length(complex.blockers)
        continue
      end
      secondary = full_secondary_heights(
        points, complex.cells; height_features,
      )
      if secondary.heights !== nothing
        certificate = certificate_if_valid(
          state, points, complex.cells, secondary.heights;
          discovery_method=:dlfmr_carrier_sat,
          discovery_metadata=Dict(
            "neighborhood" => String(neighborhood),
            "eager_cubic" => eager_cubic,
            "complete_seed" => complete_seed,
          ),
        )
        if certificate !== nothing
          statistics.status = :proved
          statistics.flexible_fibers = length(encoding.flexible)
          statistics.variables = max(solver.variables, encoding.next_variable - 1)
          statistics.clauses = solver.clauses
          statistics.propagations = sat_propagations(solver)
          statistics.elapsed_seconds = time() - started
          return (; certificate, statistics)
        end
      end
      # `nothing` is returned only after an exact positive dependence proves
      # that the candidate secondary cone is empty.  Unexpected arithmetic or
      # backend errors propagate: they are never treated as mathematical cuts.
      complex_reasons[:secondary] = get(complex_reasons, :secondary, 0) + 1
      block_edges!(encoding, secondary.blockers)
      statistics.complex_cuts += 1
    end
    statistics.status == :not_run && (statistics.status = :round_limit)
    statistics.flexible_fibers = length(encoding.flexible)
    statistics.variables = max(solver.variables, encoding.next_variable - 1)
    statistics.clauses = solver.clauses
    statistics.propagations = sat_propagations(solver)
  finally
    close(solver)
  end
  progress && println("carrier_sat_final_reasons=$complex_reasons")
  statistics.elapsed_seconds = time() - started
  return (; certificate=nothing, statistics)
end
