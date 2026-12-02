"""An explicitly closeable stream of raw polyDB records."""
struct SmoothReflexiveRecordStream
  cursor
  database
  collection
end

Base.iterate(stream::SmoothReflexiveRecordStream) = iterate(stream.cursor)
Base.iterate(stream::SmoothReflexiveRecordStream, state) = iterate(stream.cursor, state)

function Base.close(stream::SmoothReflexiveRecordStream)
  Mongoc = Polymake.Polydb.Mongoc
  Mongoc.destroy!(stream.cursor.mcursor)
  Mongoc.destroy!(stream.collection.mcol)
  Mongoc.destroy!(stream.database.mdb)
  Mongoc.destroy!(stream.database.mdb.client)
  return nothing
end

"""
    smooth_reflexive_records(dimension; skip=0, limit=nothing, identifiers=nothing)

Stream smooth reflexive polytopes from the public polyDB collection.  Raw BSON
is requested deliberately: it avoids materializing polymake objects and asks
the server for only the fields used by the benchmark.
"""
function smooth_reflexive_records(
  dimension::Int;
  skip::Int=0,
  limit::Union{Nothing,Int}=nothing,
  identifiers::Union{Nothing,AbstractVector{<:AbstractString}}=nothing,
)
  dimension > 0 || throw(ArgumentError("dimension must be positive"))
  skip >= 0 || throw(ArgumentError("skip must be nonnegative"))
  limit === nothing || limit > 0 || throw(ArgumentError("limit must be positive"))
  Mongoc = Polymake.Polydb.Mongoc
  database = Polymake.Polydb.get_db()
  collection = Polymake.Polydb.Collection{Mongoc.BSON}(
    database["Polytopes.Lattice.SmoothReflexive"],
  )
  options = Dict{String,Any}(
    "sort" => Dict("_id" => 1),
    "skip" => skip,
    "projection" => Dict(
      "_id" => 1, "VERTICES" => 1, "FACETS" => 1, "N_VERTICES" => 1,
      "N_LATTICE_POINTS" => 1, "LATTICE_VOLUME" => 1,
      "IS_PRODUCT" => 1, "PRODUCT_FACTORS" => 1,
      "IS_PRISM" => 1, "PRISM_BASE" => 1,
      "IS_SKEW_PRISM" => 1, "SKEW_PRISM_BASES" => 1,
      "IS_SIMPLEX_SUM" => 1, "SIMPLEX_SUM_BASES" => 1,
    ),
  )
  limit === nothing || (options["limit"] = limit)
  query = Dict{String,Any}("DIM" => dimension)
  identifiers === nothing || (query["_id"] = Dict("\$in" => collect(String, identifiers)))
  cursor = Polymake.Polydb.find(collection, query; opts=options)
  return SmoothReflexiveRecordStream(cursor, database, collection)
end

function parse_polydb_matrix(rows, parse_entry)
  parsed = [[parse_entry(value) for value in row] for row in rows]
  isempty(parsed) && throw(ArgumentError("polyDB matrix is empty"))
  width = length(first(parsed))
  all(length(row) == width for row in parsed) ||
    throw(ArgumentError("polyDB matrix has inconsistent row lengths"))
  return reduce(vcat, [reshape(row, 1, :) for row in parsed])
end

parse_polydb_integer(value) = parse(Int, String(value))

function parse_polydb_rational(value)
  parts = split(String(value), '/'; limit=2)
  length(parts) == 1 && return QQ(parse(Int, only(parts)))
  return QQ(parse(Int, parts[1]), parse(Int, parts[2]))
end

"""
Convert one raw smooth-reflexive polyDB document to an Oscar polytope.

polyDB stores both irredundant facets and vertices.  Giving both standard
representations to polymake preserves that cached work instead of recomputing
a seven-dimensional convex hull for every benchmark record.
"""
function polydb_polytope(record)
  vertices = parse_polydb_matrix(record["VERTICES"], parse_polydb_integer)
  all(vertices[:, 1] .== 1) ||
    throw(ArgumentError("polyDB vertices are not in homogeneous affine form"))
  if haskey(record, "FACETS")
    facets = parse_polydb_matrix(record["FACETS"], parse_polydb_rational)
    size(facets, 2) == size(vertices, 2) ||
      throw(ArgumentError("polyDB facets and vertices have different dimensions"))
    pm_polytope = Polymake.polytope.Polytope{Polymake.Rational}(
      ; VERTICES=Polymake.Matrix{Polymake.Rational}(vertices),
      FACETS=Polymake.Matrix{Polymake.Rational}(facets),
    )
    P = Oscar.Polyhedron{QQFieldElem}(pm_polytope)
  else
    P = convex_hull(vertices[:, 2:end])
  end
  validate_lattice_polytope(P)
  return P
end

"""The dimension encoded in a smooth reflexive polyDB identifier (`F.8D.196522`, `F.9D.f15.0012992`)."""
function polydb_identifier_dimension(identifier::AbstractString)
  found = match(r"^F\.(\d+)D\.", identifier)
  found === nothing && throw(ArgumentError("not a smooth reflexive polyDB identifier: $identifier"))
  return parse(Int, found.captures[1])
end

"""
    polydb_polytope(identifier::AbstractString)

Fetch one smooth reflexive polytope from the public polyDB collection by its identifier
(network access to db.polymake.org is required; `smooth_reflexive_records` does the query).
"""
function polydb_polytope(identifier::AbstractString)
  d = polydb_identifier_dimension(identifier)
  stream = smooth_reflexive_records(d; identifiers=[String(identifier)], limit=1)
  record = nothing
  try
    for raw in stream
      record = raw
      break
    end
  finally
    close(stream)
  end
  record === nothing && error("polyDB has no smooth reflexive polytope with identifier $identifier")
  return polydb_polytope(record)
end

function sat_statistics_dict(statistics::CarrierSATStatistics)
  return Dict(
    "status" => String(statistics.status),
    "rounds" => statistics.rounds,
    "variables" => statistics.variables,
    "clauses" => statistics.clauses,
    "propagations" => statistics.propagations,
    "choice_fibers" => statistics.choice_fibers,
    "flexible_fibers" => statistics.flexible_fibers,
    "initial_missing" => statistics.initial_missing,
    "initial_duplicates" => statistics.initial_duplicates,
    "coherence_cuts" => statistics.coherence_cuts,
    "coherence_backend_skips" => statistics.coherence_backend_skips,
    "complex_cuts" => statistics.complex_cuts,
    "seconds" => statistics.elapsed_seconds,
  )
end

function benchmark_record(record, result::ProofResult)
  certificate = result.certificate
  return Dict(
    "id" => String(record["_id"]),
    "decision" => String(result.decision),
    "seconds" => result.statistics.elapsed_seconds,
    "search_states" => result.statistics.search_states,
    "projection_steps" => result.statistics.projection_steps,
    "normalization" => certificate === nothing ? nothing : String(certificate.normalization_kind),
    "terminal_dimension" => certificate === nothing ? nothing : size(certificate.terminal.points, 2),
    "terminal_lattice_points" => certificate === nothing ? nothing : size(certificate.terminal.points, 1),
    "input_vertices" => haskey(record, "N_VERTICES") ? Int(record["N_VERTICES"]) : length(record["VERTICES"]),
    "input_lattice_points" => haskey(record, "N_LATTICE_POINTS") ? Int(record["N_LATTICE_POINTS"]) : nothing,
    "normalized_volume" => haskey(record, "LATTICE_VOLUME") ? Int(record["LATTICE_VOLUME"]) : nothing,
    "resource_limit_reached" => result.statistics.resource_limit_reached,
    "sat" => sat_statistics_dict.(result.statistics.sat_runs),
    "diagnostics" => result.diagnostics,
  )
end

function benchmark_summary(records, dimension, invocation_wall_seconds)
  times = sort!([Float64(record["seconds"]) for record in records if haskey(record, "seconds")])
  quantile(q) = isempty(times) ? nothing : times[clamp(ceil(Int, q * length(times)), 1, length(times))]
  function counts(key)
    result = Dict{String,Int}()
    for record in records
      haskey(record, key) && record[key] !== nothing || continue
      value = string(record[key])
      result[value] = get(result, value, 0) + 1
    end
    return result
  end
  sat = [run for record in records if haskey(record, "sat") for run in record["sat"]]
  sat_statuses = Dict{String,Int}()
  for run in sat
    status = String(run["status"])
    sat_statuses[status] = get(sat_statuses, status, 0) + 1
  end
  return Dict(
    "dimension" => dimension,
    "processed" => length(records),
    "decisions" => counts("decision"),
    "normalizations" => counts("normalization"),
    "terminal_dimensions" => counts("terminal_dimension"),
    "sat_runs" => length(sat),
    "sat_statuses" => sat_statuses,
    "sat_seconds" => sum((Float64(run["seconds"]) for run in sat); init=0.0),
    "sat_rounds" => sum((Int(run["rounds"]) for run in sat); init=0),
    "sat_variables_maximum" => isempty(sat) ? 0 : maximum(Int(run["variables"]) for run in sat),
    "sat_clauses_maximum" => isempty(sat) ? 0 : maximum(Int(run["clauses"]) for run in sat),
    "sat_propagations" => sum((UInt64(run["propagations"]) for run in sat); init=UInt64(0)),
    "search_states" => sum((Int(record["search_states"]) for record in records
                            if haskey(record, "search_states")); init=0),
    "projection_steps" => sum((Int(record["projection_steps"]) for record in records
                               if haskey(record, "projection_steps")); init=0),
    "invocation_wall_seconds" => invocation_wall_seconds,
    "sum_proof_seconds" => sum(times; init=0.0),
    "minimum_seconds" => isempty(times) ? nothing : first(times),
    "median_seconds" => quantile(0.5),
    "p95_seconds" => quantile(0.95),
    "maximum_seconds" => isempty(times) ? nothing : last(times),
    "julia_version" => string(VERSION),
    "oscar_version" => string(Base.pkgversion(Oscar)),
    "polymake_jl_version" => string(Base.pkgversion(Polymake)),
    "threads" => Threads.nthreads(),
    "cpu_threads" => Sys.CPU_THREADS,
    "machine" => Sys.MACHINE,
  )
end

"""
    benchmark_smooth_reflexive(; dimension=7, output, limit=nothing, skip=0,
                                retry_errors=true)

Run the proof pipeline on a streamed polyDB collection.  One JSON object is
flushed after every polytope, so an interrupted run is resumable: existing IDs
in `output` are skipped.  A summary is also written beside it as
`output * ".summary.json"`.
"""
function benchmark_smooth_reflexive(
  ; dimension::Int=7,
  output::AbstractString="smooth_reflexive_dim$(dimension).jsonl",
  limit::Union{Nothing,Int}=nothing,
  skip::Int=0,
  identifiers::Union{Nothing,AbstractVector{<:AbstractString}}=nothing,
  retry_errors::Bool=true,
  prove_options...,
)
  directory = dirname(abspath(output))
  isdir(directory) || mkpath(directory)
  existing = Dict{String,Any}()
  if isfile(output)
    for line in eachline(output)
      isempty(strip(line)) && continue
      try
        record = JSON3.read(line, Dict{String,Any})
        retry_errors && get(record, "decision", "error") == "error" && continue
        existing[String(record["id"])] = record
      catch
        # Ignore a final partial line left by an interrupted write.
      end
    end
  end
  records = collect(values(existing))
  started = time()
  stream = smooth_reflexive_records(dimension; skip, limit, identifiers)
  try
    open(output, "a") do io
      for record in stream
        identifier = String(record["_id"])
        haskey(existing, identifier) && continue
        record_started = time()
        result_record = try
          P = polydb_polytope(record)
          result = prove(P; identifier, prove_options...)
          benchmark_record(record, result)
        catch error
          Dict(
            "id" => identifier,
            "decision" => "error",
            "seconds" => time() - record_started,
            "sat" => Any[],
            "error" => sprint(showerror, error, catch_backtrace()),
          )
        end
        JSON3.write(io, result_record)
        write(io, '\n')
        flush(io)
        existing[identifier] = result_record
        push!(records, result_record)
      end
    end
  finally
    close(stream)
  end
  summary = benchmark_summary(records, dimension, time() - started)
  open(output * ".summary.json", "w") do io
    JSON3.pretty(io, summary)
    write(io, '\n')
  end
  return summary
end
