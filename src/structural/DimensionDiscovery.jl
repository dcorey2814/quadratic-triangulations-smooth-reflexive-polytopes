"""
    certificate_respects_cutoff(certificate, cutoff) -> Bool

The staged assumption, enforced mechanically: every `known_smooth_reflexive_base` leaf of the tree
must cite exactly the catalog through dimension `cutoff` and have a source of dimension ≤ `cutoff`.
`verify` calls this with `cutoff = d − 1` for a certificate of a `d`-dimensional polytope, so a
proof can never cite the dimension it is proving.  Leaves of other kinds carry no assumption.
"""
function certificate_respects_cutoff(
  certificate::PortfolioCertificate,
  cutoff::Int,
)
  if certificate.method == :known_smooth_reflexive_base
    recorded = Int(certificate.witness["maximum_dimension"])
    recorded == cutoff || return false
    dimension(certificate.source) <= cutoff || return false
  end
  return all(child -> certificate_respects_cutoff(child, cutoff), certificate.children)
end

function input_system(input)
  input isa FacetSystem && return input
  input isa Polyhedron && return facet_system(input)
  return facet_system(input)
end

function input_polytope(input, system)
  return input isa Polyhedron ? input : integral_oscar_polytope(system)
end

function primitive_polydb_row(row)
  rationals = parse_rational.(row)
  scale = foldl(lcm, denominator.(rationals); init=BigInt(1))
  integers = BigInt[numerator(value) * div(scale, denominator(value))
                    for value in rationals]
  divisor = foldl(gcd, abs.(integers); init=BigInt(0))
  divisor > 0 || error("facet row is zero")
  return Int.(div.(integers, divisor))
end

function integral_polydb_vertex(row)
  rationals = parse_rational.(row)
  all(denominator(value) == 1 for value in rationals) ||
    error("vertex matrix contains a nonintegral entry")
  return Int.(numerator.(rationals))
end

"""Read the exact facets and vertices stored in a trusted polyDB record.

This deliberately avoids constructing an Oscar polyhedron.  The construction
is deferred until the quick methods fail and the HPPS fallback actually needs
one.
"""
function trusted_polydb_case(record, d)
  haskey(record, "FACETS") || error("polyDB record has no facet description")
  facets = [primitive_polydb_row(row) for row in record["FACETS"]]
  vertices = [integral_polydb_vertex(row) for row in record["VERTICES"]]
  all(length(row) == d + 1 for row in facets) ||
    throw(DimensionMismatch("polyDB facets have the wrong dimension"))
  all(length(row) == d + 1 && first(row) == 1 for row in vertices) ||
    throw(DimensionMismatch("polyDB vertices have the wrong homogeneous form"))
  system = facet_system(facets)
  spatial_vertices = reduce(vcat, [reshape(row[2:end], 1, :) for row in vertices])
  return system, spatial_vertices
end

function prove_trusted_dimension_case(system, vertices, d, identifier, options)
  dimension(system) == d || throw(DimensionMismatch(
    "requested dimension $d, but the input has dimension $(dimension(system))",
  ))
  result = prove(
    system; identifier, source_class=:smooth_reflexive, options,
    vertices, trusted_vertices=true,
  )
  result.certificate === nothing ||
    certificate_respects_cutoff(result.certificate, d - 1) || error(
      "certificate invokes a smooth-reflexive catalog outside dimensions <= $(d - 1)",
    )
  return result
end

snapshot_dimension(snapshot::QT.StateSnapshot) =
  isempty(snapshot.vertices) ? length(first(snapshot.facets)) - 1 :
  length(first(snapshot.vertices))

"""Extract computational provenance without reopening the saved certificate."""
function proof_record_statistics(certificate::PortfolioCertificate)
  if certificate.method != :hpps_dlfmr_fallback
    return Dict{String,Any}(
      "proof_stage" => "quick",
      "quick_method" => String(certificate.method),
      "hpps" => nothing,
    )
  end
  hpps = something(certificate.hpps)
  terminal = hpps.terminal
  steps = [Dict{String,Any}(
    "source_dimension" => snapshot_dimension(step.source),
    "target_dimension" => snapshot_dimension(step.target),
    "deleted_coordinate" => step.deleted_coordinate,
    "source_facets" => length(step.source.facets),
    "source_walls" => length(step.source.walls),
    "target_facets" => length(step.target.facets),
    "target_walls" => length(step.target.walls),
    "candidate_row_subsets" => step.arrangement.candidate_subsets,
    "nonsingular_subsets" => step.arrangement.nonsingular_subsets,
    "feasible_intersections" => step.arrangement.feasible_intersections,
  ) for step in hpps.steps]
  return Dict{String,Any}(
    "proof_stage" => "hpps",
    "quick_method" => nothing,
    "hpps" => Dict{String,Any}(
      "normalization" => String(hpps.normalization_kind),
      "projection_steps" => length(hpps.steps),
      "steps" => steps,
      "terminal_dimension" => size(terminal.points, 2),
      "terminal_lattice_points" => size(terminal.points, 1),
      "terminal_walls" => length(terminal.walls),
      "terminal_maximal_simplices" => length(terminal.maximal_simplices),
      "terminal_normalized_volume" => terminal.normalized_volume,
      "terminal_method" => String(terminal.discovery_method),
      "terminal_method_metadata" => terminal.discovery_metadata,
      "run_statistics" => get(certificate.witness, "run_statistics", nothing),
    ),
  )
end

function complete_vertex_matrix(polytope::Polyhedron)
  rows = [Int.(vertex) for vertex in Oscar.vertices(polytope)]
  isempty(rows) && error("polytope has no vertices")
  return reduce(vcat, [reshape(row, 1, :) for row in rows])
end

"""
    prove_dimension_case(input, d; options=discovery_options(d), trusted_source=false)

Prove one smooth reflexive dimension-`d` case while allowing catalog terminals
only through dimension `d-1`.  Set `trusted_source=true` only for a record from
an independently audited smooth-reflexive database.
"""
function prove_dimension_case(
  input,
  d::Int;
  identifier::AbstractString="input",
  options::PortfolioOptions=discovery_options(d),
  trusted_source::Bool=false,
)
  validate_discovery_options(d, options)
  system = input_system(input)
  dimension(system) == d || throw(DimensionMismatch(
    "requested dimension $d, but the input has dimension $(dimension(system))",
  ))
  polytope = input_polytope(input, system)
  if !trusted_source
    is_bounded(polytope) && is_fulldimensional(polytope) &&
      is_lattice_polytope(polytope) && all_unit_constants(system) &&
      Oscar.is_smooth(polytope) || throw(ArgumentError(
        "input is not a smooth reflexive lattice polytope in distance-one form",
      ))
  end
  result = prove(
    system; identifier, source_class=:smooth_reflexive, options,
    vertices=complete_vertex_matrix(polytope), trusted_vertices=true,
  )
  if result.certificate !== nothing
    certificate_respects_cutoff(result.certificate, d - 1) || error(
      "certificate invokes a smooth-reflexive catalog outside dimensions <= $(d - 1)",
    )
  end
  return result
end

function read_dimension_records(path, d, cutoff)
  records = Dict{String,Dict{String,Any}}()
  occurrences = Dict{String,Int}()
  isfile(path) || return records, occurrences
  for line in eachline(path)
    isempty(strip(line)) && continue
    row = try
      JSON3.read(line, Dict{String,Any})
    catch
      continue # An interrupted final line is safe to retry.
    end
    Int(row["target_dimension"]) == d || error("result file mixes target dimensions")
    Int(row["assumed_verified_through_dimension"]) == cutoff ||
      error("result file mixes lower-dimensional assumptions")
    identifier = String(row["id"])
    occurrences[identifier] = get(occurrences, identifier, 0) + 1
    records[identifier] = row
  end
  return records, occurrences
end

function count_strings(records, key)
  counts = Dict{String,Int}()
  for record in records
    value = get(record, key, nothing)
    text = value === nothing ? "none" : String(value)
    counts[text] = get(counts, text, 0) + 1
  end
  return counts
end

function strategy_digest(options::PortfolioOptions)
  strategy = (
    methods=String.(options.methods),
    known_smooth_reflexive_dimension=options.known_smooth_reflexive_dimension,
    exhaustive_type_a=options.exhaustive_type_a,
    fallback=options.fallback,
    fallback_options=options.fallback_options,
    max_special_states=options.max_special_states,
  )
  return bytes2hex(sha256(codeunits(repr(strategy))))
end

const T34_IDENTIFIER = "F.6D.2616"   # T(3,4): proved separately (transportation/t34), not by the portfolio

function t34_summary(records, required)
  row = get(records, T34_IDENTIFIER, nothing)
  return Dict{String,Any}(
    "required" => required,
    "present" => row !== nothing,
    "decision" => row === nothing ? nothing : row["decision"],
    "method" => row === nothing ? nothing : row["method"],
    "fully_verified" => row !== nothing && get(row, "certificate_verified", false) === true,
  )
end

function write_dimension_summary(
  output, d, records, occurrences;
  full_scope, source_exhausted, elapsed_seconds,
)
  values_latest = collect(values(records))
  decisions = count_strings(values_latest, "decision")
  all_proved = get(decisions, "proved_yes", 0) == length(values_latest)
  t34 = t34_summary(records, false)
  t34_ok = !t34["required"] || t34["fully_verified"]
  complete = full_scope && source_exhausted && all_proved && t34_ok
  summary = Dict{String,Any}(
    "target_dimension" => d,
    "assumed_verified_through_dimension" => d - 1,
    "source" => "polyDB Polytopes.Lattice.SmoothReflexive",
    "full_dimension_scope" => full_scope,
    "source_exhausted" => source_exhausted,
    "records" => length(values_latest),
    "superseded_records" => sum(values(occurrences); init=0) - length(occurrences),
    "decisions" => decisions,
    "methods" => count_strings(values_latest, "method"),
    "all_proved" => all_proved,
    "t34" => t34,
    "complete" => complete,
    "verified_through_dimension" => complete ? d : d - 1,
    "elapsed_seconds" => elapsed_seconds,
    "julia_version" => string(VERSION),
    "oscar_version" => string(Base.pkgversion(Oscar)),
    "polymake_jl_version" => string(Base.pkgversion(Polymake)),
  )
  open(output * ".summary.json", "w") do io
    JSON3.pretty(io, summary)
    write(io, '\n')
  end
  return summary
end

"""
    discover_smooth_reflexive_dimension(d; output, ...)

Redo the public polyDB computation in dimension `d`, assuming the verified
result only through `d-1`.  The JSONL journal is resumable.  Every positive
result is written as a proof certificate and, by default, read back and
replayed before the record is committed.
"""
function discover_smooth_reflexive_dimension(
  d::Int;
  output::AbstractString="smooth-reflexive-d$(d).jsonl",
  certificate_directory::AbstractString=output * ".certificates",
  skip::Int=0,
  limit::Union{Nothing,Int}=nothing,
  identifiers::Union{Nothing,AbstractVector{<:AbstractString}}=nothing,
  options::PortfolioOptions=discovery_options(d),
  verify_saved_certificates::Bool=true,
  compress_certificates::Bool=false,
  retry_errors::Bool=true,
)
  validate_discovery_options(d, options)
  skip >= 0 || throw(ArgumentError("skip must be nonnegative"))
  limit === nothing || limit > 0 || throw(ArgumentError("limit must be positive"))
  mkpath(dirname(abspath(output)))
  mkpath(certificate_directory)
  existing, occurrences = read_dimension_records(output, d, d - 1)
  current_strategy = strategy_digest(options)
  selected = Set{String}()
  started = time()
  source_exhausted = false
  stream = QT.smooth_reflexive_records(d; skip, limit, identifiers)
  try
    open(output, "a") do io
      for raw_record in stream
        identifier = String(raw_record["_id"])
        push!(selected, identifier)
        previous = get(existing, identifier, nothing)
        previous_certificate = previous === nothing ? nothing : get(previous, "certificate", nothing)
        previous_decision = previous === nothing ? nothing : get(previous, "decision", nothing)
        same_strategy = previous !== nothing &&
          get(previous, "strategy_sha256", nothing) == current_strategy
        reusable = if previous_decision == "proved_yes"
          previous_certificate !== nothing && isfile(String(previous_certificate)) &&
            get(previous, "certificate_verified", false) === true
        elseif previous_decision == "inconclusive"
          same_strategy
        elseif previous_decision == "error"
          !retry_errors && same_strategy
        else
          false
        end
        reusable && continue

        case_started = time()
        row = try
          system, vertices = trusted_polydb_case(raw_record, d)
          result = prove_trusted_dimension_case(
            system, vertices, d, identifier, options,
          )
          certificate_path = nothing
          certificate_verified = false
          if result.certificate !== nothing
            certificate_path = abspath(joinpath(
              certificate_directory,
              identifier * ".proof.json" * (compress_certificates ? ".gz" : ""),
            ))
            write_certificate(certificate_path, result.certificate)
            if verify_saved_certificates
              saved = read_certificate(certificate_path)
              report = verify_certificate(saved)
              report.passed || error("saved certificate failed replay: $(report.message)")
              certificate_respects_cutoff(saved, d - 1) ||
                error("saved certificate exceeds the dimension-$(d - 1) assumption")
            end
            certificate_verified = true
          end
          merge(Dict{String,Any}(
            "id" => identifier,
            "target_dimension" => d,
            "assumed_verified_through_dimension" => d - 1,
            "strategy_sha256" => current_strategy,
            "decision" => String(result.decision),
            "method" => result.certificate === nothing ? nothing :
              String(result.certificate.method),
            "seconds" => result.elapsed_seconds,
            "certificate" => certificate_path,
            "certificate_verified" => certificate_verified,
            "attempted_methods" => String.(result.attempted_methods),
            "diagnostics" => result.diagnostics,
            "special_attention" => identifier == T34_IDENTIFIER,
          ), result.certificate === nothing ? Dict{String,Any}(
            "proof_stage" => "unresolved", "quick_method" => nothing,
            "hpps" => nothing,
          ) : proof_record_statistics(result.certificate))
        catch error
          Dict{String,Any}(
            "id" => identifier,
            "target_dimension" => d,
            "assumed_verified_through_dimension" => d - 1,
            "strategy_sha256" => current_strategy,
            "decision" => "error",
            "method" => nothing,
            "seconds" => time() - case_started,
            "certificate" => nothing,
            "certificate_verified" => false,
            "error" => sprint(showerror, error, catch_backtrace()),
            "special_attention" => identifier == T34_IDENTIFIER,
          )
        end
        JSON3.write(io, row); write(io, '\n'); flush(io)
        occurrences[identifier] = get(occurrences, identifier, 0) + 1
        existing[identifier] = row
      end
    end
    source_exhausted = true
  finally
    close(stream)
  end

  scoped = Dict(identifier => existing[identifier] for identifier in selected)
  scoped_occurrences = Dict(identifier => get(occurrences, identifier, 0)
                            for identifier in selected)
  full_scope = skip == 0 && limit === nothing && identifiers === nothing
  return write_dimension_summary(
    output, d, scoped, scoped_occurrences;
    full_scope, source_exhausted, elapsed_seconds=time() - started,
  )
end

"""Audit a finished dimension journal and independently replay every proof."""
function audit_dimension_discovery(
  output::AbstractString;
  verify_certificates::Bool=true,
  audit_source_classification::Bool=false,
)
  summary_path = output * ".summary.json"
  isfile(summary_path) || throw(ArgumentError("missing discovery summary $summary_path"))
  summary = JSON3.read(read(summary_path, String), Dict{String,Any})
  d = Int(summary["target_dimension"])
  cutoff = Int(summary["assumed_verified_through_dimension"])
  cutoff == d - 1 || error("summary contains a circular lower-dimensional assumption")
  records, occurrences = read_dimension_records(output, d, cutoff)
  failures = Dict{String,String}()
  verified = 0
  for (identifier, row) in records
    get(row, "decision", nothing) == "proved_yes" || continue
    if verify_certificates
      path = get(row, "certificate", nothing)
      if path === nothing || !isfile(String(path))
        failures[identifier] = "missing certificate"
        continue
      end
      certificate = read_certificate(String(path))
      certificate.identifier == identifier || begin
        failures[identifier] = "certificate identifier mismatch"; continue
      end
      dimension(certificate.source) == d || begin
        failures[identifier] = "certificate dimension mismatch"; continue
      end
      certificate_respects_cutoff(certificate, cutoff) || begin
        failures[identifier] = "certificate exceeds the dimension-$cutoff assumption"; continue
      end
      report = verify_certificate(
        certificate; audit_source_classification,
      )
      report.passed || begin
        failures[identifier] = report.message; continue
      end
    end
    verified += 1
  end
  decisions = count_strings(collect(values(records)), "decision")
  full_scope = get(summary, "full_dimension_scope", false) === true
  source_exhausted = get(summary, "source_exhausted", false) === true
  all_proved = get(decisions, "proved_yes", 0) == length(records)
  t34 = t34_summary(records, false)
  t34_ok = !t34["required"] || t34["fully_verified"]
  complete = full_scope && source_exhausted && all_proved &&
             isempty(failures) && t34_ok
  return Dict{String,Any}(
    "target_dimension" => d,
    "assumed_verified_through_dimension" => cutoff,
    "records" => length(records),
    "duplicate_journal_entries" => sum(values(occurrences); init=0) - length(occurrences),
    "decisions" => decisions,
    "verified_certificates" => verified,
    "certificate_failures" => failures,
    "t34" => t34,
    "complete" => complete,
    "verified_through_dimension" => complete ? d : d - 1,
  )
end
