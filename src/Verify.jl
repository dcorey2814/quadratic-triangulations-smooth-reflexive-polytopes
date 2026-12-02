# The entry point for reader verification: one function that replays a certificate of any of the three kinds.
#
#   structural  proof tree (`*.proof.json[.gz]`, portfolio layer); leaves are elementary
#               terminals, known smooth reflexive bases of smaller dimension, or a projection
#               certificate in the `.hpps.json[.gz]` sidecar
#   projection  native HPPS certificate (`*.hpps.json[.gz]`, `*.p22_proof.json.gz`, ...)
#   direct      `direct_quadratic_triangulation_v1` (points, heights, edges / simplices)
#
# `verify(path)` detects the kind from the file, replays it, and enforces the staged
# assumption: a certificate for a d-dimensional polytope may cite the smooth reflexive
# catalog only through dimension d-1.  It proves the statement for the polytope whose facets
# the certificate carries; `reference_facets` (the classification's facets for the claimed
# identifier) binds that polytope to the identifier, by equality for structural and
# projection certificates and by an explicit unimodular identification for direct ones.

"""Peek at a certificate file and classify it as `:structural`, `:projection` or `:direct`."""
function certificate_kind(path::AbstractString)
  data = JSON3.read(QT.read_json_text(path))
  haskey(data, "schema") && String(data["schema"]) == QT.DIRECT_SCHEMA && return :direct
  haskey(data, "projection_chain") && return :projection
  haskey(data, "children") && haskey(data, "identifier") && return :structural
  error("unrecognized certificate file $path")
end

"""
    source_polytope(certificate::HPPS.HPPSCertificate)

The polytope a projection certificate is about, in its original coordinates: the first
step's source snapshot (facets in normalized coordinates `y = B x`) pulled back along `B`.
"""
function source_polytope(certificate::QT.HPPSCertificate)
  B = certificate.normalization
  if isempty(certificate.steps)
    normalized = convex_hull(matrix(QQ, certificate.terminal.points))
    return QT.transform_polytope(normalized, certificate.normalization_inverse)
  end
  rows = certificate.steps[1].source.facets
  facets = [vcat(row[1], vec(permutedims(row[2:end]) * B)) for row in rows]
  return QT.lattice_polytope(facets)
end

sorted_primitive_rows(rows) = sort!([QT.primitive_row(Int.(collect(row))) for row in rows])

"""Run `f()` with `QTRI_ARRANGEMENT_PREFIX_SUBSETS` set to `prefix_subsets` (nothing = unchanged)."""
function with_prefix_subsets(f, prefix_subsets)
  prefix_subsets === nothing && return f()
  name = "QTRI_ARRANGEMENT_PREFIX_SUBSETS"
  previous = get(ENV, name, nothing)
  ENV[name] = string(prefix_subsets)
  try
    return f()
  finally
    previous === nothing ? delete!(ENV, name) : (ENV[name] = previous)
  end
end

"""
    verify(path; reference_facets=nothing, max_combinations=nothing, prefix_subsets=nothing,
           terminal_check=:criterion, audit_source_classification=false)

Replay the certificate at `path`.  Returns a named tuple `(; passed, message, kind, identifier,
dimension, detail)`; `detail` records the method and terminal statistics for the ledger.
"""
function verify(
  path::AbstractString;
  reference_facets=nothing,
  max_combinations::Union{Nothing,Int}=nothing,
  prefix_subsets=nothing,
  terminal_check::Symbol=:criterion,
  audit_source_classification::Bool=false,
)
  detail = Dict{String,Any}()
  kind = try
    certificate_kind(path)
  catch error
    return (; passed=false, message=first(split(sprint(showerror, error), '\n')), kind=:unknown,
            identifier=basename(path), dimension=0, detail)
  end
  try
    if kind == :direct
      certificate = QT.read_direct_certificate(path)
      report = QT.verify_direct(certificate)
      report.passed || return (; passed=false, message=report.message, kind, identifier=certificate.identifier,
                                dimension=size(certificate.points, 2), detail)
      if reference_facets !== nothing
        identification = identify_facet_systems(certificate.facets, reference_facets)
        identification === nothing && return (; passed=false,
          message="the certificate's facet presentation is not unimodularly equivalent to the reference facets",
          kind, identifier=certificate.identifier, dimension=size(certificate.points, 2), detail)
        detail["identification_transform"] = [collect(row) for row in eachrow(identification.transform)]
      end
      detail["points"] = size(certificate.points, 1)
      detail["normalized_volume"] = certificate.normalized_volume
      detail["edges"] = certificate.edges === nothing ? nothing : length(certificate.edges)
      return (; passed=true, message=report.message, kind, identifier=certificate.identifier,
              dimension=size(certificate.points, 2), detail)
    elseif kind == :structural
      certificate = read_certificate(path)
      d = dimension(certificate.source)
      report = with_prefix_subsets(prefix_subsets) do
        verify_certificate(certificate; audit_source_classification)
      end
      report.passed || return (; passed=false, message=report.message, kind,
                                identifier=certificate.identifier, dimension=d, detail)
      certificate_respects_cutoff(certificate, d - 1) || return (; passed=false,
        message="certificate cites the smooth reflexive catalog in dimension ≥ $d", kind,
        identifier=certificate.identifier, dimension=d, detail)
      if reference_facets !== nothing
        certificate.source == facet_system([Int.(collect(row)) for row in reference_facets]) ||
          return (; passed=false, message="the certificate's source facets differ from the reference facets",
                  kind, identifier=certificate.identifier, dimension=d, detail)
      end
      detail["method"] = String(certificate.method)
      if certificate.hpps !== nothing
        terminal_detail!(detail, certificate.hpps)
      end
      return (; passed=true, message=report.message, kind, identifier=certificate.identifier, dimension=d, detail)
    else
      certificate = QT.read_certificate(path)
      P = source_polytope(certificate)
      d = ambient_dim(P)
      if reference_facets !== nothing
        QT.facet_rows(P) == sorted_primitive_rows(reference_facets) ||
          return (; passed=false, message="the certificate's source polytope differs from the reference facets",
                  kind, identifier=certificate.identifier, dimension=d, detail)
      end
      report = with_prefix_subsets(prefix_subsets) do
        QT.verify_certificate(P, certificate; max_combinations, terminal_check)
      end
      report.passed || return (; passed=false, message=report.message, kind,
                                identifier=certificate.identifier, dimension=d, detail)
      terminal_detail!(detail, certificate)
      return (; passed=true, message=report.message, kind, identifier=certificate.identifier, dimension=d, detail)
    end
  catch error
    return (; passed=false, message=first(split(sprint(showerror, error), '\n')), kind,
            identifier=basename(path), dimension=0, detail)
  end
end

function terminal_detail!(detail, hpps::QT.HPPSCertificate)
  terminal = hpps.terminal
  detail["normalization"] = String(hpps.normalization_kind)
  detail["projection_steps"] = length(hpps.steps)
  detail["chain"] = [step.deleted_coordinate for step in hpps.steps]
  detail["terminal_dimension"] = size(terminal.points, 2)
  detail["terminal_points"] = size(terminal.points, 1)
  detail["terminal_simplices"] = length(terminal.maximal_simplices)
  detail["terminal_walls"] = length(terminal.walls)
  detail["terminal_method"] = String(terminal.discovery_method)
  return detail
end

# ---------------------------------------------------------------------------
# ledgers: one row per polytope of the classification
# ---------------------------------------------------------------------------
const LEDGER_COLUMNS = ["id", "class", "route", "normalization", "chain", "terminal_dim",
                        "terminal_method", "certificate", "sha256"]

"""Read a ledger (`.tsv` or `.tsv.gz`) into a vector of `Dict{String,String}` rows."""
function read_ledger(path::AbstractString)
  text = QT.read_json_text(path)          # plain or gzip text
  lines = split(text, '\n'; keepempty=false)
  header = split(lines[1], '\t')
  rows = Dict{String,String}[]
  for line in lines[2:end]
    startswith(line, '#') && continue
    fields = split(line, '\t')
    push!(rows, Dict{String,String}(String(h) => String(get(fields, i, "")) for (i, h) in enumerate(header)))
  end
  return rows
end

"""Write ledger rows (dicts with the `LEDGER_COLUMNS` keys) as a tab-separated file."""
function write_ledger(path::AbstractString, rows)
  QT.write_json_text(path) do io
    println(io, join(LEDGER_COLUMNS, '\t'))
    for row in rows
      println(io, join((string(get(row, column, "")) for column in LEDGER_COLUMNS), '\t'))
    end
  end
  return path
end

"""
    coverage_report(ledger_rows, classification_ids) -> NamedTuple

The identifier set of the ledger must equal the classification's, with no repeats.
"""
function coverage_report(ledger_rows, classification_ids)
  ledger_ids = [row["id"] for row in ledger_rows]
  repeated = length(ledger_ids) - length(unique(ledger_ids))
  expected = Set(String.(classification_ids))
  found = Set(ledger_ids)
  missing = sort!(collect(setdiff(expected, found)))
  extra = sort!(collect(setdiff(found, expected)))
  by_class = Dict{String,Int}()
  for row in ledger_rows
    by_class[row["class"]] = get(by_class, row["class"], 0) + 1
  end
  return (; complete=(repeated == 0 && isempty(missing) && isempty(extra)),
          rows=length(ledger_rows), classification=length(expected), repeated,
          missing, extra, by_class)
end
