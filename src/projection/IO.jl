matrix_rows(data::AbstractMatrix) = [collect(row) for row in eachrow(data)]

snapshot_dict(data::StateSnapshot) = Dict(
  "facets" => data.facets,
  "vertices" => data.vertices,
  "walls" => data.walls,
)

audit_dict(data::ArrangementAudit) = Dict(
  "integral" => data.integral,
  "candidate_row_subsets" => data.candidate_subsets,
  "nonsingular_subsets" => data.nonsingular_subsets,
  "feasible_intersections" => data.feasible_intersections,
  "vertices" => data.vertices,
  "fractional_witness" => data.fractional_witness === nothing ? nothing :
                          string.(data.fractional_witness),
)

"""Convert a certificate to a plain object suitable for JSON serialization."""
function certificate_dict(certificate::HPPSCertificate)
  return Dict(
    "schema_version" => 1,
    "decision" => "PROVED_YES",
    "polytope_id" => certificate.identifier,
    "method" => isempty(certificate.steps) ?
                "direct_terminal_quadratic_triangulation" :
                "iterated_hpps_projection",
    "theorems" => ["HPPS Theorem 2.8", "HPPS Theorem 2.10"],
    "normalization" => Dict(
      "kind" => String(certificate.normalization_kind),
      "map_original_to_normalized" => matrix_rows(certificate.normalization),
      "map_normalized_to_original" => matrix_rows(certificate.normalization_inverse),
    ),
    "projection" => Dict(
      "convention" => "q = matrix * p",
      "matrix" => matrix_rows(certificate.projection),
      "integer_right_inverse" => matrix_rows(certificate.right_inverse),
      "kernel_basis_columns" => matrix_rows(certificate.kernel_basis),
    ),
    "projection_chain" => [Dict(
      "deleted_current_coordinate" => step.deleted_coordinate,
      "source" => snapshot_dict(step.source),
      "target" => snapshot_dict(step.target),
      "push_forward_integrality" => audit_dict(step.arrangement),
    ) for step in certificate.steps],
    "terminal_quadratic_triangulation" => Dict(
      "indexing" => "one-based",
      "points" => matrix_rows(certificate.terminal.points),
      "maximal_simplices" => certificate.terminal.maximal_simplices,
      "regular_height_vector" => certificate.terminal.heights,
      "walls" => certificate.terminal.walls,
      "expected_normalized_volume" => certificate.terminal.normalized_volume,
      "discovery_method" => String(certificate.terminal.discovery_method),
      "discovery_metadata" => certificate.terminal.discovery_metadata,
    ),
    "upstairs_triangulation_materialized" => false,
    "conclusion" => "The terminal quadratic triangulation refines every carried wall; exact integral HPPS replay proves existence upstairs.",
  )
end

function write_json_text(write_payload, path)
  open(path, "w") do raw
    if endswith(lowercase(path), ".gz")
      compressed = GzipCompressorStream(raw)
      try
        write_payload(compressed)
      finally
        close(compressed)
      end
    else
      write_payload(raw)
    end
  end
end

function read_json_text(path)
  open(path) do raw
    if endswith(lowercase(path), ".gz")
      compressed = GzipDecompressorStream(raw)
      try
        return read(compressed, String)
      finally
        close(compressed)
      end
    end
    return read(raw, String)
  end
end

"""Write a human-readable JSON certificate, optionally compressed as `.gz`."""
function write_certificate(path::AbstractString, certificate::HPPSCertificate)
  write_json_text(path) do io
    JSON3.pretty(io, certificate_dict(certificate))
    println(io)
  end
  return path
end

function parse_matrix(data)::Matrix{Int}
  rows = [Int.(collect(row)) for row in data]
  isempty(rows) && return Matrix{Int}(undef, 0, 0)
  width = length(first(rows))
  all(length(row) == width for row in rows) || error("ragged matrix in certificate")
  return reduce(vcat, [reshape(row, 1, :) for row in rows])
end

function parse_snapshot(data)::StateSnapshot
  return StateSnapshot(
    [Int.(collect(row)) for row in data["facets"]],
    [Int.(collect(row)) for row in data["vertices"]],
    [Int.(collect(row)) for row in data["walls"]],
  )
end

function parse_audit(data)::ArrangementAudit
  data["integral"] == true || error("positive certificates require integral steps")
  data["fractional_witness"] === nothing ||
    error("an integral step cannot contain a fractional witness")
  return ArrangementAudit(
    true,
    Int(data["candidate_row_subsets"]),
    Int(data["nonsingular_subsets"]),
    Int(data["feasible_intersections"]),
    [Int.(collect(point)) for point in data["vertices"]],
    nothing,
  )
end

"""Read a plain or gzip-compressed certificate written by `write_certificate`."""
function read_certificate(path::AbstractString)::HPPSCertificate
  data = JSON3.read(read_json_text(path))
  Int(data["schema_version"]) == 1 || error("unsupported certificate schema")
  String(data["decision"]) == "PROVED_YES" || error("record is not a positive certificate")
  data["upstairs_triangulation_materialized"] == false ||
    error("HPPS certificates must not claim a materialized upstairs triangulation")
  normalization = data["normalization"]
  projection = data["projection"]
  steps = ProjectionStepCertificate[
    ProjectionStepCertificate(
      Int(step["deleted_current_coordinate"]),
      parse_snapshot(step["source"]),
      parse_snapshot(step["target"]),
      parse_audit(step["push_forward_integrality"]),
    ) for step in data["projection_chain"]
  ]
  terminal = data["terminal_quadratic_triangulation"]
  return HPPSCertificate(
    String(data["polytope_id"]),
    Symbol(normalization["kind"]),
    parse_matrix(normalization["map_original_to_normalized"]),
    parse_matrix(normalization["map_normalized_to_original"]),
    parse_matrix(projection["matrix"]),
    parse_matrix(projection["integer_right_inverse"]),
    parse_matrix(projection["kernel_basis_columns"]),
    steps,
    TerminalCertificate(
      parse_matrix(terminal["points"]),
      [Int.(collect(cell)) for cell in terminal["maximal_simplices"]],
      Int.(collect(terminal["regular_height_vector"])),
      [Int.(collect(row)) for row in terminal["walls"]],
      Int(terminal["expected_normalized_volume"]),
      haskey(terminal, "discovery_method") ?
        Symbol(terminal["discovery_method"]) : :unspecified,
      haskey(terminal, "discovery_metadata") ?
        Dict{String,Any}(String(key) => value
                         for (key, value) in pairs(terminal["discovery_metadata"])) :
        Dict{String,Any}(),
    ),
  )
end

"""
Load the original prover's JSON input format.

Returns `(identifier=..., polytope=...)`.
"""
function load_polytope(path::AbstractString)
  data = JSON3.read(read(path, String))
  haskey(data, "facets") || error("input JSON needs a facets array")
  identifier = haskey(data, "id") ? String(data["id"]) : "input"
  facets = [Int.(collect(row)) for row in data["facets"]]
  P = lattice_polytope(facets)
  if haskey(data, "vertices") && data["vertices"] !== nothing
    supplied = [Int.(collect(point)) for point in data["vertices"]]
    if !isempty(supplied) && length(first(supplied)) == ambient_dim(P) + 1
      all(first(point) == 1 for point in supplied) ||
        error("homogeneous vertices must start with one")
      supplied = [point[2:end] for point in supplied]
    end
    sort!(supplied)
    supplied == integer_vertices(P) ||
      error("supplied vertices are not the complete vertex set")
  end
  volume_key = haskey(data, "normalized_volume") ? "normalized_volume" :
               haskey(data, "LATTICE_VOLUME") ? "LATTICE_VOLUME" : nothing
  if volume_key !== nothing && data[volume_key] !== nothing
    Int(data[volume_key]) == Int(normalized_volume(P)) ||
      error("supplied normalized volume is wrong")
  end
  return (identifier=identifier, polytope=P)
end
