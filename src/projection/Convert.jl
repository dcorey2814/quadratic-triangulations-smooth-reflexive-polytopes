# Conversion of projection certificates written in other schemas into the package's own
# `HPPSCertificate`, so that one replay (`verify_certificate`) covers every projection case.
#
# Two foreign schemas occur in the computation:
#
#   * `hpps_coordinate_terminal_v1` + `regular_unimodular_hpps_v1`: the chain records
#     of the hardest dimension-9 cases (`<id>.terminal.json` + `<id>.rut_certificate.json.gz`).
#     Each stage applies an optional unimodular `coordinate_transform` and deletes
#     `coordinate_one_based`.
#   * the Python prover's lift of `F.8D.196522`
#     (`F.8D.196522.terminal5_quadratic_triangulation.json`): `chimney_steps`, each with a
#     `normalization_map` followed by deletion of normalized coordinate 0.
#
# Both are chains "unimodular map, then delete one coordinate".  A rotation permutation turns
# "delete coordinate c" into "delete coordinate 1 and keep the others in order", the per-stage
# maps compose into one normalization (`compose_direction_normalization`), and
# `build_certificate` recomputes every projection step and audit from the source polytope.
# Nothing is copied from the foreign file except the chain's directions and the terminal data
# (points, simplices, heights, walls), all of which the replay checks again.

"""Permutation matrix moving coordinate `c` to position 1 and shifting 1..c-1 down by one."""
function rotation_to_front(d::Int, c::Int)::Matrix{Int}
  1 <= c <= d || throw(ArgumentError("coordinate $c out of range"))
  map = zeros(Int, d, d)
  map[1, c] = 1
  for i in 1:(c - 1)
    map[i + 1, i] = 1
  end
  for i in (c + 1):d
    map[i, i] = 1
  end
  return map
end

"""Sort terminal points lexicographically and re-index simplices and heights accordingly."""
function canonical_terminal_order(points::Matrix{Int}, simplices::Vector{Vector{Int}}, heights::Vector{Int})
  order = sortperm(collect(eachrow(points)); by=collect)
  position = invperm(order)
  return (
    points=points[order, :],
    simplices=[sort!([position[v] for v in cell]) for cell in simplices],
    heights=heights[order],
  )
end

"""
    chain_certificate(P, identifier, maps, terminal; max_combinations=nothing)

Assemble a projection certificate from per-stage unimodular maps (`maps[k]` acts on the state
before its k-th deletion, which is always of coordinate 1) and a terminal triangulation.
The chain is recomputed by `build_certificate`; the result is not yet verified.
"""
function chain_certificate(
  P::Polyhedron, identifier::AbstractString, maps::Vector{Matrix{Int}},
  terminal::TerminalCertificate; max_combinations::Union{Nothing,Int}=nothing,
)
  d = ambient_dim(P)
  for (k, map) in enumerate(maps)
    size(map) == (d - k + 1, d - k + 1) ||
      throw(DimensionMismatch("stage $k map has size $(size(map)), expected $(d - k + 1)"))
  end
  normalization = compose_direction_normalization(maps, d)
  initial = ProjectionState(transform_polytope(P, normalization), IntRow[])
  return build_certificate(
    P, String(identifier), :admissible_direction_chain, normalization, initial,
    fill(1, length(maps)), terminal; max_combinations,
  )
end

"""
    convert_chain_record(P, terminal_json, certificate_json; identifier, max_combinations)

Read a chain record `<id>.terminal.json` (schema `hpps_coordinate_terminal_v1`) and
`<id>.rut_certificate.json.gz` (schema `regular_unimodular_hpps_v1`, zero-based simplices)
and return an `HPPSCertificate` for the polytope `P`, whose facets must equal the record's
`original_facets` up to order and scaling.  Verify the result with `verify_certificate`.
"""
function convert_chain_record(
  P::Polyhedron, terminal_json::AbstractString, certificate_json::AbstractString;
  identifier::Union{Nothing,AbstractString}=nothing,
  max_combinations::Union{Nothing,Int}=nothing,
)
  record = JSON3.read(read_json_text(terminal_json))
  String(record["schema"]) == "hpps_coordinate_terminal_v1" || error("unexpected terminal schema")
  cert = JSON3.read(read_json_text(certificate_json))
  id = identifier === nothing ? String(record["polydb_id"]) : String(identifier)
  original = sort!([primitive_row(Int.(collect(row))) for row in record["original_facets"]])
  original == facet_rows(P) || error("the record's original facets are not the facets of P")
  d = ambient_dim(P)
  maps = Matrix{Int}[]
  for (k, stage) in enumerate(record["stages"])
    current = d - k + 1
    transform = stage["coordinate_transform"]
    base = transform === nothing ? identity_matrix(current) : parse_matrix(transform)
    size(base) == (current, current) || error("stage $k transform has the wrong size")
    push!(maps, rotation_to_front(current, Int(stage["coordinate_one_based"])) * base)
  end
  raw_points = parse_matrix(cert["points"])
  raw_points == parse_matrix(record["points"]) ||
    error("certificate points differ from the terminal record's points")
  zero_based = get(cert, "point_indices_zero_based", true) == true
  raw_simplices = [Int.(collect(cell)) .+ (zero_based ? 1 : 0) for cell in cert["maximal_simplices"]]
  raw_heights = Int.(collect(cert["heights"]))
  ordered = canonical_terminal_order(raw_points, raw_simplices, raw_heights)
  walls = canonical_walls([Int.(collect(row)) for row in record["walls"]])
  terminal = TerminalCertificate(
    ordered.points, canonical_cells(ordered.simplices), ordered.heights, walls,
    Int(cert["normalized_volume"]), :converted_collaborator_chain,
    Dict{String,Any}(
      "source_schema" => String(cert["schema"]),
      "source_method" => string(get(cert, "method", "")),
      "terminal_file" => basename(terminal_json),
      "certificate_file" => basename(certificate_json),
      "certificate_sha256" => bytes2hex(sha256(read(certificate_json))),
    ),
  )
  return chain_certificate(P, id, maps, terminal; max_combinations)
end

"""
    convert_python_prover_lift(P, terminal_json; identifier, max_combinations)

Read the Python prover's `*.terminalK_quadratic_triangulation.json` (field `chimney_steps`,
each a `normalization_map` followed by deletion of normalized coordinate 0, then `core_points`,
zero-based `maximal_simplices`, `regular_height_vector`) and return an `HPPSCertificate` for
`P`.  Verify the result with `verify_certificate`.
"""
function convert_python_prover_lift(
  P::Polyhedron, terminal_json::AbstractString;
  identifier::Union{Nothing,AbstractString}=nothing,
  max_combinations::Union{Nothing,Int}=nothing,
)
  data = JSON3.read(read_json_text(terminal_json))
  id = identifier === nothing ? replace(String(data["polydb_id"]), r"\.terminal\d+$" => "") : String(identifier)
  d = ambient_dim(P)
  maps = Matrix{Int}[]
  walls = IntRow[]
  for (k, step) in enumerate(data["chimney_steps"])
    current = d - k + 1
    map = parse_matrix(step["normalization_map"])
    size(map) == (current, current) || error("step $k normalization has the wrong size")
    deleted = Int(get(step, "deleted_normalized_coordinate", 0)) + 1
    push!(maps, rotation_to_front(current, deleted) * map)
    walls = canonical_walls([Int.(collect(row)) for row in step["target"]["walls"]])
  end
  raw_points = parse_matrix(data["core_points"])
  raw_simplices = [Int.(collect(cell)) .+ 1 for cell in data["maximal_simplices"]]
  raw_heights = Int.(collect(data["regular_height_vector"]))
  ordered = canonical_terminal_order(raw_points, raw_simplices, raw_heights)
  volume = haskey(data, "core_record") ? Int(data["core_record"]["LATTICE_VOLUME"]) : length(raw_simplices)
  terminal = TerminalCertificate(
    ordered.points, canonical_cells(ordered.simplices), ordered.heights, walls, volume,
    :converted_python_prover_lift,
    Dict{String,Any}(
      "source_file" => basename(terminal_json),
      "source_sha256" => bytes2hex(sha256(read(terminal_json))),
      "search" => haskey(data, "search") ? Dict{String,Any}(String(k) => v for (k, v) in pairs(data["search"])) : Dict{String,Any}(),
    ),
  )
  return chain_certificate(P, id, maps, terminal; max_combinations)
end
