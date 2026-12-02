# The two special cases, T(3,4) = T((4,4,4),(3,3,3,3)) = F.6D.2616 and T(3,5) = T((5,5,5),(3,3,3,3,3))
# = F.8D.196523, and the flow polytope R = F.6D.0803: their quadratic triangulations were found by
# searches on all lattice points (the height search, src/height_search, for T(3,4) and T(3,5),
# continued for some runs of T(3,5) by the search on pairs, src/search_on_pairs; see transportation/t35; for R a
# carrier SAT search, now superseded by projection: discovery/R) and are certified as *direct*
# certificates (`HPPS.DirectCertificate`): points, heights, edges, maximal simplices.
#
# This file provides
#   * the transportation polytope T(r,s) in the free-entry coordinates of the paper
#     (`transportation_system`), tables <-> points,
#   * a reader for the "materialized" JSON schema the three triangulations were recorded in
#     (`points`, `edges`, `maximal_simplices`, `regular_height_vector`,
#     `expected_normalized_volume`), producing a `DirectCertificate`,
#   * the identification of a certificate's facet presentation with the polyDB presentation
#     by an explicit unimodular map (`identify_facet_systems`), used by `verify` so that a
#     direct certificate in transportation coordinates proves the statement about the polyDB
#     polytope.

"""
    transportation_system(r, s) -> FacetSystem

`T(r,s)` = nonnegative `r×s` tables with row sums `s` and column sums `r`, after subtracting
the all-ones table, in the coordinates `y_ij` (`i < r`, `j < s`, row-major).  The `r·s`
inequalities `1 + y_ij ≥ 0` (the dependent entries expanded) in row-major order; all
constants are one, so the presentation is reflexive with the origin as the interior point.
"""
function transportation_system(r::Int, s::Int)
  r >= 2 && s >= 2 || throw(ArgumentError("T(r,s) needs r, s ≥ 2"))
  d = (r - 1) * (s - 1)
  index(i, j) = (i - 1) * (s - 1) + j
  normals = zeros(Int, r * s, d)
  row = 0
  for i in 1:r, j in 1:s
    row += 1
    if i < r && j < s
      normals[row, index(i, j)] = 1
    elseif i < r
      for jj in 1:(s - 1)
        normals[row, index(i, jj)] = -1
      end
    elseif j < s
      for ii in 1:(r - 1)
        normals[row, index(ii, j)] = -1
      end
    else
      for ii in 1:(r - 1), jj in 1:(s - 1)
        normals[row, index(ii, jj)] = 1
      end
    end
  end
  return FacetSystem(ones(Int, r * s), normals)
end

"""The full `r×s` table (row-major vector) of the point `y` of `transportation_system(r, s)`."""
function transportation_table(r::Int, s::Int, y::AbstractVector{<:Integer})
  system = transportation_system(r, s)
  return [1 + sum(system.normals[f, k] * y[k] for k in 1:size(system.normals, 2)) for f in 1:(r * s)]
end

"""The point `y` of `transportation_system(r, s)` with the given row-major table."""
function transportation_point(r::Int, s::Int, table::AbstractVector{<:Integer})
  length(table) == r * s || throw(ArgumentError("a table of $r×$s entries is required"))
  return [table[(i - 1) * s + j] - 1 for i in 1:(r - 1) for j in 1:(s - 1)]
end

facet_rows_of(system::FacetSystem) =
  [vcat(Int(system.constants[f]), vec(system.normals[f, :])) for f in 1:nfacets(system)]

"""
    materialized_direct_certificate(path; facets, identifier=nothing, transportation=nothing)

Read a triangulation recorded in the materialized schema (`points`, zero-based `edges`,
optional zero-based `maximal_simplices`, `regular_height_vector`,
`expected_normalized_volume`).  `facets` are the rows `b + a·x ≥ 0` of the polytope in the
coordinates of the stored points; with `transportation=(r, s)` the stored points are
`r×s` tables and are converted to the coordinates of `transportation_system(r, s)`, whose
facets are used.
"""
function materialized_direct_certificate(
  path::AbstractString;
  facets::Union{Nothing,AbstractVector}=nothing,
  identifier::Union{Nothing,AbstractString}=nothing,
  transportation::Union{Nothing,Tuple{Int,Int}}=nothing,
)
  data = JSON3.read(QT.read_json_text(path))
  id = identifier === nothing ? String(data["polydb_id"]) : String(identifier)
  raw = [Int.(collect(row)) for row in data["points"]]
  if transportation !== nothing
    r, s = transportation
    points_rows = [transportation_point(r, s, table) for table in raw]
    all(transportation_table(r, s, y) == table for (y, table) in zip(points_rows, raw)) ||
      error("a stored table does not have the margins of T($r,$s)")
    rows = facet_rows_of(transportation_system(r, s))
  else
    facets === nothing && throw(ArgumentError("facets are required unless transportation=(r, s)"))
    points_rows = raw
    rows = [Int.(collect(row)) for row in facets]
  end
  points = reduce(vcat, [reshape(p, 1, :) for p in points_rows])
  edges = haskey(data, "edges") ? [(Int(e[1]) + 1, Int(e[2]) + 1) for e in data["edges"]] : nothing
  simplices = haskey(data, "maximal_simplices") && !(data["maximal_simplices"] isa AbstractString) ?
    [sort!(Int.(collect(cell)) .+ 1) for cell in data["maximal_simplices"]] : nothing
  provenance = Dict{String,Any}(
    "source_file" => basename(path),
    "source_sha256" => bytes2hex(sha256(read(path))),
    "indexing_of_source" => string(get(data, "indexing", "")),
  )
  haskey(data, "search") && (provenance["search"] = Dict{String,Any}(String(k) => v for (k, v) in pairs(data["search"])))
  transportation === nothing || (provenance["coordinates"] = "transportation_system($(transportation[1]), $(transportation[2])): free entries y_ij, i<r, j<s, row-major; stored tables converted by transportation_point")
  return QT.DirectCertificate(
    id, rows, points, Int.(collect(data["regular_height_vector"])), edges, simplices,
    QT.IntRow[], Int(data["expected_normalized_volume"]), provenance,
  )
end

"""
    identify_facet_systems(certificate_facets, reference_facets) -> (; mapping, transform) or nothing

An explicit unimodular identification of two reflexive presentations (all constants one):
`transform` maps a point of the reference system to a point of the certificate system,
`reference_normals * transform == certificate_normals[mapping, :]`.
"""
function identify_facet_systems(certificate_facets, reference_facets)
  certificate_system = facet_system([Int.(collect(row)) for row in certificate_facets])
  reference_system = facet_system([Int.(collect(row)) for row in reference_facets])
  all_unit_constants(certificate_system) && all_unit_constants(reference_system) ||
    throw(ArgumentError("facet identification is implemented for reflexive presentations (all constants one)"))
  dimension(certificate_system) == dimension(reference_system) || return nothing
  nfacets(certificate_system) == nfacets(reference_system) || return nothing
  return unimodular_row_configuration_map(reference_system.normals, certificate_system.normals)
end

# ---------------------------------------------------------------------------
# the three recorded direct certificates
# ---------------------------------------------------------------------------
"""`T((4,4,4),(3,3,3,3))` = `F.6D.2616`, from `transportation/t34/height_search_qt.json` (polyDB coordinates) and polyDB's facet rows: the
triangulation found by the height search (Algorithm 3.8) from the framing graph, 106 moves (2026-11-18; paper,
Section 4.2)."""
t34_direct_certificate(path::AbstractString, polydb_facets) =
  materialized_direct_certificate(path; facets=polydb_facets, identifier="F.6D.2616")

"""`T((5,5,5),(3,3,3,3,3))` = `F.8D.196523`, from a materialized triangulation in tables (`F.8D.196523.quadratic_triangulation.json`, as written by `transportation/t35/export_certificate.py`)."""
t35_direct_certificate(path::AbstractString) =
  materialized_direct_certificate(path; transportation=(3, 5), identifier="F.8D.196523")

"""The flow polytope `R` = `F.6D.0803`, from its materialized file and its polyDB facet rows."""
r_direct_certificate(path::AbstractString, polydb_facets) =
  materialized_direct_certificate(path; facets=polydb_facets, identifier="F.6D.0803")
