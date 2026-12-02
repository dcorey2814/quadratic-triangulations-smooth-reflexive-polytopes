const SMOOTH_FANO_8D_COUNT = 749_892
const SMOOTH_FANO_8D_SHA256 =
  "3f69fb6361c1742030d8251c2abb560635c7ee5f1f55f71b04817e5967cf092c"

function tar_text(header, range)
  bytes = header[range]
  stop = findfirst(==(0x00), bytes)
  stop === nothing || (bytes = bytes[1:stop-1])
  return String(bytes)
end

function tar_size(header)
  text = strip(tar_text(header, 125:136), ['\0', ' '])
  isempty(text) ? 0 : parse(Int, text; base=8)
end

function parse_vertex_xml(data::Vector{UInt8})
  vertices = Vector{Vector{Int}}()
  for match in eachmatch(r"<v>([^<]+)</v>", String(data))
    row = parse.(Int, split(match.captures[1]))
    length(row) == 9 && row[1] == 1 || error("malformed homogeneous vertex")
    push!(vertices, row[2:end])
  end
  isempty(vertices) && error("vertex record is empty")
  sort!(vertices)
  return reduce(vcat, [reshape(vertex, 1, :) for vertex in vertices])
end

"""Stream the official polymake vertex shards over an index range.

The `.tgz` files are read directly; they are never extracted to disk.  The
returned complete vertex lists make the simplex-gap incidence test purely
integral and avoid constructing the projected side polytope.
"""
function smooth_fano_8d_vertices(
  directory::AbstractString;
  start_index::Int=0,
  stop_index::Int=SMOOTH_FANO_8D_COUNT,
)
  0 <= start_index <= stop_index <= SMOOTH_FANO_8D_COUNT ||
    throw(ArgumentError("invalid vertex-shard range"))
  return Channel{NamedTuple}(32) do channel
    start_index == stop_index && return
    first_shard = start_index ÷ 10_000
    last_shard = (stop_index - 1) ÷ 10_000
    for shard in first_shard:last_shard
      path = joinpath(directory, "fano-v8d-$shard.tgz")
      isfile(path) || throw(ArgumentError("missing vertex shard $path"))
      open(path) do compressed
        source = GzipDecompressorStream(compressed)
        header = Vector{UInt8}(undef, 512)
        while readbytes!(source, header, 512) == 512
          all(iszero, header) && break
          name = tar_text(header, 1:100)
          size = tar_size(header)
          data = read(source, size)
          padding = mod(-size, 512)
          padding == 0 || read(source, padding)
          match = Base.match(r"\.(\d{6})\.poly$", name)
          match === nothing && continue
          index = parse(Int, match.captures[1])
          start_index <= index < stop_index || continue
          put!(channel, (
            index=index,
            identifier="F.8D." * lpad(string(index), 6, '0'),
            vertices=parse_vertex_xml(data),
            provenance=path * ":" * name,
          ))
        end
        close(source)
      end
    end
  end
end

"""Stream Paffenholz's compressed facet archive without making polyhedra."""
function smooth_fano_8d_records(
  path::AbstractString;
  verify_source::Bool=true,
  start_index::Int=0,
  stop_index::Union{Nothing,Int}=nothing,
)
  start_index >= 0 || throw(ArgumentError("start_index must be nonnegative"))
  stop_index === nothing || stop_index >= start_index ||
    throw(ArgumentError("stop_index must not precede start_index"))
  if verify_source
    actual = open(path) do io
      bytes2hex(sha256(io))
    end
    actual == SMOOTH_FANO_8D_SHA256 ||
      throw(ArgumentError("smooth-Fano archive SHA-256 mismatch"))
  end
  return Channel{NamedTuple}(32) do channel
    open(path) do compressed
      source = GzipDecompressorStream(compressed)
      rows = Vector{Vector{Int}}()
      index = -1
      function emit!()
        index < 0 && return false
        isempty(rows) && error("empty FACETS record")
        if index < start_index
          empty!(rows)
          return false
        end
        if stop_index !== nothing && index >= stop_index
          empty!(rows)
          return true
        end
        identifier = "F.8D." * lpad(string(index), 6, '0')
        put!(channel, (
          index=index, identifier=identifier, facets=facet_system(rows),
          source_class=:smooth_reflexive,
          provenance="Paffenholz smooth_fano_8d.gz:$index",
        ))
        empty!(rows)
        return false
      end
      stopped = false
      for raw in eachline(source)
        line = strip(raw)
        if line == "FACETS"
          if emit!()
            stopped = true
            break
          end
          index += 1
        elseif !isempty(line)
          index >= 0 || error("facet row before FACETS marker")
          row = parse.(Int, split(line))
          length(row) == 9 && row[1] == 1 || error("malformed 8D facet row")
          push!(rows, row)
        end
      end
      stopped || emit!()
      close(source)
    end
  end
end

"""Run a resumable JSONL portfolio search over the official 8D archive.

Each line records the decision and special method.  Positive certificates are
written separately only when `certificate_directory` is supplied.  When
`identifiers` is given, only archive records whose canonical identifier lies in
that set are proved; the facet and vertex streams are still consumed in archive
order so that their indices stay aligned.  This is how the dimension-eight
rerun restricts itself to the cases without a quick structural proof.
"""
function prove_archive(
  path::AbstractString;
  output::AbstractString,
  certificate_directory::Union{Nothing,AbstractString}=nothing,
  limit::Union{Nothing,Int}=nothing,
  options::PortfolioOptions=discovery_options(8),
  verify_source::Bool=true,
  start_index::Int=0,
  stop_index::Union{Nothing,Int}=nothing,
  vertices_directory::Union{Nothing,AbstractString}=nothing,
  identifiers::Union{Nothing,AbstractSet{String}}=nothing,
  compress_certificates::Bool=false,
)
  validate_discovery_options(8, options)
  completed = Set{String}()
  if isfile(output)
    for line in eachline(output)
      isempty(strip(line)) && continue
      try
        push!(completed, String(JSON3.read(line)["id"]))
      catch
        # Ignore an interrupted final line.
      end
    end
  end
  certificate_directory === nothing || mkpath(certificate_directory)
  processed = 0
  open(output, "a") do io
    effective_stop = if limit === nothing
      stop_index
    elseif stop_index === nothing
      start_index + limit
    else
      min(stop_index, start_index + limit)
    end
    vertex_stream = vertices_directory === nothing ? nothing :
      smooth_fano_8d_vertices(
        vertices_directory; start_index,
        stop_index=effective_stop === nothing ? SMOOTH_FANO_8D_COUNT : effective_stop,
      )
    vertex_iteration = vertex_stream === nothing ? nothing : iterate(vertex_stream)
    for record in smooth_fano_8d_records(
      path; verify_source, start_index, stop_index=effective_stop,
    )
      vertices = nothing
      if vertex_stream !== nothing
        vertex_iteration === nothing && error("vertex stream ended before facet stream")
        vertex_record, vertex_state = vertex_iteration
        vertex_record.index == record.index || error("facet/vertex stream identity mismatch")
        vertices = vertex_record.vertices
        vertex_iteration = iterate(vertex_stream, vertex_state)
      end
      record.identifier in completed && continue
      identifiers === nothing || record.identifier in identifiers || continue
      result = prove(
        record.facets; identifier=record.identifier,
        source_class=record.source_class, options, vertices,
        trusted_vertices=vertices_directory !== nothing,
      )
      certificate_path = nothing
      if result.certificate !== nothing && certificate_directory !== nothing
        certificate_path = joinpath(
          certificate_directory,
          record.identifier * ".proof.json" * (compress_certificates ? ".gz" : ""),
        )
        write_certificate(certificate_path, result.certificate)
      end
      JSON3.write(io, Dict(
        "id" => record.identifier, "decision" => String(result.decision),
        "source_sha256" => SMOOTH_FANO_8D_SHA256,
        "method" => result.certificate === nothing ? nothing : String(result.certificate.method),
        "seconds" => result.elapsed_seconds,
        "certificate" => certificate_path,
        "attempted_methods" => String.(result.attempted_methods),
        "diagnostics" => result.diagnostics,
      ))
      write(io, '\n'); flush(io); processed += 1
    end
  end
  return processed
end

"""Audit identity, coverage, decisions, and optionally every saved certificate."""
function audit_archive_results(
  path::AbstractString;
  start_index::Int=0,
  stop_index::Int=SMOOTH_FANO_8D_COUNT,
  verify_certificates::Bool=false,
  identifiers::Union{Nothing,AbstractSet{String}}=nothing,
)
  rows = Dict{Int,Dict{String,Any}}()
  decisions = Dict{String,Int}()
  methods = Dict{String,Int}()
  for line in eachline(path)
    isempty(strip(line)) && continue
    row = JSON3.read(line, Dict{String,Any})
    String(row["source_sha256"]) == SMOOTH_FANO_8D_SHA256 ||
      error("result is bound to the wrong source archive")
    identifier = String(row["id"])
    match = Base.match(r"^F\.8D\.(\d{6})$", identifier)
    match === nothing && error("noncanonical result identifier $identifier")
    index = parse(Int, match.captures[1])
    haskey(rows, index) && error("duplicate result $identifier")
    rows[index] = row
    decision = String(row["decision"])
    decision in ("proved_yes", "inconclusive") || error("invalid decision $decision")
    decisions[decision] = get(decisions, decision, 0) + 1
    method = row["method"] === nothing ? "none" : String(row["method"])
    methods[method] = get(methods, method, 0) + 1
    if verify_certificates && decision == "proved_yes"
      certificate_path = row["certificate"]
      certificate_path === nothing && error("proved result lacks a certificate path")
      certificate = read_certificate(String(certificate_path))
      report = verify_certificate(certificate)
      report.passed || error("certificate $identifier failed: $(report.message)")
    end
  end
  expected = identifiers === nothing ? collect(start_index:stop_index-1) :
    sort!([parse(Int, split(identifier, '.')[end]) for identifier in identifiers
           if start_index <= parse(Int, split(identifier, '.')[end]) < stop_index])
  actual = sort!(collect(keys(rows)))
  return Dict{String,Any}(
    "source_sha256" => SMOOTH_FANO_8D_SHA256,
    "range" => [start_index, stop_index],
    "records" => length(rows),
    "complete_exact_range" => actual == expected,
    "missing_indices" => setdiff(expected, actual),
    "unexpected_indices" => setdiff(actual, expected),
    "decisions" => decisions,
    "methods" => methods,
  )
end
