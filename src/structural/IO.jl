system_dict(system::FacetSystem) = Dict(
  "constants" => string.(system.constants),
  "normals" => [collect(row) for row in eachrow(system.normals)],
  "sha256" => system_digest(system),
)

function certificate_dict(certificate::PortfolioCertificate; hpps_file=nothing)
  data = Dict{String,Any}(
    "schema_version" => 1,
    "decision" => "PROVED_YES",
    "identifier" => certificate.identifier,
    "method" => String(certificate.method),
    "source_class" => String(certificate.source_class),
    "source" => system_dict(certificate.source),
    "witness" => certificate.witness,
    "children" => [certificate_dict(child) for child in certificate.children],
    "upstairs_triangulation_materialized" => false,
  )
  hpps_file === nothing || (data["hpps_certificate"] = hpps_file)
  return data
end

function portfolio_write_json(write_payload, path)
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

function portfolio_read_json(path)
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

function native_certificate_path(path)
  compressed = endswith(lowercase(path), ".gz")
  stem = compressed ? path[1:end-3] : path
  return stem * ".hpps.json" * (compressed ? ".gz" : "")
end

"""Write a compact proof tree and, for a fallback, its native HPPS certificate.

A path ending in `.gz` produces gzip-compressed portfolio and HPPS files.
"""
function write_certificate(path::AbstractString, certificate::PortfolioCertificate)
  hpps_name = nothing
  if certificate.hpps !== nothing
    hpps_path = native_certificate_path(path)
    QT.write_certificate(hpps_path, certificate.hpps)
    hpps_name = basename(hpps_path)
  end
  portfolio_write_json(path) do io
    JSON3.pretty(io, certificate_dict(certificate; hpps_file=hpps_name))
    write(io, '\n')
  end
  return path
end

function parse_rational(text)
  value = String(text)
  separator = occursin("//", value) ? "//" : "/"
  parts = split(value, separator; limit=2)
  length(parts) == 1 && return QQBig(parse(BigInt, only(parts)))
  return QQBig(parse(BigInt, parts[1]), parse(BigInt, parts[2]))
end

function parse_system(data)
  normals = parse_int_matrix(data["normals"])
  system = canonical_system(parse_rational.(data["constants"]), normals)
  system_digest(system) == String(data["sha256"]) || error("facet-system digest mismatch")
  return system
end

function plain_dict(data)
  data isa AbstractDict || return data isa AbstractVector ? plain_dict.(data) : data
  Dict{String,Any}(String(key) => plain_dict(value) for (key, value) in pairs(data))
end

function parse_certificate(data, directory; root::Bool=false)
  Int(data["schema_version"]) == 1 || error("unsupported portfolio schema")
  String(data["decision"]) == "PROVED_YES" || error("not a positive certificate")
  children = [parse_certificate(child, directory) for child in data["children"]]
  hpps = nothing
  if root && haskey(data, "hpps_certificate")
    hpps = QT.read_certificate(joinpath(directory, String(data["hpps_certificate"])))
  end
  return PortfolioCertificate(
    String(data["identifier"]), Symbol(data["method"]), parse_system(data["source"]),
    Symbol(data["source_class"]), plain_dict(data["witness"]), children, hpps,
  )
end

"""Read a certificate written by `write_certificate`."""
function read_certificate(path::AbstractString)
  data = JSON3.read(portfolio_read_json(path))
  return parse_certificate(data, dirname(abspath(path)); root=true)
end
