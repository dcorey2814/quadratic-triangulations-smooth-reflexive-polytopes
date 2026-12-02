# Shared setup for the scripts: activate the package project, load it, and provide the few
# helpers the command-line tools need (JSON output, archive members, ledger paths).
#
# Every script accepts QT_SKIP_INSTANTIATE=1 once the project has been instantiated, and
# QT_PROJECT to point at a different checkout of the package (the repository root holds Project.toml).

using Pkg

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const PROJECT = get(ENV, "QT_PROJECT", REPO_ROOT)
Pkg.activate(PROJECT; io=devnull)
get(ENV, "QT_SKIP_INSTANTIATE", "") == "1" || Pkg.instantiate(; io=devnull)

using Dates
using CodecZlib
using JSON3
using SHA
using Oscar
using QuadraticTriangulations
const QT = QuadraticTriangulations.HPPS

now_utc() = string(Dates.now(Dates.UTC)) * "Z"
first_line(error) = first(split(sprint(showerror, error), '\n'))

function write_json(path::AbstractString, payload)
  mkpath(dirname(abspath(path)))
  open(path, "w") do io
    JSON3.pretty(io, payload)
    println(io)
  end
  return path
end

sha256_file(path::AbstractString) = open(io -> bytes2hex(sha256(io)), path)

"""Parse `--key value` / `--flag` arguments; positional arguments are returned under `""`."""
function parse_arguments(args; flags=String[])
  options = Dict{String,Any}("" => String[])
  i = 1
  while i <= length(args)
    arg = args[i]
    if startswith(arg, "--")
      key = arg[3:end]
      if key in flags
        options[key] = true
        i += 1
      else
        i + 1 <= length(args) || error("--$key needs a value")
        existing = get(options, key, nothing)
        options[key] = existing === nothing ? args[i + 1] :
                       existing isa Vector ? vcat(existing, args[i + 1]) : [existing, args[i + 1]]
        i += 2
      end
    else
      push!(options[""], arg)
      i += 1
    end
  end
  return options
end

"""Lines of a `.jsonl`, `.jsonl.gz` or `.jsonl.zst` file."""
function jsonl_lines(path::AbstractString)
  if endswith(path, ".zst")
    return split(read(`zstd -d -c $path`, String), '\n'; keepempty=false)
  elseif endswith(path, ".gz")
    return split(String(transcode(GzipDecompressor, read(path))), '\n'; keepempty=false)
  end
  return split(read(path, String), '\n'; keepempty=false)
end

"""Check a file against `<file>.manifest.json` or `<stem>.manifest.json` beside it (SHA-256)."""
function check_manifest(path::AbstractString)
  candidates = [path * ".manifest.json",
                joinpath(dirname(path), replace(replace(basename(path), ".jsonl.gz" => ""), ".tar.zst" => "") * ".manifest.json")]
  manifest_path = findfirst(isfile, candidates)
  manifest_path === nothing && return (; checked=false, message="no manifest")
  manifest = JSON3.read(read(candidates[manifest_path], String))
  digest = sha256_file(path)
  digest == String(manifest["sha256"]) || error("SHA-256 of $path does not match its manifest")
  return (; checked=true, message="sha256 matches the manifest")
end

"""Write the certificate files embedded in an archive record to `directory` under their names."""
function materialize_record!(directory::AbstractString, record)
  for (name, payload) in pairs(record["certificate_files"])
    target = joinpath(directory, String(name))
    text = payload isa AbstractString ? String(payload) : JSON3.write(payload)
    if endswith(String(name), ".gz")
      open(target, "w") do raw
        stream = GzipCompressorStream(raw)
        try
          write(stream, text)
        finally
          close(stream)
        end
      end
    else
      write(target, text)
    end
  end
  return joinpath(directory, String(record["certificate_root"]))
end

"""Extract one member (or all) of a `.tar.zst` archive into `directory`."""
function extract_tar_zst(archive::AbstractString, directory::AbstractString; member::Union{Nothing,AbstractString}=nothing)
  mkpath(directory)
  isfile(archive) || error("archive not found: $archive")
  # zstd ignores a symbolic link given by name; reading the file on its standard input avoids that
  untar = member === nothing ? `tar -x -C $directory` : `tar -x -C $directory $member`
  run(pipeline(pipeline(`zstd -d -c`; stdin=realpath(archive)), untar))
  return directory
end

# A data root for --reproduce (a directory written by --ledger runs): one directory, data/dimN/{certificates/, ledger.tsv.gz, ids.txt.gz,
# quick/, projection/, ...} for every dimension.  Chosen by --data, else $QT_DATA, else data/ in
# the repository.  Every `certificate` value of a ledger is a path under it (a loose file, or
# `<container>#<member>` for a member of a .tar.zst or .jsonl.gz container).
data_root(options=Dict{String,Any}()) =
  abspath(get(options, "data", get(ENV, "QT_DATA", joinpath(REPO_ROOT, "data"))))
ledger_path(d::Int; data=data_root()) = joinpath(data, "dim$(d)", "ledger.tsv.gz")
ids_path(d::Int; data=data_root()) = joinpath(data, "dim$(d)", "ids.txt.gz")

"""Identifier list (`.txt` or `.txt.gz`), ignoring blanks and comments."""
function read_identifier_list(path::AbstractString)
  text = endswith(path, ".gz") ? String(transcode(GzipDecompressor, read(path))) : read(path, String)
  ids = String[]
  for raw in split(text, '\n')
    line = strip(raw)
    (isempty(line) || startswith(line, "#")) && continue
    push!(ids, String(line))
  end
  return ids
end
