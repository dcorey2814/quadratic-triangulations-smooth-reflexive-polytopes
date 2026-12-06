#!/usr/bin/env julia
# Discover (or reproduce) quadratic triangulations with the uniform pipeline.
#
# One polytope
#   julia --project=. discovery/discover.jl --facets F.9D.f17.0160368.json --output out/
#   julia --project=. discovery/discover.jl --polydb F.7D.000057 --output out/
#   julia --project=. discovery/discover.jl --polydb ID --reproduce --data DIR --output out/
#       (replays the normalization and chain of the row of ID in DIR/dimN/ledger.tsv.gz, a ledger written by
#        --ledger; for the certificates of this repository use discovery/rerun_terminals.py instead)
#   julia --project=. discovery/discover.jl --polydb ID --hard-dir out/hard
#       (stage 4: writes qtn problem files for the lowest states when stages 1–3 fail)
#   julia --project=. discovery/discover.jl --facets ID.json --hard-dir out/hard --export-hard
#       (stage 4 only: the lowest states of a case whose stages 1–3 already ran, without searching again)
#   julia --project=. discovery/discover.jl --finish out/hard/ID.state1.qtn_problem.json run/BEST_SCORE0_x.candidate.json.gz --output out/
#       (turns a qtn height vector into a verified projection certificate)
#
# A whole dimension (the regeneration runs; shard with --shard k/n for an array job)
#   julia --project=. discovery/discover.jl --dimension 7 --output runs/dim7 [--shard k/n]
#   julia --project=. discovery/discover.jl --dimension 8 --archive smooth_fano_8d.gz --output runs/dim8 --shard k/n
#       (dimension 8 streams Paffenholz's archive; dimensions ≤ 7 and 9 stream polyDB)
#
# Options
#   --dimension d     the dimension the case belongs to (catalog cited only below d); inferred from the input otherwise
#   --stages 1|2|3|4  structural / + projection search / + metric seeds on the lowest states / + hard export
#                     (one polytope: default 4 when --hard-dir is given, else 3; a whole dimension: default 2)
#   --caps main3|main4|escalation
#                     a whole dimension runs one pass of the projection search: the 2026 dimension-8 run's
#                     caps (default; dimension-3 terminals), the dimension-9 search lane's, or the escalation
#                     caps — the cases a pass leaves open are rerun one by one (--polydb ID runs all passes)
#   --quick           same as --stages 1
#   --deadline S      wall-clock budget in seconds for one case
#   --ledger          append ledger rows to <output>/ledger.tsv
#   --threads         (set JULIA_NUM_THREADS instead; the criterion checker is multithreaded)
#
# Facet files: JSON {"id": ..., "facets": [[b, a1, ..., ad], ...]} (b + a·x ≥ 0); discovery/facets.py writes them
# from the certificates.

include(joinpath(@__DIR__, "common.jl"))

const options = parse_arguments(ARGS; flags=["reproduce", "quick", "ledger", "export-hard", "help"])
if get(options, "help", false) || length(options) == 1
  println(read(@__FILE__, String)[1:findfirst("include(", read(@__FILE__, String))[1] - 1])
  exit(0)
end

const OUTPUT = abspath(get(options, "output", joinpath(REPO_ROOT, "runs", "discover")))
mkpath(OUTPUT)
const DEADLINE = haskey(options, "deadline") ? time() + parse(Float64, options["deadline"]) : nothing

function facets_from_file(path)
  data = JSON3.read(read(path, String))
  return (; identifier=String(get(data, "id", basename(path))), facets=[Int.(collect(row)) for row in data["facets"]])
end

function facets_from_polydb(identifier)
  P = QT.polydb_polytope(identifier)
  return (; identifier, facets=QT.facet_rows(P))
end

function certificate_path(identifier)
  return joinpath(OUTPUT, identifier * ".proof.json.gz")
end

function record_result!(identifier, outcome)
  if outcome.status == :proved
    path = certificate_path(identifier)
    write_certificate(path, outcome.certificate)
    check = QuadraticTriangulations.verify(path)     # qualified: Oscar exports a `verify` of its own since 1.9
    check.passed || error("the written certificate does not replay: $(check.message)")
    println("PROVED  $identifier  $(outcome.kind)  -> $path")
    if get(options, "ledger", false)
      row = ledger_row(outcome.certificate, relpath(path, REPO_ROOT); sha256_hex=sha256_file(path))
      ledger_file = joinpath(OUTPUT, "ledger.tsv")
      isfile(ledger_file) || write(ledger_file, join(LEDGER_COLUMNS_LOCAL, '\t') * "\n")
      open(ledger_file, "a") do io
        println(io, join((row[c] for c in LEDGER_COLUMNS_LOCAL), '\t'))
      end
    end
  elseif outcome.status == :needs_qtn
    println("NEEDS_QTN  $identifier  problems: ", join(outcome.problems, ", "))
    println("  run src/height_search on a problem file (see docs/DISCOVERY.md §4), then")
    println("  discovery/discover.jl --finish <problem> <candidate.json.gz> --output $OUTPUT")
  else
    println("INCONCLUSIVE  $identifier  (not a nonexistence claim)")
    outcome.result === nothing || foreach(line -> println("  ", line), outcome.result.diagnostics)
  end
  return outcome.status
end
const LEDGER_COLUMNS_LOCAL = QuadraticTriangulations.LEDGER_COLUMNS

# ---------------------------------------------------------------------------
if haskey(options, "finish")
  problem = options["finish"]
  isempty(options[""]) && error("--finish needs the problem file and the qtn candidate file")
  certificate = finish_qtn(problem, options[""][1])
  status = record_result!(certificate.identifier, (; status=:proved, kind=:projection, certificate, result=nothing, problems=String[]))
  exit(0)
end

if haskey(options, "facets") || haskey(options, "polydb")
  input = haskey(options, "facets") ? facets_from_file(options["facets"]) : facets_from_polydb(options["polydb"])
  d = haskey(options, "dimension") ? parse(Int, options["dimension"]) : length(first(input.facets)) - 1
  stages = get(options, "quick", false) ? 1 : parse(Int, get(options, "stages", haskey(options, "hard-dir") ? "4" : "3"))
  outcome = if get(options, "reproduce", false)
    ledger = read_ledger(ledger_path(d))
    index = findfirst(row -> row["id"] == input.identifier, ledger)
    index === nothing && error("$(input.identifier) is not in the dimension-$d ledger")
    reproduce(input.facets, ledger[index]; identifier=input.identifier, deadline_epoch=DEADLINE)
  else
    discover(input.facets; identifier=input.identifier, dimension=d, stages,
             hard_directory=get(options, "hard-dir", nothing), deadline_epoch=DEADLINE,
             export_only=get(options, "export-hard", false))
  end
  status = record_result!(input.identifier, outcome)
  exit(status == :proved ? 0 : 2)
end

# ---------------------------------------------------------------------------
# a whole dimension
# ---------------------------------------------------------------------------
haskey(options, "dimension") || error("nothing to do; --help lists the forms")
const DIMENSION = parse(Int, options["dimension"])
const STAGES = get(options, "quick", false) ? 1 : parse(Int, get(options, "stages", "2"))
shard_k, shard_n = haskey(options, "shard") ? parse.(Int, split(options["shard"], '/')) : (1, 1)
label = shard_n == 1 ? "all" : "shard-$(lpad(shard_k, 4, '0'))-of-$shard_n"
journal = joinpath(OUTPUT, "journal-$(label).jsonl")
certificates = joinpath(OUTPUT, "certificates-$(label)")
const CAPS = Dict("main3" => QuadraticTriangulations.MAIN_LANE_3, "main4" => QuadraticTriangulations.MAIN_LANE_4,
                  "escalation" => QuadraticTriangulations.DEFAULT_PROJECTION_OPTIONS)
caps_name = get(options, "caps", "main3")
haskey(CAPS, caps_name) || error("--caps must be main3, main4 or escalation")
fallback = STAGES >= 2 ? (; CAPS[caps_name]..., deadline_epoch=DEADLINE) : (;)
run_options = discovery_options(DIMENSION; fallback=STAGES >= 2, fallback_options=fallback,
                                deadline_epoch=DEADLINE)

if DIMENSION == 8 && haskey(options, "archive")
  total = QuadraticTriangulations.SMOOTH_FANO_8D_COUNT
  per = cld(total, shard_n)
  start_index = (shard_k - 1) * per
  stop_index = min(total, shard_k * per)
  println("dimension 8, archive records $start_index:$(stop_index - 1) of $total -> $journal")
  prove_archive(options["archive"]; output=journal, certificate_directory=certificates,
                options=run_options, start_index, stop_index, compress_certificates=true)
else
  # polyDB streaming; the shard takes every n-th record by skip/limit windows of the stream
  println("dimension $DIMENSION from polyDB, $label -> $journal")
  summary = discover_smooth_reflexive_dimension(
    DIMENSION; output=journal, certificate_directory=certificates, options=run_options,
    compress_certificates=true,
    identifiers=shard_n == 1 ? nothing : begin
      all_ids = read_identifier_list(ids_path(DIMENSION))
      all_ids[shard_k:shard_n:end]
    end,
  )
  println(summary)
end
println("DISCOVER_DONE $label")
