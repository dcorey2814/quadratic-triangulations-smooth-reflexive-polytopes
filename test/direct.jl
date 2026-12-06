module TestDirect
using Test
using Oscar
using QuadraticTriangulations
using CodecZlib, JSON3
const QT = QuadraticTriangulations.HPPS

LinearAlgebra_I(n) = [Int(i == j) for i in 1:n, j in 1:n]

# The unit square [0,1]^2 with heights x^2 + y^2 + small noise: the lower hull is the
# triangulation with the diagonal between (0,1) and (1,0).
square_facets = [[0, 1, 0], [1, -1, 0], [0, 0, 1], [1, 0, -1]]

@testset "winner graph and criterion on the unit square" begin
  points = [0 0; 0 1; 1 0; 1 1]
  heights = [0, 1, 1, 3]                      # (1,1) lifted above the diagonal plane
  winners = QT.winner_graph(points, heights)
  @test winners.ties == 0 && winners.square_failures == 0
  @test Set(minmax(u, v) for (u, v) in winners.edges) == Set([(1, 2), (1, 3), (2, 3), (2, 4), (3, 4)])
  result = QT.terminal_criterion(points, heights; expected_volume=2)
  @test result.passed
  @test result.cliques == 2
  # a height vector whose lower hull is the other diagonal still passes (different graph)
  other = QT.terminal_criterion(points, [0, 3, 3, 0]; expected_volume=2)
  @test other.passed
  # a flat height vector has ties and must fail
  flat = QT.terminal_criterion(points, [0, 0, 0, 0]; expected_volume=2)
  @test !flat.passed
  # a wrong volume fails
  @test !QT.terminal_criterion(points, heights; expected_volume=3).passed
  # a wall through the chosen diagonal is respected, a wall through the other one is not
  @test QT.terminal_criterion(points, heights; expected_volume=2, walls=[[-1, 1, 1]]).passed
  @test !QT.terminal_criterion(points, heights; expected_volume=2, walls=[[0, 1, -1]]).passed
end

@testset "direct certificate round trip" begin
  points = [0 0; 0 1; 1 0; 1 1]
  certificate = QT.DirectCertificate(
    "square", square_facets, points, [0, 1, 1, 3], [(1, 2), (1, 3), (2, 3), (2, 4), (3, 4)],
    [[1, 2, 3], [2, 3, 4]], QT.IntRow[], 2, Dict{String,Any}("route" => "test"),
  )
  @test QT.verify_direct(certificate).passed
  path = tempname() * ".json.gz"
  QT.write_direct_certificate(path, certificate)
  reread = QT.read_direct_certificate(path)
  @test reread.points == points && reread.edges == certificate.edges
  # qualified: Oscar exports a `verify` of its own since version 1.9
  @test QuadraticTriangulations.verify(path).passed
  @test certificate_kind(path) == :direct
  # tampering: a simplex that is not a maximal clique
  bad = QT.DirectCertificate("square", square_facets, points, [0, 1, 1, 3], certificate.edges,
                             [[1, 2, 3], [1, 2, 4]], QT.IntRow[], 2, Dict{String,Any}())
  @test !QT.verify_direct(bad).passed
end

@testset "three-cube: criterion agrees with the Oscar audit" begin
  cube = Oscar.cube(3)
  points = QT.sorted_lattice_points(cube)
  state = QT.ProjectionState(cube, QT.IntRow[])
  terminal = QT.find_terminal_triangulation(state; sat_fallback=false)
  @test terminal !== nothing
  result = QT.terminal_criterion(terminal.points, terminal.heights;
                                 simplices=terminal.maximal_simplices, expected_volume=terminal.normalized_volume)
  @test result.passed
  audit = QT.audit_terminal(state, terminal.points, terminal.maximal_simplices, terminal.heights)
  @test audit.success
  # height-only: the winner graph of the certified heights gives the same triangulation
  height_only = QT.terminal_criterion(terminal.points, terminal.heights; expected_volume=terminal.normalized_volume)
  @test height_only.passed && height_only.cliques == length(terminal.maximal_simplices)
end

@testset "transportation polytopes" begin
  system = transportation_system(3, 4)
  @test QuadraticTriangulations.dimension(system) == 6 && QuadraticTriangulations.nfacets(system) == 12
  table = transportation_table(3, 4, zeros(Int, 6))
  @test table == ones(Int, 12)
  @test transportation_point(3, 4, table) == zeros(Int, 6)
  # T(3,4) in transportation coordinates is unimodularly equivalent to polyDB's F.6D.2616, whose facets are
  # read from the certificate shard
  root = normpath(joinpath(@__DIR__, ".."))
  doc = open(joinpath(root, "certificates", "dim6", "exceptional", "shard-0000.jsonl.gz")) do io
    lines = readlines(GzipDecompressorStream(io))
    JSON3.read(only(filter(l -> occursin("\"F.6D.2616\"", l), lines)))
  end
  polydb_facets = [Int.(collect(row)) for row in doc["FACETS"]]
  identification = identify_facet_systems(
    [vcat(1, vec(system.normals[f, :])) for f in 1:12], polydb_facets,
  )
  @test identification !== nothing
  # the triangulation found by the height search (transportation/t34) is a direct certificate
  t34 = t34_direct_certificate(joinpath(root, "transportation", "t34", "height_search_qt.json"), polydb_facets)
  @test size(t34.points) == (415, 6) && t34.normalized_volume == 25_020
  @test QT.verify_direct(t34).passed
end

@testset "chain conversion: a coordinate chain of the four-cube" begin
  P = Oscar.cube(4)
  d = 4
  maps = [Matrix{Int}(LinearAlgebra_I(d - k + 1)) for k in 1:2]      # two plain deletions of coordinate 1
  state = QT.ProjectionState(P, QT.IntRow[])
  for map in maps
    state, audit = QT.project_state(QT.transform_projection_state(state, map), 1)
    @test audit.integral
  end
  terminal = QT.find_terminal_triangulation(state; sat_fallback=false)
  @test terminal !== nothing
  certificate = QT.chain_certificate(P, "four-cube", maps, terminal)
  @test QT.verify_certificate(P, certificate).passed
  @test QT.verify_certificate(P, certificate; terminal_check=:both).passed
  @test QT.facet_rows(source_polytope(certificate)) == QT.facet_rows(P)
end

end # module
