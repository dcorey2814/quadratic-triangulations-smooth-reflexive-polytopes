module TestHPPS
import QuadraticTriangulations
using Test
using Oscar
using QuadraticTriangulations.HPPS

const QT = QuadraticTriangulations.HPPS

@testset "QuadraticTriangulations" begin
  @testset "direct Oscar terminal" begin
    P = cube(2, 0, 1)
    result = prove(P; identifier="square")
    @test result.decision == :proved_yes
    @test isempty(result.certificate.steps)
    @test verify_certificate(P, result.certificate).passed
    points = QT.sorted_lattice_points(P)
    @test !isempty(QT.polymake_regular_triangulation(points))
  end

  @testset "all HPPS-admissible directions" begin
    P = cube(3, 0, 1)
    state = QT.ProjectionState(P, QT.IntRow[])
    directions = admissible_projection_directions(state)
    @test !isempty(directions)
    @test all(direction -> begin
      map = direction_normalization_map(direction)
      abs(Int(det(matrix(ZZ, map)))) == 1 &&
        map * direction == [1, 0, 0]
    end, directions)
    result = prove(
      P; smooth_normalizations=false, all_direction_normalizations=true,
    )
    @test result.decision == :proved_yes
    @test verify_certificate(P, result.certificate).passed

    direction_only = prove(
      P; terminal_dimension=1, smooth_normalizations=false,
      all_direction_normalizations=true,
      normalization_directions=[[1, 1, 0]], coordinate_search=false,
    )
    @test direction_only.decision == :proved_yes
    @test direction_only.certificate.normalization_kind == :admissible_direction
    @test verify_certificate(P, direction_only.certificate).passed

    recursive = prove(
      cube(3, 0, 1); terminal_dimension=1, smooth_normalizations=false,
      recursive_direction_search=true, coordinate_search=false,
      max_search_nodes=1_000,
    )
    @test recursive.decision == :proved_yes
    @test recursive.certificate.normalization_kind == :admissible_direction_chain
    @test length(recursive.certificate.steps) == 2
    @test verify_certificate(cube(3, 0, 1), recursive.certificate).passed
  end

  @testset "nonvertex facet-matroid normalizations" begin
    # The smooth reflexive del Pezzo hexagon has determinant-one normal bases
    # whose two facets do not meet.  These are the rank-two cographic analogue
    # of the cotree bases used by the dimension-eight quiver cases.
    P = QT.lattice_polytope([
      [1, 1, 0], [1, 0, 1], [1, -1, 1],
      [1, -1, 0], [1, 0, -1], [1, 1, -1],
    ])
    audit = facet_matroid_normalization_candidates(
      P; max_candidates=nothing, max_basis_combinations=nothing,
    )
    @test !audit.combination_cap_reached
    @test audit.tested_combinations == binomial(6, 2)
    @test audit.eligible_candidate_count == length(audit.candidates)
    @test !isempty(audit.candidates)
    facets = QT.facet_rows(P)
    vertices = QT.integer_vertices(P)
    @test all(candidate -> !any(vertex -> all(
      iszero(QT.row_value(facets[index], vertex))
      for index in candidate.facet_basis_indices
    ), vertices), audit.candidates)
    @test all(candidate -> begin
      abs(Int(det(matrix(ZZ, candidate.map)))) == 1 &&
      QT.valid_projection_coordinates(candidate.state) ==
          collect(1:candidate.admissible_coordinates)
    end, audit.candidates)

    result = prove(
      P; identifier="del-pezzo-hexagon-matroid", terminal_dimension=1,
      smooth_normalizations=false, facet_matroid_normalizations=true,
      coordinate_search=false, max_facet_matroid_bases=nothing,
      max_facet_basis_combinations=nothing,
    )
    @test result.decision == :proved_yes
    @test result.certificate.normalization_kind == :facet_matroid
    @test verify_certificate(P, result.certificate).passed

    rationed = prove(
      P; terminal_dimension=1, max_search_nodes=length(audit.candidates),
      smooth_normalizations=false, facet_matroid_normalizations=true,
      coordinate_search=false, max_facet_matroid_bases=nothing,
      max_facet_basis_combinations=nothing,
    )
    @test rationed.decision == :inconclusive
    @test rationed.statistics.search_states == length(audit.candidates)
    @test any(
      message -> contains(message, "nonvertex facet-basis"),
      rationed.diagnostics,
    )
  end

  @testset "polyDB dual representation" begin
    record = Dict(
      "VERTICES" => [
        ["1", "0", "0"], ["1", "1", "0"],
        ["1", "0", "1"], ["1", "1", "1"],
      ],
      "FACETS" => [
        ["0", "1/2", "0"], ["1/2", "-1/2", "0"],
        ["0", "0", "1"], ["1", "0", "-1"],
      ],
    )
    P = polydb_polytope(record)
    @test dim(P) == 2
    @test normalized_volume(P) == 2
    @test length(QT.integer_vertices(P)) == 4
  end

  @testset "De Loera--Ferroni--Morales--Rambau carrier SAT" begin
    state = QT.ProjectionState(cube(2, 0, 1), QT.IntRow[])
    outcome = QT.carrier_sat_triangulation(state; timeout_seconds=10)
    @test outcome.statistics.status == :proved
    @test outcome.statistics.choice_fibers > 0
    @test outcome.statistics.variables > 0
    @test outcome.statistics.clauses > 0
    @test outcome.statistics.propagations > 0
    @test outcome.certificate !== nothing
    @test QT.audit_terminal(
      state,
      outcome.certificate.points,
      outcome.certificate.maximal_simplices,
      outcome.certificate.heights,
    ).success

    # The lightweight audit must find exactly the same repeated carriers as
    # the full audit, including on a graph that deliberately has repetitions.
    points = QT.sorted_lattice_points(state.polytope)
    carrier_data = QT.degree_two_carriers(points)
    all_cubic_sums = QT.all_degree_three_sums(points, carrier_data)
    complete_edges = [
      (i, j) for i in 1:(size(points, 1) - 1) for j in (i + 1):size(points, 1)
    ]
    seed = QT.seed_carriers(points, carrier_data, Set(), QT.IntRow[])
    full_audit = QT.cubic_audit(points, complete_edges, all_cubic_sums)
    duplicate_audit = QT.cubic_duplicate_audit(points, complete_edges)
    @test duplicate_audit.triangles == full_audit.triangles
    @test duplicate_audit.carrier_count == length(full_audit.carriers)
    @test !isempty(full_audit.duplicates)
    @test Set(keys(duplicate_audit.duplicates)) == Set(keys(full_audit.duplicates))
    @test all(
      Set(duplicate_audit.duplicates[target]) == Set(full_audit.duplicates[target])
      for target in keys(full_audit.duplicates)
    )
    @test isempty(QT.cubic_audit(points, seed, all_cubic_sums).missing)
    @test QT.quadratic_coherence(points, carrier_data, seed).feasible

    compact = QT.carrier_sat_triangulation(
      state; timeout_seconds=10,
      quadratic_generation_reference="test: the square toric ideal is generated by quadrics",
    )
    @test compact.statistics.status == :proved
    @test compact.certificate isa QuadraticGroebnerCertificate
    @test verify_quadratic_groebner_data(state, compact.certificate).passed

    eager = withenv("QTRI_SAT_SOLVER" => "picosat_incremental") do
      QT.carrier_sat_triangulation(
        state; timeout_seconds=10, neighborhood=:global, eager_cubic=true,
      )
    end
    @test eager.statistics.status == :proved
    @test eager.statistics.rounds == 1
    @test eager.certificate !== nothing
    @test QT.audit_terminal(
      state,
      eager.certificate.points,
      eager.certificate.maximal_simplices,
      eager.certificate.heights,
    ).success
    point_count = size(QT.sorted_lattice_points(state.polytope), 1)
    identity_features = zeros(Int, point_count, point_count)
    for index in 1:point_count
      identity_features[index, index] = 1
    end
    feature_constrained = withenv("QTRI_SAT_SOLVER" => "picosat_incremental") do
      QT.carrier_sat_triangulation(
        state; timeout_seconds=10, neighborhood=:global, eager_cubic=true,
        height_features=identity_features,
        height_seed_coefficients=collect(1:point_count),
      )
    end
    @test feature_constrained.statistics.status == :proved
    @test feature_constrained.certificate !== nothing

    mip = QT.carrier_mip_triangulation(
      state; height_features=identity_features, timeout_seconds=10,
    )
    @test mip.status == :proved
    @test mip.certificate !== nothing
    @test QT.audit_terminal(
      state,
      mip.certificate.points,
      mip.certificate.maximal_simplices,
      mip.certificate.heights,
    ).success

    @test_throws DimensionMismatch QT.carrier_sat_triangulation(
      state; height_features=zeros(Int, point_count, 2),
      height_seed_coefficients=[1],
    )
    @test_throws ArgumentError QT.carrier_sat_triangulation(
      state; height_seed_coefficients=[1],
    )

    # Joint carrier encodings share a PicoSAT instance.  Auxiliary variables
    # allocated by an older encoding must skip variables introduced later by
    # another encoding.
    allocator_solver = QT.IncrementalPicoSAT()
    empty_data = QT.DegreeTwoCarriers(
      Dict{QT.CarrierSum,Vector{QT.CarrierPair}}(),
      Vector{Vector{QT.CarrierPair}}(),
      Dict{QT.CarrierPair,Int}(), Dict{QT.CarrierPair,Int}(),
      QT.CarrierPair[],
    )
    allocator_encoding = QT.CarrierEncoding(
      allocator_solver, zeros(Int, 0, 0), empty_data, 3,
      Dict{QT.CarrierPair,Int}(), Set{QT.CarrierPair}(),
      QT.CarrierPair[], Set{Int}(),
      Set{QT.CarrierPair}(), Set{QT.CarrierSum}(),
      Set{Tuple{Vararg{Int}}}(),
    )
    allocator_solver.variables = 10
    @test QT.new_variable!(allocator_encoding) == 11
    @test QT.new_variable!(allocator_encoding) == 12
    allocator_solver.variables = 25
    @test QT.new_variable!(allocator_encoding) == 26
  end

  @testset "explicit carrier seed heights" begin
    state = QT.ProjectionState(cube(2), QT.IntRow[])
    points = QT.sorted_lattice_points(state.polytope)
    data = QT.degree_two_carriers(points)
    heights = [sum(coordinate^2 for coordinate in point) for point in eachrow(points)]
    seed = QT.seed_carriers(
      points, data, Set{QT.CarrierPair}(), QT.IntRow[]; seed_heights=heights,
    )
    @test seed !== nothing
    @test_throws DimensionMismatch QT.seed_carriers(
      points, data, Set{QT.CarrierPair}(), QT.IntRow[]; seed_heights=[0],
    )
  end

  @testset "explicit carrier seed edges" begin
    points = QT.sorted_lattice_points(cube(2))
    data = QT.degree_two_carriers(points)
    heights = [sum(x^2 for x in point) for point in eachrow(points)]
    expected = QT.seed_carriers(
      points, data, Set{QT.CarrierPair}(), QT.IntRow[]; seed_heights=heights,
    )
    actual = QT.seed_carriers(
      points, data, Set{QT.CarrierPair}(), QT.IntRow[]; seed_edges=expected,
    )
    @test actual == expected
    @test_throws ArgumentError QT.seed_carriers(
      points, data, Set{QT.CarrierPair}(), QT.IntRow[]; seed_edges=expected[2:end],
    )
  end

  @testset "arbitrary precision Farkas vectors" begin
    huge = big(typemax(Int)) + 1
    vector = QT.integer_vector([QT.QQ(1, huge), QT.QQ(1, huge - 1)])
    @test eltype(vector) == BigInt
    @test gcd(vector...) == 1
  end

  @testset "cubic carriers are not a terminal certificate" begin
    # This six-dimensional circuit has the sole affine relation
    # a_0+a_1+a_2+a_3 = a_4+a_5+a_6+a_7.  Its toric ideal is generated in
    # degree four, so level-two coherence and cubic uniqueness alone cannot
    # certify a quadratic triangulation.
    points = [
      0 0 0 0 0 0
      1 0 0 0 0 0
      0 1 0 0 0 0
      0 0 1 0 0 0
      0 0 0 1 0 0
      0 0 0 0 1 0
      0 0 0 0 0 1
      1 1 1 -1 -1 -1
    ]
    @test vec(sum(points[1:4, :]; dims=1)) ==
          vec(sum(points[5:8, :]; dims=1))

    data = QT.degree_two_carriers(points)
    edges = only.(data.choices)
    @test length(edges) == 28
    @test QT.quadratic_coherence(points, data, edges).feasible
    @test isempty(QT.cubic_duplicate_audit(points, edges).duplicates)

    # The geometric stage must remain: the complete graph is an oversized
    # clique and therefore is not the graph of a six-dimensional triangulation.
    complex = QT.candidate_clique_complex(points, edges, 4)
    @test !complex.valid
    @test complex.reason == :oversized
  end

  @testset "iterated HPPS certificate and JSON replay" begin
    P = cube(4, 0, 1)
    result = prove(P; identifier="cube-4", max_search_nodes=100)
    @test result.decision == :proved_yes
    certificate = result.certificate
    @test length(certificate.steps) == 1
    @test certificate.projection * certificate.right_inverse == QT.identity_matrix(3)
    @test size(certificate.terminal.points, 2) == 3
    @test verify_certificate(P, certificate).passed

    path = tempname() * ".json"
    write_certificate(path, certificate)
    @test verify_certificate(P, read_certificate(path)).passed

    bad_terminal = TerminalCertificate(
      certificate.terminal.points,
      certificate.terminal.maximal_simplices[1:end-1],
      certificate.terminal.heights,
      certificate.terminal.walls,
      certificate.terminal.normalized_volume,
    )
    tampered = HPPSCertificate(
      certificate.identifier, certificate.normalization_kind,
      certificate.normalization, certificate.normalization_inverse,
      certificate.projection, certificate.right_inverse,
      certificate.kernel_basis, certificate.steps, bad_terminal,
    )
    @test !verify_certificate(P, tampered).passed
  end

  @testset "smooth normalization" begin
    map = [
      25 -38 90 -18
      -10 17 -40 8
      2 -2 5 -1
      -6 8 -19 4
    ]
    rows = Vector{Vector{Int}}()
    for normal in eachrow(map)
      push!(rows, vcat(0, collect(normal)))
      push!(rows, vcat(1, -collect(normal)))
    end
    P = lattice_polytope(rows)
    result = prove(P; identifier="skew-cube-4", max_search_nodes=500)
    @test result.decision == :proved_yes
    @test result.certificate.normalization_kind == :smooth_vertex
    @test verify_certificate(P, result.certificate).passed
  end

  @testset "representative seven-dimensional proof" begin
    P = lattice_polytope([
      [1, 0, -1, 0, 0, 0, 0, 0],
      [1, 0, 0, -1, 0, 0, 0, 0],
      [1, 0, -2, 1, 1, 1, 0, 0],
      [1, -1, 0, 0, 0, 0, 0, 0],
      [1, -1, -1, 0, 0, 1, 0, 1],
      [1, 0, 0, 0, 0, 0, 0, -1],
      [1, 0, 0, 0, 0, 0, -1, 0],
      [1, 1, 1, 0, 0, -1, 0, 0],
      [1, 0, 0, 0, -1, 0, 0, 0],
      [1, 0, 0, 0, 0, -1, 1, 1],
      [1, 0, 1, 0, 0, 0, 0, -1],
      [1, 0, 0, 0, 0, -1, 0, 0],
    ])
    result = prove(
      P; identifier="F.7D.005078", terminal_dimension=2,
      max_search_nodes=100,
    )
    @test result.decision == :proved_yes
    @test length(result.certificate.steps) == 5
    @test size(result.certificate.terminal.points, 2) == 2
    @test verify_certificate(P, result.certificate).passed
  end

  @testset "carried wall and arrangement integrality" begin
    # A tent over [0,2]×[0,1].  The two roof facets meet over x=1.
    P = lattice_polytope([
      [0, 0, 1, 0], [1, 0, -1, 0],
      [0, 0, 0, 1], [0, 1, 0, -1], [2, -1, 0, -1],
    ])
    state = QT.ProjectionState(P, QT.IntRow[])
    projected_h = QT.project_polytope(P, 3)
    projected_v = QT.project_polytope_vertices(P, 3)
    @test QT.integer_vertices(projected_h) == QT.integer_vertices(projected_v)
    @test QT.facet_rows(projected_h) == QT.facet_rows(projected_v)
    target, audit = QT.project_state(state, 3)
    @test audit.integral
    @test target.walls == [[1, -1, 0]]
    combination_audit = QT.arrangement_integrality_combinations(target)
    chamber_audit = QT.arrangement_integrality(target)
    @test combination_audit.integral == chamber_audit.integral
    @test combination_audit.vertices == chamber_audit.vertices
    terminal = QT.find_terminal_triangulation(target)
    @test terminal !== nothing
    @test QT.audit_terminal(
      target, terminal.points, terminal.maximal_simplices, terminal.heights,
    ).success

    square = QT.ProjectionState(cube(2, 0, 1), [[-1, 2, 0]])
    fractional = QT.arrangement_integrality(square)
    fractional_combinations = QT.arrangement_integrality_combinations(square)
    fractional_prefix = QT.fractional_arrangement_witness_prefix(square)
    @test !fractional.integral
    @test fractional.fractional_witness == QQFieldElem[1//2, 0]
    @test fractional_prefix == QQFieldElem[1//2, 0]
    @test fractional_combinations.integral == fractional.integral
    @test fractional_combinations.fractional_witness !== nothing

    large_fractional = QT.ProjectionState(
      cube(8, 0, 1),
      [vcat(-1, [coordinate == index ? 2 : 0 for coordinate in 1:8])
       for index in 1:6],
    )
    @test !QT.arrangement_integrality(
      large_fractional; max_combinations=1,
    ).integral

    cube4 = cube(4, 0, 1)
    projected_cube_h = QT.project_polytope(cube4, 2)
    projected_cube_v = QT.project_polytope_vertices(cube4, 2)
    @test QT.integer_vertices(projected_cube_h) ==
          QT.integer_vertices(projected_cube_v)
    @test QT.facet_rows(projected_cube_h) == QT.facet_rows(projected_cube_v)
  end

  @testset "caps preserve exact wall-free audits" begin
    wall_free = QT.ProjectionState(cube(4, 0, 1), QT.IntRow[])
    @test QT.arrangement_integrality(
      wall_free; max_combinations=1,
    ).integral

    walled = QT.ProjectionState(cube(2, 0, 1), [[-1, 2, 0]])
    @test_throws QT.CombinationLimitExceeded QT.arrangement_integrality(
      walled; max_combinations=1,
    )

    result = prove(
      cube(4, 0, 1);
      terminal_dimension=1,
      max_combinations=1,
      max_search_nodes=100,
      smooth_normalizations=false,
    )
    @test result.decision == :proved_yes
    @test verify_certificate(
      cube(4, 0, 1), result.certificate; max_combinations=1,
    ).passed
  end
end

end # module TestHPPS
