module TestPortfolio
using QuadraticTriangulations
using Test
using Oscar
using LinearAlgebra
using QuadraticTriangulations

const QTP = QuadraticTriangulations

function cube_facets(d)
  rows = Vector{Vector{Int}}()
  for coordinate in 1:d
    normal = zeros(Int, d); normal[coordinate] = 1
    push!(rows, [1; normal], [1; -normal])
  end
  rows
end

@testset "QuadraticTriangulations" begin
  @testset "staged dimension assumptions" begin
    options = discovery_options(
      4; methods=[:interval_product], fallback=false,
    )
    @test options.known_smooth_reflexive_dimension == 3
    @test_throws ArgumentError discovery_options(
      4; known_smooth_reflexive_dimension=4,
    )
    @test_throws ArgumentError prove_dimension_case(
      cube_facets(4), 4;
      options=PortfolioOptions(known_smooth_reflexive_dimension=4),
    )

    result = prove_dimension_case(
      cube_facets(4), 4; identifier="staged-cube", options,
    )
    @test result.decision == :proved_yes
    @test result.certificate.method == :interval_product
    base = only(result.certificate.children)
    @test base.method == :known_smooth_reflexive_base
    @test QTP.dimension(base.source) == 3
    @test QTP.certificate_respects_cutoff(result.certificate, 3)
  end

  @testset "dimension-eight catalog exception" begin
    exception_rows = [
      [1, -1, 0, -1, 0, 0, 1, 1, 1],
      [1, -1, 0, 0, 0, 0, 0, 0, 0],
      [1, 0, -1, -1, 1, -1, 1, 1, 0],
      [1, 0, -1, 0, 0, 0, 0, 0, 0],
      [1, 0, 0, -1, 0, 0, 0, 0, 0],
      [1, 0, 0, 0, -1, 0, 0, 0, 0],
      [1, 0, 0, 0, 0, -1, 0, 0, 0],
      [1, 0, 0, 0, 0, 0, -1, 0, 0],
      [1, 0, 0, 0, 0, 0, 0, -1, 0],
      [1, 0, 0, 0, 0, 0, 0, 0, -1],
      [1, 0, 0, 0, 0, 1, 0, 0, 1],
      [1, 0, 0, 0, 1, 0, 0, 1, 0],
      [1, 0, 1, 1, -1, 1, 0, -1, 0],
      [1, 1, 0, 1, 0, 0, 0, 0, 0],
      [1, 1, 1, 1, 0, 0, -1, -1, -1],
    ]
    exception = facet_system(exception_rows)
    signature = QTP.maximal_minor_signature(exception)
    triple_profile = QTP.dependent_triple_profile_mod(exception)
    @test QTP.dependent_triple_count_mod(exception) == 5
    @test triple_profile.count == 5
    @test triple_profile.degrees == fill(1, 15)
    @test signature == QTP.DIM8_SMOOTH_REFLEXIVE_EXCEPTION_MINOR_SIGNATURE
    # The identification of T((5,5,5),(3,3,3,3,3)) still works ...
    @test QTP.excluded_smooth_reflexive_base(exception)
    # ... but since 2026-09-26 the dimension-eight catalog is complete, so the polytope is an
    # ordinary known base at cutoff 8 (and, as any 8-polytope, not at cutoff 7).
    accepted = QTP.known_base_terminal("renamed-child", exception, :smooth_reflexive, 8)
    @test accepted !== nothing && accepted.method == :known_smooth_reflexive_base
    @test QTP.known_base_terminal("renamed-child", exception, :smooth_reflexive, 7) === nothing
    legacy = QTP.PortfolioCertificate(
      "legacy-exception-proof",
      :known_smooth_reflexive_base,
      exception,
      :smooth_reflexive,
      Dict{String,Any}("maximum_dimension" => 8),
      QTP.PortfolioCertificate[],
      nothing,
    )
    @test verify_certificate(legacy).passed
    @test !QTP.certificate_respects_cutoff(legacy, 7)

    # The guard must survive a nontrivial unimodular coordinate change.
    U = Matrix{Int}(I, 8, 8)
    U[1, 2] = 1
    transformed_rows = [
      [1; vec(transpose(row) * U)] for row in eachrow(exception.normals)
    ]
    transformed = facet_system(transformed_rows)
    @test QTP.maximal_minor_signature(transformed) == signature
    @test QTP.dependent_triple_count_mod(transformed) == 5
    @test QTP.dependent_triple_profile_mod(transformed).degrees == fill(1, 15)
    permutation = [15, 2, 9, 4, 12, 6, 7, 1, 10, 3, 11, 5, 13, 14, 8]
    permuted_transformed = transformed.normals[permutation, :]
    @test QTP.unimodular_row_configuration_equivalent(
      exception.normals,
      permuted_transformed,
    )
    @test QTP.excluded_smooth_reflexive_base(FacetSystem(
      fill(QTP.QQBig(1), 15),
      permuted_transformed,
    ))
    # Since 2026-09-26 the dimension-eight catalog is complete: T((5,5,5),(3,3,3,3,3)) is an
    # ordinary known base (its direct certificate is transportation/t35/runs/F.8D.196523.direct.json.gz).
    accepted = QTP.known_base_terminal(
      "transformed-child", transformed, :smooth_reflexive, 8,
    )
    @test accepted !== nothing && accepted.method == :known_smooth_reflexive_base
    @test QTP.known_base_terminal(
      "transformed-child", transformed, :smooth_reflexive, 7,
    ) === nothing
    identification = QTP.unimodular_row_configuration_map(exception.normals, permuted_transformed)
    @test identification !== nothing
    @test exception.normals * identification.transform == permuted_transformed[identification.mapping, :]
  end

  @testset "type A direct theorem" begin
    system = facet_system(cube_facets(3))
    result = prove(system; options=PortfolioOptions(
      exhaustive_type_a=false, known_smooth_reflexive_dimension=0,
    ))
    @test result.decision == :proved_yes
    @test result.certificate.method == :type_a
    @test verify_certificate(result.certificate).passed
  end

  @testset "interval product" begin
    options = PortfolioOptions(
      methods=[:interval_product], known_smooth_reflexive_dimension=0,
    )
    result = prove(
      cube_facets(3); source_class=:smooth_reflexive, options,
    )
    @test result.certificate.method == :interval_product
    @test only(result.certificate.children).method == :quadratic_polygon
    @test verify_certificate(result.certificate).passed
  end

  @testset "Cartesian product" begin
    # A square times the reflexive triangle, with disconnected supports.
    rows = [
      [1, -1, 0, 0, 0], [1, 1, 0, 0, 0],
      [1, 0, -1, 0, 0], [1, 0, 1, 0, 0],
      [1, 0, 0, -1, 0], [1, 0, 0, 0, -1], [1, 0, 0, 1, 1],
    ]
    options = PortfolioOptions(
      methods=[:cartesian_product], known_smooth_reflexive_dimension=0,
    )
    result = prove(rows; source_class=:smooth_reflexive, options)
    @test result.certificate.method == :cartesian_product
    @test length(result.certificate.children) == 3
    @test verify_certificate(result.certificate).passed
  end

  @testset "unit chimney to polygon" begin
    options = PortfolioOptions(
      methods=[:unit_chimney], known_smooth_reflexive_dimension=0,
    )
    result = prove(cube_facets(3); options)
    @test result.certificate.method == :unit_chimney
    @test only(result.certificate.children).method == :quadratic_polygon
    @test verify_certificate(result.certificate).passed
  end

  @testset "noncoordinate unit chimney" begin
    basis = [1 1 1; 1 2 1; 1 1 2]
    rows = [[1; collect(sign .* basis[i, :])]
            for i in 1:3 for sign in (-1, 1)]
    options = PortfolioOptions(
      methods=[:unit_chimney_direction],
      known_smooth_reflexive_dimension=0,
    )
    result = prove(rows; options)
    @test result.certificate.method == :unit_chimney_direction
    @test verify_certificate(result.certificate).passed
  end

  @testset "simplex fiber" begin
    rows = [
      [1, 1, 0, 0], [1, -1, 0, 0],
      [1, 0, -1, 0], [1, 0, 0, -1], [1, 0, 1, 1],
    ]
    system = facet_system(rows)
    reductions = QTP.recognize_simplex_fibers(system)
    @test !isempty(reductions)
    options = PortfolioOptions(
      methods=[:simplex_fiber], known_smooth_reflexive_dimension=0,
    )
    result = prove(system; options)
    @test result.certificate.method == :simplex_fiber
    @test only(result.certificate.children).method == :integral_interval
    @test verify_certificate(result.certificate).passed
  end

  @testset "unchanged HPPS/SAT fallback" begin
    options = PortfolioOptions(
      methods=Symbol[], known_smooth_reflexive_dimension=0,
      fallback_options=(; terminal_dimension=3),
    )
    result = prove(cube_facets(3); identifier="fallback-cube", options)
    @test result.certificate.method == :hpps_dlfmr_fallback
    @test result.certificate.hpps.terminal.discovery_method != :unspecified
    @test haskey(result.certificate.witness, "run_statistics")
    @test verify_certificate(result.certificate).passed
  end

  @testset "JSON replay and tamper rejection" begin
    result = prove(facet_system(cube_facets(2));
                   options=PortfolioOptions(exhaustive_type_a=false))
    path = tempname() * ".json.gz"
    write_certificate(path, result.certificate)
    saved = read_certificate(path)
    @test verify_certificate(saved).passed
    @test read(path)[1:2] == UInt8[0x1f, 0x8b]
    bad_witness = copy(saved.witness)
    bad_witness["map"] = [[2, 0], [0, 1]]
    bad = PortfolioCertificate(
      saved.identifier, saved.method, saved.source, saved.source_class,
      bad_witness, saved.children, saved.hpps,
    )
    @test !verify_certificate(bad).passed
  end
end

end # module TestPortfolio
