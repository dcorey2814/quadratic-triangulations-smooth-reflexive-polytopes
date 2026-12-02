using Test
using QuadraticTriangulations

@testset "QuadraticTriangulations" begin
  @testset "HPPS engine" begin
    include("hpps.jl")
  end
  @testset "portfolio" begin
    include("portfolio.jl")
  end
  @testset "direct certificates, criterion, conversion" begin
    include("direct.jl")
  end
end
