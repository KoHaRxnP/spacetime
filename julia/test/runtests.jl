using Test
using LinearAlgebra
include("../src/SpacetimeDiscovery.jl")
using .SpacetimeDiscovery

@testset "Minkowski metric" begin
    g = minkowski_metric()
    @test size(g) == (4, 4)
    @test g == Matrix(Diagonal([-1.0, 1.0, 1.0, 1.0]))
    @test isapprox(det(g), -1.0)
end

@testset "Alcubierre shape function" begin
    @test isapprox(alcubierre_shape(0.0; radius=2.0, wall=1.5), 1.0)
    @test alcubierre_shape(20.0; radius=2.0, wall=1.5) < 1e-10
    @test_throws ArgumentError alcubierre_shape(-1.0; radius=2.0, wall=1.5)
    @test_throws ArgumentError alcubierre_shape(0.0; radius=0.0, wall=1.5)
end

@testset "Alcubierre metric components" begin
    params = (; velocity=0.5, radius=2.0, wall=1.5)
    g_center = alcubierre_metric(0.0, 0.0, 0.0, 0.0; params...)
    @test size(g_center) == (4, 4)
    @test g_center ≈ transpose(g_center)
    @test g_center[1, 2] ≈ -0.5
    @test g_center[3, 3] == 1.0
    @test g_center[4, 4] == 1.0

    g_far = alcubierre_metric(0.0, 100.0, 0.0, 0.0; params...)
    @test g_far ≈ minkowski_metric()
end
