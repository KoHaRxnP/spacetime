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

@testset "Flat spacetime curvature" begin
    flat_metric(x) = minkowski_metric()
    x = zeros(4)

    @test all(iszero, metric_derivatives(flat_metric, x))
    @test all(iszero, christoffel_symbols(flat_metric, x))
    @test all(iszero, riemann_tensor(flat_metric, x))
    @test all(iszero, ricci_tensor(flat_metric, x))
    @test iszero(ricci_scalar(flat_metric, x))
    @test all(iszero, einstein_tensor(flat_metric, x))
end

@testset "Curvilinear coordinates on flat spacetime" begin
    # ds^2 = -dt^2 + exp(2x) dx^2 is flat, but has a nonzero
    # Christoffel symbol in these coordinates.
    metric(x) = [-1.0 0.0; 0.0 exp(2x[2])]
    point = [0.3, 0.7]
    gamma = christoffel_symbols(metric, point)

    @test isapprox(gamma[2, 2, 2], 1.0; atol=1e-10)
    @test all(isapprox.(riemann_tensor(metric, point), 0.0; atol=1e-9))
    @test all(isapprox.(ricci_tensor(metric, point), 0.0; atol=1e-9))
    @test isapprox(ricci_scalar(metric, point), 0.0; atol=1e-9)
end


@testset "Stress-energy tensor and pointwise energy conditions" begin
    metric(x) = minkowski_metric()
    point = zeros(4)
    null_vector = [1.0, 1.0, 0.0, 0.0]
    observer = [1.0, 0.0, 0.0, 0.0]

    vacuum = zeros(4, 4)
    @test all(iszero, stress_energy_tensor(metric, point))
    @test null_energy_condition(metric, point, vacuum, null_vector)
    @test weak_energy_condition(metric, point, vacuum, observer)
    @test dominant_energy_condition(metric, point, vacuum, observer)

    # Pressureless dust at rest: T_00 = rho in the (-+++) convention.
    rho = 2.5
    dust = zeros(4, 4)
    dust[1, 1] = rho
    @test energy_density(dust, observer) ≈ rho
    @test null_energy_condition(metric, point, dust, null_vector)
    @test weak_energy_condition(metric, point, dust, observer)
    @test dominant_energy_condition(metric, point, dust, observer)

    negative_density = zeros(4, 4)
    negative_density[1, 1] = -rho
    @test !null_energy_condition(metric, point, negative_density, null_vector)
    @test !weak_energy_condition(metric, point, negative_density, observer)
    @test !dominant_energy_condition(metric, point, negative_density, observer)
    @test_throws ArgumentError stress_energy_tensor(
        metric, point; gravitational_constant=0.0,
    )

    @test_throws ArgumentError null_energy_condition(
        metric, point, dust, observer,
    )
    @test_throws ArgumentError weak_energy_condition(
        metric, point, dust, null_vector,
    )
    @test_throws ArgumentError null_energy_condition(
        metric, point, dust, null_vector; atol=Inf,
    )
    @test_throws ArgumentError weak_energy_condition(
        metric, point, dust, observer; atol=Inf,
    )
    @test_throws ArgumentError dominant_energy_condition(
        metric, point, dust, observer; atol=Inf,
    )
end


@testset "Alcubierre energy-condition scan" begin
    result = scan_alcubierre_energy_conditions(
        velocity=0.2, radius=2.0, wall=1.5, samples=1, direction_samples=8,
    )
    @test result.point_count == 1
    @test result.parameters.direction_samples == 8
    @test length(result.records) == 1
    @test isfinite(result.minimum_energy_density)
    @test isfinite(result.minimum_nec)
    @test result.eulerian_energy_violations in (0, 1)
    @test result.sampled_nec_violations in (0, 1)
    @test result.eulerian_observer_dec_violations in (0, 1)
    @test_throws ArgumentError scan_alcubierre_energy_conditions(
        velocity=0.2, radius=2.0, wall=1.5, direction_samples=0,
    )
end

@testset "Alcubierre curvature at bubble center" begin
    params = (; velocity=0.2, radius=2.0, wall=1.5)
    metric(x) = alcubierre_metric(x...; params...)
    center = zeros(4)

    # The radial profile is evaluated through its even expansion in r^2
    # at the center, avoiding sqrt differentiation at exactly zero.
    @test all(isfinite, metric_derivatives(metric, center))
    @test all(isfinite, christoffel_symbols(metric, center))
    @test all(isfinite, riemann_tensor(metric, center))
    @test all(isfinite, ricci_tensor(metric, center))
    @test isfinite(ricci_scalar(metric, center))
    @test all(isfinite, einstein_tensor(metric, center))
    @test all(isfinite, stress_energy_tensor(metric, center))
end
