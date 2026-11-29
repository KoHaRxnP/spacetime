# Run from repository root:
# julia --project=julia experiments/scan_alcubierre.jl > alcubierre-scan.csv
include(joinpath(@__DIR__, "..", "julia", "src", "SpacetimeDiscovery.jl"))
using .SpacetimeDiscovery

velocity = parse(Float64, get(ENV, "ALCUBIERRE_VELOCITY", "0.5"))
radius = parse(Float64, get(ENV, "ALCUBIERRE_RADIUS", "2.0"))
wall = parse(Float64, get(ENV, "ALCUBIERRE_WALL", "1.5"))
samples = parse(Int, get(ENV, "ALCUBIERRE_SAMPLES", "5"))
direction_samples = parse(Int, get(ENV, "ALCUBIERRE_DIRECTIONS", "26"))

result = scan_alcubierre_energy_conditions(;
    velocity, radius, wall, samples, direction_samples,
)

println(stderr, "Alcubierre energy-condition scan")
println(stderr, "parameters: ", result.parameters)
println(stderr, "sampled points: ", result.point_count)
println(stderr, "Eulerian-observer energy-density violations: ", result.eulerian_energy_violations)
println(stderr, "Sampled-direction NEC violations: ", result.sampled_nec_violations)
println(stderr, "Eulerian-observer DEC violations: ", result.eulerian_observer_dec_violations)
println(stderr, "minimum Eulerian energy density: ", result.minimum_energy_density)
println(stderr, "minimum sampled NEC contraction: ", result.minimum_nec)
println(stderr, "Note: finite grid/direction sampling is diagnostic, not a global proof.")

println("t,x,y,z,energy_density,nec_min,eulerian_energy_nonnegative,dec_satisfied")
for row in result.records
    println(join((
        row.t, row.x, row.y, row.z, row.energy_density,
        row.nec_min, row.eulerian_energy_nonnegative, row.dec_satisfied,
    ), ","))
end
