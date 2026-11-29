# Run from repository root:
# julia --project=julia experiments/scan_alcubierre.jl > alcubierre-scan.csv
include(joinpath(@__DIR__, "..", "julia", "src", "SpacetimeDiscovery.jl"))
using .SpacetimeDiscovery

velocity = parse(Float64, get(ENV, "ALCUBIERRE_VELOCITY", "0.5"))
radius = parse(Float64, get(ENV, "ALCUBIERRE_RADIUS", "2.0"))
wall = parse(Float64, get(ENV, "ALCUBIERRE_WALL", "1.5"))
samples = parse(Int, get(ENV, "ALCUBIERRE_SAMPLES", "5"))

result = scan_alcubierre_energy_conditions(;
    velocity, radius, wall, samples,
)

println(stderr, "Alcubierre energy-condition scan")
println(stderr, "parameters: ", result.parameters)
println(stderr, "sampled points: ", result.point_count)
println(stderr, "WEC sampled violations: ", result.wec_violations)
println(stderr, "NEC sampled violations: ", result.nec_violations)
println(stderr, "DEC sampled violations: ", result.dec_violations)
println(stderr, "minimum Eulerian energy density: ", result.minimum_energy_density)
println(stderr, "minimum sampled NEC contraction: ", result.minimum_nec)
println(stderr, "Note: finite grid/direction sampling is diagnostic, not a global proof.")

println("t,x,y,z,energy_density,nec_min,wec_satisfied,dec_satisfied")
for row in result.records
    println(join((
        row.t, row.x, row.y, row.z, row.energy_density,
        row.nec_min, row.wec_satisfied, row.dec_satisfied,
    ), ","))
end
