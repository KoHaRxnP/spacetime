# Sweep one Alcubierre parameter while holding the others fixed.
# Run from the repository root:
# julia --project=julia experiments/sweep_alcubierre.jl > alcubierre-sweep.csv
#
# Configure with:
# ALCUBIERRE_SWEEP_PARAMETER=velocity|radius|wall
# ALCUBIERRE_SWEEP_VALUES=0.2,0.4,0.6
# ALCUBIERRE_VELOCITY=0.5 ALCUBIERRE_RADIUS=2.0 ALCUBIERRE_WALL=1.5
# ALCUBIERRE_SAMPLES=3 ALCUBIERRE_DIRECTIONS=26

include(joinpath(@__DIR__, "..", "julia", "src", "SpacetimeDiscovery.jl"))
using .SpacetimeDiscovery

parameter = get(ENV, "ALCUBIERRE_SWEEP_PARAMETER", "velocity")
parameter in ("velocity", "radius", "wall") ||
    error("ALCUBIERRE_SWEEP_PARAMETER must be velocity, radius, or wall")

raw_values = get(ENV, "ALCUBIERRE_SWEEP_VALUES", "0.2,0.4,0.6,0.8")
values = parse.(Float64, strip.(split(raw_values, ",")))
!isempty(values) || error("ALCUBIERRE_SWEEP_VALUES must contain at least one value")
all(isfinite, values) || error("sweep values must all be finite")

velocity = parse(Float64, get(ENV, "ALCUBIERRE_VELOCITY", "0.5"))
radius = parse(Float64, get(ENV, "ALCUBIERRE_RADIUS", "2.0"))
wall = parse(Float64, get(ENV, "ALCUBIERRE_WALL", "1.5"))
samples = parse(Int, get(ENV, "ALCUBIERRE_SAMPLES", "3"))
direction_samples = parse(Int, get(ENV, "ALCUBIERRE_DIRECTIONS", "26"))

radius > 0 && isfinite(radius) || error("ALCUBIERRE_RADIUS must be finite and positive")
wall > 0 && isfinite(wall) || error("ALCUBIERRE_WALL must be finite and positive")
samples >= 1 || error("ALCUBIERRE_SAMPLES must be at least one")
direction_samples >= 1 || error("ALCUBIERRE_DIRECTIONS must be at least one")

println(stderr, "Alcubierre one-parameter sweep")
println(stderr, "swept parameter: ", parameter)
println(stderr, "fixed baseline: velocity=", velocity, ", radius=", radius, ", wall=", wall)
println(stderr, "spatial samples per axis: ", samples,
        "; NEC directions: ", direction_samples)
println(stderr, "Finite sampling is diagnostic, not a global proof.")

println("parameter,value,point_count,direction_samples,eulerian_energy_violations,sampled_nec_violations,eulerian_observer_dec_violations,minimum_energy_density,minimum_nec")

for value in values
    v = parameter == "velocity" ? value : velocity
    r = parameter == "radius" ? value : radius
    w = parameter == "wall" ? value : wall
    r > 0 || error("radius sweep values must be positive")
    w > 0 || error("wall sweep values must be positive")

    result = scan_alcubierre_energy_conditions(;
        velocity=v, radius=r, wall=w, samples, direction_samples,
    )
    println(join((
        parameter, value, result.point_count, direction_samples,
        result.eulerian_energy_violations, result.sampled_nec_violations,
        result.eulerian_observer_dec_violations,
        result.minimum_energy_density, result.minimum_nec,
    ), ","))
end
