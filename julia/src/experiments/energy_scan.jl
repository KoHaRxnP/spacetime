"""
    scan_alcubierre_energy_conditions(; velocity, radius, wall,
        extent=radius + 4 / wall, samples=5, direction_samples=26, atol=1e-10)

Sample the t=0 Cartesian cube for the Alcubierre metric. At each point,
evaluate the Eulerian-observer energy density, the minimum NEC contraction
over a deterministic Fibonacci-sphere set of null directions, and the DEC
flux condition for that observer.

The Eulerian observer is n^μ=(1,-β^x,-β^y,-β^z), with β^i read from
g_{0i} for this unit-lapse, Euclidean-slice ansatz. Each null vector is
k^μ=n^μ+(0,s^i), where s is a unit spatial direction. This finite
grid/directional sample is diagnostic only; it is not a global proof.
"""
function _fibonacci_sphere_directions(count::Int)
    golden_angle = π * (3 - sqrt(5))
    return [
        begin
            z = 1 - 2 * (i - 0.5) / count
            radial = sqrt(max(0.0, 1 - z^2))
            angle = golden_angle * i
            (radial * cos(angle), radial * sin(angle), z)
        end
        for i in 1:count
    ]
end

function scan_alcubierre_energy_conditions(;
    velocity::Real,
    radius::Real,
    wall::Real,
    extent::Real=radius + 4 / wall,
    samples::Int=5,
    direction_samples::Int=26,
    atol::Real=1e-10,
)
    isfinite(velocity) || throw(ArgumentError("velocity must be finite"))
    radius > 0 && isfinite(radius) ||
        throw(ArgumentError("radius must be finite and positive"))
    wall > 0 && isfinite(wall) ||
        throw(ArgumentError("wall must be finite and positive"))
    extent > 0 && isfinite(extent) ||
        throw(ArgumentError("extent must be finite and positive"))
    samples >= 1 || throw(ArgumentError("samples must be at least one"))
    direction_samples >= 1 ||
        throw(ArgumentError("direction_samples must be at least one"))
    atol >= 0 && isfinite(atol) ||
        throw(ArgumentError("atol must be finite and non-negative"))

    metric(x) = alcubierre_metric(x...; velocity, radius, wall)
    directions = _fibonacci_sphere_directions(direction_samples)
    coordinates = samples == 1 ? (0.0,) : range(-extent, extent; length=samples)
    records = NamedTuple[]

    for x in coordinates, y in coordinates, z in coordinates
        point = [0.0, x, y, z]
        g = metric(point)
        beta = [g[1, 2], g[1, 3], g[1, 4]]
        observer = [1.0, -beta[1], -beta[2], -beta[3]]
        T = stress_energy_tensor(metric, point)
        rho = energy_density(T, observer)

        nec_min = Inf
        for direction in directions
            null_vector = observer .+ [0.0, direction...]
            nec_min = min(nec_min, dot(null_vector, T * null_vector))
        end
        dec_ok = dominant_energy_condition(
            metric, point, T, observer; atol,
        )
        push!(records, (
            t=0.0, x=x, y=y, z=z,
            energy_density=rho,
            nec_min=nec_min,
            dec_satisfied=dec_ok,
            eulerian_energy_nonnegative=rho >= -atol,
        ))
    end

    return (
        parameters=(velocity=velocity, radius=radius, wall=wall,
                    extent=extent, samples=samples,
                    direction_samples=direction_samples, atol=atol),
        point_count=length(records),
        eulerian_energy_violations=count(r -> !r.eulerian_energy_nonnegative, records),
        sampled_nec_violations=count(r -> r.nec_min < -atol, records),
        eulerian_observer_dec_violations=count(r -> !r.dec_satisfied, records),
        minimum_energy_density=minimum(r.energy_density for r in records),
        minimum_nec=minimum(r.nec_min for r in records),
        records=records,
    )
end
