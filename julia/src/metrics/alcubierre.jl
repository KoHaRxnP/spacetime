"""
    minkowski_metric()

Return the Minkowski metric in coordinates (t, x, y, z) with signature
(- + + +) and natural units c = 1.
"""
function minkowski_metric()
    return Matrix(Diagonal((-1.0, 1.0, 1.0, 1.0)))
end

"""
    alcubierre_shape(r; radius, wall)

Smooth Alcubierre bubble profile. radius is the bubble radius and wall
controls wall thickness. All quantities use one consistent length unit.
"""
function alcubierre_shape(r::Real; radius::Real, wall::Real)
    radius > 0 || throw(ArgumentError("radius must be positive"))
    wall > 0 || throw(ArgumentError("wall must be positive"))
    r >= 0 || throw(ArgumentError("r must be non-negative"))

    normalization = 2 * tanh(wall * radius)
    return (tanh(wall * (r + radius)) - tanh(wall * (r - radius))) /
           normalization
end

"""
    alcubierre_metric(t, x, y, z; velocity, radius, wall)

Evaluate the Alcubierre ansatz as a 4x4 metric matrix in (t, x, y, z)
coordinates, using c = 1 and signature (- + + +).

The bubble center follows x_s(t) = velocity * t. The ADM lapse is one,
the spatial metric is Euclidean, and the shift is
beta^x = -velocity * f(r_s). This evaluates metric components only; it
does not compute curvature or assert physical realizability.
"""
function alcubierre_metric(
    t::Real,
    x::Real,
    y::Real,
    z::Real;
    velocity::Real,
    radius::Real,
    wall::Real,
)
    isfinite(velocity) || throw(ArgumentError("velocity must be finite"))
    all(isfinite, (t, x, y, z)) ||
        throw(ArgumentError("coordinates must be finite"))

    x_center = velocity * t
    r = sqrt((x - x_center)^2 + y^2 + z^2)
    f = alcubierre_shape(r; radius, wall)
    beta_x = -velocity * f

    g = zeros(promote_type(Float64, typeof(beta_x)), 4, 4)
    g[1, 1] = -1 + beta_x^2
    g[1, 2] = beta_x
    g[2, 1] = beta_x
    g[2, 2] = 1
    g[3, 3] = 1
    g[4, 4] = 1
    return g
end
