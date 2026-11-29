"""
    minkowski_metric()

Return the Minkowski metric in coordinates (t, x, y, z) with signature
(- + + +) and natural units c = 1.
"""
function minkowski_metric()
    return Matrix(Diagonal([-1.0, 1.0, 1.0, 1.0]))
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

# The profile is an even analytic function of r near r=0. Evaluating it
# through sqrt(x^2+y^2+z^2) at the exact bubble center makes nested
# automatic differentiation encounter the derivative of sqrt at zero.
# This Taylor expansion in r^2 preserves the first and second derivatives
# needed by the curvature pipeline.
function _alcubierre_shape_from_squared_radius(r2; radius::Real, wall::Real)
    radius > 0 || throw(ArgumentError("radius must be positive"))
    wall > 0 || throw(ArgumentError("wall must be positive"))
    r2 >= 0 || throw(ArgumentError("squared radius must be non-negative"))

    if r2 < 1e-8 * max(radius^2, 1.0)
        t = tanh(wall * radius)
        s = 1 - t^2
        return 1 - s * wall^2 * r2 +
               ((2 - 3t^2) * s / 3) * wall^4 * r2^2
    end
    return alcubierre_shape(sqrt(r2); radius, wall)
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
    r2 = (x - x_center)^2 + y^2 + z^2
    f = _alcubierre_shape_from_squared_radius(r2; radius, wall)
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
