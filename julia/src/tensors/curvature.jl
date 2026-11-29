
"""
    metric_derivatives(metric, x)

Return first coordinate derivatives as dg[a,b,mu] = partial_mu g[a,b].
The metric callable must accept a coordinate vector and return a square matrix.
"""
function metric_derivatives(metric, x::AbstractVector{<:Real})
    g = metric(x)
    n = length(x)
    size(g) == (n, n) || throw(DimensionMismatch("metric must be n×n for n coordinates"))
    all(isfinite, g) || throw(ArgumentError("metric components must be finite"))

    jac = ForwardDiff.jacobian(y -> vec(metric(y)), x)
    return reshape(jac, n, n, n)
end

"""
    christoffel_symbols(metric, x)

Compute Gamma^a_bc from the metric and its first coordinate derivatives:
Gamma^a_bc = 1/2 g^ad (partial_b g_dc + partial_c g_db - partial_d g_bc).
"""
function christoffel_symbols(metric, x::AbstractVector{<:Real})
    g = metric(x)
    n = length(x)
    size(g) == (n, n) || throw(DimensionMismatch("metric must be n×n for n coordinates"))
    g_inv = inv(g)
    dg = metric_derivatives(metric, x)

    gamma = zeros(promote_type(eltype(g), eltype(dg)), n, n, n)
    for a in 1:n, b in 1:n, c in 1:n, d in 1:n
        gamma[a, b, c] += 0.5 * g_inv[a, d] *
            (dg[d, c, b] + dg[d, b, c] - dg[b, c, d])
    end
    return gamma
end

"""
    riemann_tensor(metric, x)

Compute R^a_bcd using
R^a_bcd = partial_c Gamma^a_db - partial_d Gamma^a_cb
          + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb.
The returned array is indexed as R[a,b,c,d].
"""
function riemann_tensor(metric, x::AbstractVector{<:Real})
    n = length(x)
    gamma = christoffel_symbols(metric, x)
    gamma_jac = ForwardDiff.jacobian(
        y -> vec(christoffel_symbols(metric, y)),
        x,
    )
    dgamma = reshape(gamma_jac, n, n, n, n)

    riemann = zeros(promote_type(eltype(gamma), eltype(dgamma)), n, n, n, n)
    for a in 1:n, b in 1:n, c in 1:n, d in 1:n
        value = dgamma[a, d, b, c] - dgamma[a, c, b, d]
        for e in 1:n
            value += gamma[a, c, e] * gamma[e, d, b] -
                     gamma[a, d, e] * gamma[e, c, b]
        end
        riemann[a, b, c, d] = value
    end
    return riemann
end

"""
    ricci_tensor(metric, x)

Contract the Riemann tensor using Ricci_bd = R^a_bad.
"""
function ricci_tensor(metric, x::AbstractVector{<:Real})
    n = length(x)
    riemann = riemann_tensor(metric, x)
    ricci = zeros(eltype(riemann), n, n)
    for b in 1:n, d in 1:n, a in 1:n
        ricci[b, d] += riemann[a, b, a, d]
    end
    return ricci
end

"""
    ricci_scalar(metric, x)

Compute R = g^bd Ricci_bd.
"""
function ricci_scalar(metric, x::AbstractVector{<:Real})
    g_inv = inv(metric(x))
    ricci = ricci_tensor(metric, x)
    return sum(g_inv[b, d] * ricci[b, d]
               for b in axes(g_inv, 1), d in axes(g_inv, 2))
end

"""
    einstein_tensor(metric, x)

Compute G_bd = Ricci_bd - 1/2 g_bd R.
"""
function einstein_tensor(metric, x::AbstractVector{<:Real})
    g = metric(x)
    ricci = ricci_tensor(metric, x)
    scalar = ricci_scalar(metric, x)
    return ricci .- 0.5 .* g .* scalar
end
