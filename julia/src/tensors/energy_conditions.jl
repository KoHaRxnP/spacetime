"""
    stress_energy_tensor(metric, x; gravitational_constant=1.0)

Return the covariant stress-energy tensor implied by the metric through
G_{μν} = 8πG T_{μν}. The curvature sign convention is the one documented
by `riemann_tensor`. The default G=1 is a geometrized-unit convention.
"""
function stress_energy_tensor(metric, x::AbstractVector{<:Real};
                              gravitational_constant::Real=1.0)
    isfinite(gravitational_constant) && gravitational_constant > 0 ||
        throw(ArgumentError("gravitational_constant must be finite and positive"))
    return einstein_tensor(metric, x) ./ (8π * gravitational_constant)
end

function _validate_energy_tensor(T::AbstractMatrix, v::AbstractVector)
    size(T, 1) == size(T, 2) ||
        throw(DimensionMismatch("stress-energy tensor must be square"))
    size(T, 1) == length(v) ||
        throw(DimensionMismatch("vector dimension must match stress-energy tensor"))
    all(isfinite, T) && all(isfinite, v) ||
        throw(ArgumentError("tensor and vector components must be finite"))
    return nothing
end

"""
    energy_density(T, observer)

Evaluate T_{μν} u^μ u^ν for a supplied contravariant observer vector.
This does not establish the WEC globally; the caller must choose a
future-directed timelike vector in the metric under study.
"""
function energy_density(T::AbstractMatrix, observer::AbstractVector)
    _validate_energy_tensor(T, observer)
    return dot(observer, T * observer)
end

function _validate_metric_vector(metric, x, vector)
    g = metric(x)
    size(g) == (length(vector), length(vector)) ||
        throw(DimensionMismatch("metric and vector dimensions must match"))
    all(isfinite, g) && all(isfinite, vector) ||
        throw(ArgumentError("metric and vector components must be finite"))
    return g
end

"""
    null_energy_condition(metric, x, T, k; atol=1e-10)

Check T_{μν} k^μ k^ν ≥ -atol for one supplied null vector k.
This is a pointwise sample, not a proof of the NEC for all null directions.
"""
function null_energy_condition(metric, x::AbstractVector,
                               T::AbstractMatrix, k::AbstractVector;
                               atol::Real=1e-10)
    atol >= 0 && isfinite(atol) ||
        throw(ArgumentError("atol must be finite and non-negative"))
    g = _validate_metric_vector(metric, x, k)
    _validate_energy_tensor(T, k)
    isapprox(dot(k, g * k), 0.0; atol=max(atol, 1e-12), rtol=0) ||
        throw(ArgumentError("null_energy_condition requires a null vector"))
    return energy_density(T, k) >= -atol
end

"""
    weak_energy_condition(metric, x, T, u; atol=1e-10)

Check T_{μν} u^μ u^ν ≥ -atol for one supplied timelike observer u.
The observer must be future-directed in the configured coordinate chart
(time_index defaults to 1, with positive component denoting the future).
"""
function weak_energy_condition(metric, x::AbstractVector,
                               T::AbstractMatrix, u::AbstractVector;
                               atol::Real=1e-10, time_index::Int=1)
    atol >= 0 && isfinite(atol) ||
        throw(ArgumentError("atol must be finite and non-negative"))
    g = _validate_metric_vector(metric, x, u)
    _validate_energy_tensor(T, u)
    1 <= time_index <= length(u) ||
        throw(ArgumentError("time_index is outside the vector dimension"))
    dot(u, g * u) < 0 ||
        throw(ArgumentError("weak_energy_condition requires a timelike vector"))
    u[time_index] > 0 ||
        throw(ArgumentError("observer must be future-directed"))
    return energy_density(T, u) >= -atol
end

"""
    dominant_energy_condition(metric, x, T, u; atol=1e-10)

Check the DEC flux condition for one future-directed timelike observer:
j^μ = -T^μ_ν u^ν must be future-directed and causal. This is a pointwise
sample and uses the selected coordinate time component to define the future.
"""
function dominant_energy_condition(metric, x::AbstractVector,
                                    T::AbstractMatrix, u::AbstractVector;
                                    atol::Real=1e-10, time_index::Int=1)
    atol >= 0 && isfinite(atol) ||
        throw(ArgumentError("atol must be finite and non-negative"))
    g = _validate_metric_vector(metric, x, u)
    _validate_energy_tensor(T, u)
    1 <= time_index <= length(u) ||
        throw(ArgumentError("time_index is outside the vector dimension"))
    dot(u, g * u) < 0 ||
        throw(ArgumentError("dominant_energy_condition requires a timelike vector"))
    u[time_index] > 0 ||
        throw(ArgumentError("observer must be future-directed"))

    mixed = inv(g) * T
    flux = -(mixed * u)
    flux_norm = dot(flux, g * flux)
    return flux[time_index] >= -atol && flux_norm <= atol
end
