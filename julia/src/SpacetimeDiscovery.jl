module SpacetimeDiscovery

using LinearAlgebra
using ForwardDiff

include("metrics/alcubierre.jl")
include("tensors/curvature.jl")
include("tensors/energy_conditions.jl")
include("experiments/energy_scan.jl")

export alcubierre_shape,
       alcubierre_metric,
       minkowski_metric,
       metric_derivatives,
       christoffel_symbols,
       riemann_tensor,
       ricci_tensor,
       ricci_scalar,
       einstein_tensor,
       stress_energy_tensor,
       energy_density,
       null_energy_condition,
       weak_energy_condition,
       dominant_energy_condition,
       scan_alcubierre_energy_conditions

end # module SpacetimeDiscovery
