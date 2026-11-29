module SpacetimeDiscovery

using LinearAlgebra
using ForwardDiff

include("metrics/alcubierre.jl")
include("tensors/curvature.jl")

export alcubierre_shape,
       alcubierre_metric,
       minkowski_metric,
       metric_derivatives,
       christoffel_symbols,
       riemann_tensor,
       ricci_tensor,
       ricci_scalar,
       einstein_tensor

end # module SpacetimeDiscovery
