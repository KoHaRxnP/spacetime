# Mathematical conventions and validation gates

## Coordinate and sign conventions

- Coordinates: (x^0, x^1, x^2, x^3) = (t, x, y, z).
- Metric signature: (- + + +).
- Initial unit system: natural units with c = 1.
- ADM decomposition:

  ds^2 = -N^2 dt^2 + gamma_ij (dx^i + beta^i dt)(dx^j + beta^j dt).

- The initial Alcubierre implementation uses N = 1, gamma_ij = delta_ij,
  and beta^x = -v_s f(r_s), with beta^y = beta^z = 0.

Tensor sign conventions must be stated explicitly before curvature and
Einstein-tensor code is added. Tests should compare against independently
derived special cases rather than relying only on self-consistency.

## Validation gates for a candidate geometry

A candidate is not considered validated merely because its metric components
can be evaluated. The research pipeline should assess, separately:

1. Metric symmetry and non-degeneracy.
2. Lorentzian signature throughout the stated domain.
3. Coordinate regularity and behavior at coordinate boundaries.
4. Curvature invariants and asymptotic behavior.
5. Einstein tensor and the implied stress-energy tensor under a declared
   curvature convention.
6. Null, weak, and dominant energy conditions where applicable.
7. Global causal structure, horizons, and possible closed causal curves.
8. Stability under perturbations and sensitivity to model parameters.

Numerical sampling can find counterexamples and guide exploration, but it
cannot establish global properties by itself. Formal proofs should encode
their assumptions explicitly.

## Interpretation

A mathematical metric is not automatically a solution that can be created
or maintained by known matter. A formal solution of the field equations does
not establish that its stress-energy source is physically realizable.
Distinguish mathematical consistency, classical physical admissibility, and
engineering feasibility in all reports.
