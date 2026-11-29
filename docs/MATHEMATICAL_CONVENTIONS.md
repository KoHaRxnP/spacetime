# Mathematical conventions and validation gates

## Coordinate and sign conventions

- Coordinates: (x^0, x^1, x^2, x^3) = (t, x, y, z).
- Metric signature: (- + + +).
- Initial unit system: natural units with c = 1.
- ADM decomposition:

  ds^2 = -N^2 dt^2 + gamma_ij (dx^i + beta^i dt)(dx^j + beta^j dt).

- The initial Alcubierre implementation uses N = 1, gamma_ij = delta_ij,
  and beta^x = -v_s f(r_s), with beta^y = beta^z = 0.

The Riemann convention implemented in Julia is

  R^a_bcd = partial_c Gamma^a_db - partial_d Gamma^a_cb
            + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb,

with Ricci contraction R_bd = R^a_bad. The stress-energy convention is
G_munu = 8 pi G T_munu. The Julia helper defaults to G=1 (geometrized units);
this is a unit convention, not a numerical value for Newton's constant.

The energy-condition helpers evaluate supplied vectors at one spacetime
point. They do not establish a condition for every null direction, every
observer, or the entire spacetime. The future direction is defined by a
positive component along the selected coordinate time index (default 1),
which is appropriate for the current chart but must be reconsidered for
other coordinate systems. Tests compare against independent simple cases
rather than relying only on self-consistency.

## Validation gates for a candidate geometry

A candidate is not considered validated merely because its metric components
can be evaluated. The research pipeline should assess, separately:

1. Metric symmetry and non-degeneracy.
2. Lorentzian signature throughout the stated domain.
3. Coordinate regularity and behavior at coordinate boundaries.
4. Curvature invariants and asymptotic behavior.
5. Einstein tensor and the implied stress-energy tensor under a declared
   curvature convention.
6. Null, weak, and dominant energy conditions, sampled over explicitly
   stated vectors and points; global claims require stronger analysis.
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

## Alcubierre energy-condition sampling

The Julia scan samples a Cartesian cube on the t=0 slice. For the current
unit-lapse, Euclidean-spatial-metric ansatz, the Eulerian observer is
n^μ = (1, -β^x, -β^y, -β^z). It evaluates the WEC density for this observer,
the NEC contraction for a configurable set of unit spatial directions
k^μ = n^μ + (0, s^i), generated deterministically using a Fibonacci-sphere
distribution, and the DEC flux condition for the same observer. The default
uses 26 directions; increase ALCUBIERRE_DIRECTIONS for denser angular sampling.

This is a deliberately limited diagnostic: a finite spatial grid and finite
direction set cannot establish or exclude an energy condition globally.
A negative sample is a concrete pointwise counterexample for the sampled
observer/direction. A non-negative set of samples is not a proof of
satisfaction. Refine both the spatial grid and angular coverage before
interpreting the shape or extent of any apparent violation region.

Run from the repository root:

  julia --project=julia experiments/scan_alcubierre.jl > alcubierre-scan.csv

Optional environment variables are ALCUBIERRE_VELOCITY, ALCUBIERRE_RADIUS,
ALCUBIERRE_WALL, and ALCUBIERRE_SAMPLES. The script writes CSV rows to stdout
and a human-readable summary to stderr.

The scan's Eulerian energy-density result is one-observer WEC sampling, not
a complete WEC verdict over all timelike observers. Likewise, the DEC result
checks the flux for this one Eulerian observer. The NEC minimum covers only
the configured finite Fibonacci-sphere direction set. Result field names
deliberately say "sampled" or "Eulerian observer" to avoid presenting finite
samples as global conclusions.

### One-parameter comparison

Run `julia --project=julia experiments/sweep_alcubierre.jl > alcubierre-sweep.csv`
to vary one parameter while holding the other two at their baseline values.
Set `ALCUBIERRE_SWEEP_PARAMETER` to `velocity`, `radius`, or `wall`, and
provide comma-separated values through `ALCUBIERRE_SWEEP_VALUES`. The usual
`ALCUBIERRE_VELOCITY`, `ALCUBIERRE_RADIUS`, and `ALCUBIERRE_WALL`
variables define the fixed baseline for the parameters not being swept.
`ALCUBIERRE_SAMPLES` and `ALCUBIERRE_DIRECTIONS` control spatial and
angular resolution. The CSV records sampled violation counts and minimum
values for each parameter setting; comparisons should be repeated at higher
resolutions to check convergence.

### GitHub Actions sweep artifact

The `Alcubierre parameter sweep` workflow can be started manually from the
GitHub Actions tab. Select the swept parameter and provide its comma-separated
values, fixed baseline parameters, spatial sample count, and NEC direction
count. A successful run uploads an artifact containing:

- `alcubierre-sweep.csv` — one summary row per parameter value.
- `run-config.txt` — commit SHA and all input settings needed to reproduce
  the run.

The workflow uses Julia 1.10 and retains the artifact for 30 days. Its default
resolution is intended as an exploratory run, not a convergence study. Repeat
at higher spatial and angular resolutions before drawing conclusions. The
finite samples remain diagnostics, not global proofs of energy-condition
satisfaction or violation.
