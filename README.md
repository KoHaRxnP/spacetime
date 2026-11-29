# Spacetime

A reproducible research workspace for exploring spacetime geometries with **Julia** and checking selected mathematical properties with **Lean 4**.

The project investigates warp geometries and faster-than-light (FTL) travel without assuming that a physically realizable FTL solution exists. A candidate metric is a mathematical model first; it must pass independent checks before any physical interpretation is justified.

## Research approach

1. Establish baselines — implement Minkowski spacetime and reproduce the Alcubierre metric in a clearly stated convention.
2. Compute and test — build tools for metric components, inverse metrics, derivatives, curvature, and Einstein tensors.
3. Explore carefully — vary parameterized metric ansätze and record candidate solutions with constraints and failure cases.
4. Verify — use Lean 4 for formal statements that can be expressed and proved independently of numerical experiments.
5. Reproduce — version experiments, parameters, units, assumptions, and generated results.

## Conventions

The initial implementation uses natural units, \\(c=1\\), and metric signature \\((- + + +)\\). Coordinates are ordered as \\((t,x,y,z)\\). The ADM decomposition is

\\[
ds^2=-N^2dt^2+\\gamma_{ij}(dx^i+\\beta^i dt)(dx^j+\\beta^j dt).
\\]

For the initial Alcubierre ansatz, \\(N=1\\), \\(\\gamma_{ij}=\\delta_{ij}\\), and the shift has only an \\(x\\)-component. Sign conventions will be documented alongside each derived tensor.

## Repository layout

- \`julia/\` — numerical and symbolic calculations, tests, and reproducible experiments.
- \`lean/\` — formal definitions and proofs.
- \`experiments/\` — parameter sets and experiment records.
- \`docs/\` — mathematical conventions, methods, and research notes.

## Getting started

### Julia

From the repository root:

\`\`\`sh
julia --project=julia -e 'using Pkg; Pkg.instantiate()'
julia --project=julia julia/test/runtests.jl
\`\`\`

### Lean 4

\`\`\`sh
cd lean
lake update
lake build
\`\`\`

## Scope and scientific caution

- Numerical agreement is not a proof.
- A metric satisfying the Einstein equations for a chosen stress-energy tensor is not automatically physically realizable.
- Energy conditions, regularity, asymptotic behavior, global causal structure, and stability must be assessed separately.
- This repository is exploratory research software, not evidence that superluminal travel is possible.

## License

Apache-2.0. See [LICENSE](LICENSE).
