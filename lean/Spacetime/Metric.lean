import Mathlib.Data.Real.Basic

namespace Spacetime

/-- A symmetric array of real metric components in four coordinates.
    Non-degeneracy and Lorentzian signature will be added as explicit
    predicates when the corresponding linear-algebra layer is introduced. -/
structure Metric4 where
  component : Fin 4 → Fin 4 → ℝ
  symmetric : ∀ μ ν, component μ ν = component ν μ

/-- Minkowski metric with signature (- + + +). -/
def minkowski : Metric4 where
  component := fun μ ν =>
    if μ = 0 ∧ ν = 0 then -1
    else if μ = ν then 1
    else 0
  symmetric := by
    intro μ ν
    simp [and_comm, eq_comm]

theorem minkowski_time_component :
    minkowski.component 0 0 = -1 := by
  simp [minkowski]

theorem minkowski_spatial_diagonal (i : Fin 4) (h : i ≠ 0) :
    minkowski.component i i = 1 := by
  simp [minkowski, h]

end Spacetime
