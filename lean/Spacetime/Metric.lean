import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Real.Basic

namespace Spacetime

/-- A spacetime metric is represented by a real-valued symmetric
bilinear-component map. Signature and non-degeneracy are separate
properties rather than implicit assumptions. -/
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

theorem minkowski_spatial_diagonal (i : Fin 4) (h : i.val ≠ 0) :
    minkowski.component i i = 1 := by
  simp [minkowski, h]

end Spacetime
