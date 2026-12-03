import SpectralWitness.Quadratic
import SpectralWitness.Symmetric2

namespace SpectralWitness

/-- Roots are 1 and 2; discriminant square root is exactly 1. -/
def demoWitness : QuadraticWitness := ⟨1, -3, 2, 1, 1⟩

theorem demo_accepts : demoWitness.check = true := by
  norm_num [QuadraticWitness.check, QuadraticWitness.Valid, demoWitness]

example : (QuadraticWitness.mk 1 (-3) 2 0 0).check = false := by
  norm_num [QuadraticWitness.check, QuadraticWitness.Valid]

/-- Repeated roots are permitted. -/
example : (QuadraticWitness.mk 1 (-2) 1 0 0).check = true := by
  norm_num [QuadraticWitness.check, QuadraticWitness.Valid]

/-- The demo witnesses a statement about all REAL roots. -/
theorem demo_roots (x : ℝ) (hx : x ^ 2 - 3 * x + 2 = 0) :
    x = 1 ∨ x = 2 := by
  have hpoly : (demoWitness.a : ℝ) * x ^ 2 +
      (demoWitness.b : ℝ) * x + (demoWitness.c : ℝ) = 0 := by
    norm_num [demoWitness]
    all_goals nlinarith only [hx]
  have h := demoWitness.check_sound demo_accepts x hpoly
  norm_num [demoWitness] at h
  rcases h with h | h
  · left
    linarith
  · right
    linarith

end SpectralWitness
