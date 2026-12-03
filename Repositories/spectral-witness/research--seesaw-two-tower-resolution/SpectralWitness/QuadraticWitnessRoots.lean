import SpectralWitness.Quadratic
import SpectralWitness.QuadraticRoots
import Mathlib.Tactic

namespace SpectralWitness
namespace QuadraticWitness

/-- An accepted rational witness encloses the true nonnegative square root of its discriminant. -/
theorem sqrt_enclosure
    (w : QuadraticWitness) (hcheck : w.check = true) :
    (w.lo : ℝ) ≤ Real.sqrt (quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ)) ∧
      Real.sqrt (quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ)) ≤ (w.hi : ℝ) := by
  have hv : w.Valid := of_decide_eq_true hcheck
  rcases hv with ⟨ha, hlo0, horder, hl, hu⟩
  have haR : 0 < (w.a : ℝ) := by exact_mod_cast ha
  have hlo0R : 0 ≤ (w.lo : ℝ) := by exact_mod_cast hlo0
  have hhi0R : 0 ≤ (w.hi : ℝ) := by
    exact_mod_cast (le_trans hlo0 horder)
  have hlR : (w.lo : ℝ) ^ 2 ≤
      quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) := by
    dsimp [quadraticDiscriminant]
    exact_mod_cast hl
  have huR : quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) ≤
      (w.hi : ℝ) ^ 2 := by
    dsimp [quadraticDiscriminant]
    exact_mod_cast hu
  have hD : 0 ≤ quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) :=
    le_trans (sq_nonneg (w.lo : ℝ)) hlR
  have hs2 : (Real.sqrt (quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ))) ^ 2 =
      quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) := Real.sq_sqrt hD
  have hs0 : 0 ≤ Real.sqrt (quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ)) :=
    Real.sqrt_nonneg _
  constructor
  · apply (sq_le_sq₀ hlo0R hs0).mp
    simpa only [hs2] using hlR
  · apply (sq_le_sq₀ hs0 hhi0R).mp
    simpa only [hs2] using huR

/-- The ordered lower real root lies in the witness's left interval. -/
theorem lower_root_enclosure
    (w : QuadraticWitness) (hcheck : w.check = true) :
    (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ)) ≤
      quadraticRootLo (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) ∧
    quadraticRootLo (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) ≤
      (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ)) := by
  have hv : w.Valid := of_decide_eq_true hcheck
  have ha : 0 < (w.a : ℝ) := by exact_mod_cast hv.1
  have hden : 0 < 2 * (w.a : ℝ) := by positivity
  have hs := sqrt_enclosure w hcheck
  dsimp [quadraticRootLo]
  constructor
  · apply (div_le_div_iff_of_pos_right hden).2
    linarith [hs.2]
  · apply (div_le_div_iff_of_pos_right hden).2
    linarith [hs.1]

/-- The ordered upper real root lies in the witness's right interval. -/
theorem upper_root_enclosure
    (w : QuadraticWitness) (hcheck : w.check = true) :
    (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ)) ≤
      quadraticRootHi (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) ∧
    quadraticRootHi (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) ≤
      (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ)) := by
  have hv : w.Valid := of_decide_eq_true hcheck
  have ha : 0 < (w.a : ℝ) := by exact_mod_cast hv.1
  have hden : 0 < 2 * (w.a : ℝ) := by positivity
  have hs := sqrt_enclosure w hcheck
  dsimp [quadraticRootHi]
  constructor
  · apply (div_le_div_iff_of_pos_right hden).2
    linarith [hs.1]
  · apply (div_le_div_iff_of_pos_right hden).2
    linarith [hs.2]

end QuadraticWitness
end SpectralWitness
