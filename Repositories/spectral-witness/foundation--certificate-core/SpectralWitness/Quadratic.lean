import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-! Exact square-root witnesses enclose every real root of a quadratic.

This is the first formal layer, NOT the full noisy-model certificate theorem.
The executable checker uses rational arithmetic; the theorem bounds real roots.
-/

namespace SpectralWitness

/-- A witnessed interval for the discriminant's nonnegative square root gives
intervals for every real root, including the repeated-root case. -/
theorem quadratic_root_enclosure
    (a b c lo hi x : ℝ)
    (ha : 0 < a) (hlo : 0 ≤ lo) (horder : lo ≤ hi)
    (hl : lo ^ 2 ≤ b ^ 2 - 4 * a * c)
    (hu : b ^ 2 - 4 * a * c ≤ hi ^ 2)
    (hroot : a * x ^ 2 + b * x + c = 0) :
    (((-b - hi) / (2 * a) ≤ x ∧ x ≤ (-b - lo) / (2 * a)) ∨
      ((-b + lo) / (2 * a) ≤ x ∧ x ≤ (-b + hi) / (2 * a))) := by
  have hhi : 0 ≤ hi := le_trans hlo horder
  have hden : 0 < 2 * a := by positivity
  have hid : (2 * a * x + b) ^ 2 - (b ^ 2 - 4 * a * c) =
      4 * a * (a * x ^ 2 + b * x + c) := by ring
  rw [hroot] at hid
  have hsq : (2 * a * x + b) ^ 2 = b ^ 2 - 4 * a * c := by
    nlinarith only [hid]
  have hupper : |2 * a * x + b| ≤ hi := by
    apply (sq_le_sq₀ (abs_nonneg _) hhi).mp
    simpa only [sq_abs, hsq] using hu
  have hlower : lo ≤ |2 * a * x + b| := by
    apply (sq_le_sq₀ hlo (abs_nonneg _)).mp
    simpa only [sq_abs, hsq] using hl
  rcases le_total (2 * a * x + b) 0 with hn | hp
  · rw [abs_of_nonpos hn] at hupper hlower
    left
    constructor
    · apply (div_le_iff₀ hden).mpr
      linarith
    · apply (le_div_iff₀ hden).mpr
      linarith
  · rw [abs_of_nonneg hp] at hupper hlower
    right
    constructor
    · apply (div_le_iff₀ hden).mpr
      linarith
    · apply (le_div_iff₀ hden).mpr
      linarith

/-- Rational certificate fields. Rationality is not assumed for the roots. -/
structure QuadraticWitness where
  a : ℚ
  b : ℚ
  c : ℚ
  lo : ℚ
  hi : ℚ
  deriving Repr

def QuadraticWitness.Valid (w : QuadraticWitness) : Prop :=
  0 < w.a ∧ 0 ≤ w.lo ∧ w.lo ≤ w.hi ∧
  w.lo ^ 2 ≤ w.b ^ 2 - 4 * w.a * w.c ∧
  w.b ^ 2 - 4 * w.a * w.c ≤ w.hi ^ 2

instance (w : QuadraticWitness) : Decidable w.Valid := inferInstanceAs
  (Decidable (0 < w.a ∧ 0 ≤ w.lo ∧ w.lo ≤ w.hi ∧
    w.lo ^ 2 ≤ w.b ^ 2 - 4 * w.a * w.c ∧
    w.b ^ 2 - 4 * w.a * w.c ≤ w.hi ^ 2))

/-- Computable using exact rationals. -/
def QuadraticWitness.check (w : QuadraticWitness) : Bool := decide w.Valid

/-- A general soundness theorem, not merely a checked numerical example. -/
theorem QuadraticWitness.check_sound (w : QuadraticWitness)
    (hcheck : w.check = true) (x : ℝ)
    (hx : (w.a : ℝ) * x ^ 2 + (w.b : ℝ) * x + (w.c : ℝ) = 0) :
    (((-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ)) ≤ x ∧
        x ≤ (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))) ∨
      ((-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ)) ≤ x ∧
        x ≤ (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ)))) := by
  have hv : w.Valid := of_decide_eq_true hcheck
  rcases hv with ⟨ha, hl0, horder, hl, hu⟩
  apply quadratic_root_enclosure (w.a : ℝ) (w.b : ℝ) (w.c : ℝ)
    (w.lo : ℝ) (w.hi : ℝ) x
  · exact_mod_cast ha
  · exact_mod_cast hl0
  · exact_mod_cast horder
  · exact_mod_cast hl
  · exact_mod_cast hu
  · exact hx

end SpectralWitness
