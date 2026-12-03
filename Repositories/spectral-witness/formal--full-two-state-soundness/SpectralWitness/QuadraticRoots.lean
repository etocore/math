import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace SpectralWitness

/-- Discriminant of `a x² + b x + c`. -/
def quadraticDiscriminant (a b c : ℝ) : ℝ := b ^ 2 - 4 * a * c

/-- Lower real root from the quadratic formula. -/
noncomputable def quadraticRootLo (a b c : ℝ) : ℝ :=
  (-b - Real.sqrt (quadraticDiscriminant a b c)) / (2 * a)

/-- Upper real root from the quadratic formula. -/
noncomputable def quadraticRootHi (a b c : ℝ) : ℝ :=
  (-b + Real.sqrt (quadraticDiscriminant a b c)) / (2 * a)

/-- The lower quadratic-formula value is a root when the discriminant is nonnegative. -/
theorem quadraticRootLo_is_root
    (a b c : ℝ) (ha : 0 < a)
    (hD : 0 ≤ quadraticDiscriminant a b c) :
    a * (quadraticRootLo a b c) ^ 2 +
      b * quadraticRootLo a b c + c = 0 := by
  have hden : (2 * a) ≠ 0 := ne_of_gt (mul_pos (by norm_num) ha)
  have hs : (Real.sqrt (quadraticDiscriminant a b c)) ^ 2 =
      quadraticDiscriminant a b c := Real.sq_sqrt hD
  dsimp [quadraticRootLo]
  field_simp [hden]
  dsimp [quadraticDiscriminant] at hs ⊢
  nlinarith

/-- The upper quadratic-formula value is also a root. -/
theorem quadraticRootHi_is_root
    (a b c : ℝ) (ha : 0 < a)
    (hD : 0 ≤ quadraticDiscriminant a b c) :
    a * (quadraticRootHi a b c) ^ 2 +
      b * quadraticRootHi a b c + c = 0 := by
  have hden : (2 * a) ≠ 0 := ne_of_gt (mul_pos (by norm_num) ha)
  have hs : (Real.sqrt (quadraticDiscriminant a b c)) ^ 2 =
      quadraticDiscriminant a b c := Real.sq_sqrt hD
  dsimp [quadraticRootHi]
  field_simp [hden]
  dsimp [quadraticDiscriminant] at hs ⊢
  nlinarith

/-- The two quadratic-formula roots are ordered for positive leading coefficient. -/
theorem quadraticRootLo_le_hi
    (a b c : ℝ) (ha : 0 < a) :
    quadraticRootLo a b c ≤ quadraticRootHi a b c := by
  have hden : 0 < 2 * a := mul_pos (by norm_num) ha
  dsimp [quadraticRootLo, quadraticRootHi]
  apply (div_le_div_iff_of_pos_right hden).2
  have hsqrt : 0 ≤ Real.sqrt (quadraticDiscriminant a b c) := Real.sqrt_nonneg _
  linarith

/--
For an upward-opening quadratic with real roots, every point where the
quadratic is nonpositive lies between the ordered quadratic-formula roots.
-/
theorem quadratic_nonpos_between_roots
    (a b c x : ℝ) (ha : 0 < a)
    (hD : 0 ≤ quadraticDiscriminant a b c)
    (hp : a * x ^ 2 + b * x + c ≤ 0) :
    quadraticRootLo a b c ≤ x ∧ x ≤ quadraticRootHi a b c := by
  let D := quadraticDiscriminant a b c
  have hs0 : 0 ≤ Real.sqrt D := Real.sqrt_nonneg _
  have hs2 : (Real.sqrt D) ^ 2 = D := Real.sq_sqrt hD
  have hid : (2 * a * x + b) ^ 2 - D =
      4 * a * (a * x ^ 2 + b * x + c) := by
    dsimp [D, quadraticDiscriminant]
    ring
  have hsq : (2 * a * x + b) ^ 2 ≤ (Real.sqrt D) ^ 2 := by
    rw [hs2]
    nlinarith [hid, mul_nonpos_of_nonneg_of_nonpos (by positivity : 0 ≤ 4 * a) hp]
  have habs : |2 * a * x + b| ≤ Real.sqrt D := by
    apply (sq_le_sq₀ (abs_nonneg _) hs0).mp
    simpa only [sq_abs] using hsq
  have hleft : -(Real.sqrt D) ≤ 2 * a * x + b := (abs_le.mp habs).1
  have hright : 2 * a * x + b ≤ Real.sqrt D := (abs_le.mp habs).2
  have hden : 0 < 2 * a := mul_pos (by norm_num) ha
  constructor
  · dsimp [quadraticRootLo]
    apply (div_le_iff₀ hden).2
    dsimp [D] at hleft
    linarith
  · dsimp [quadraticRootHi]
    apply (le_div_iff₀ hden).2
    dsimp [D] at hright
    linarith

end SpectralWitness
