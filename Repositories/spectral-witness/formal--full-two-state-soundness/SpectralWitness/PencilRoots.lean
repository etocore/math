import SpectralWitness.Symmetric2
import SpectralWitness.QuadraticRoots
import Mathlib.Tactic

namespace SpectralWitness

/-- Leading coefficient of the 2-by-2 generalized characteristic polynomial. -/
def pencilCoeffA (_a b : Symmetric2) : ℝ := b.det

/-- Linear coefficient of the checker polynomial. -/
def pencilCoeffB (a b : Symmetric2) : ℝ :=
  -(a.xx * b.yy + a.yy * b.xx - 2 * a.xy * b.xy)

/-- Constant coefficient of the checker polynomial. -/
def pencilCoeffC (a _b : Symmetric2) : ℝ := a.det

/-- Lower generalized root, defined through the real quadratic formula. -/
noncomputable def pencilRootLo (a b : Symmetric2) : ℝ :=
  quadraticRootLo (pencilCoeffA a b) (pencilCoeffB a b) (pencilCoeffC a b)

/-- Upper generalized root, defined through the real quadratic formula. -/
noncomputable def pencilRootHi (a b : Symmetric2) : ℝ :=
  quadraticRootHi (pencilCoeffA a b) (pencilCoeffB a b) (pencilCoeffC a b)

/-- The explicit pencil determinant is exactly the quadratic used above. -/
theorem pencil_det_as_quadratic (a b : Symmetric2) (x : ℝ) :
    (a.subScaled b x).det =
      pencilCoeffA a b * x ^ 2 + pencilCoeffB a b * x + pencilCoeffC a b := by
  rw [Symmetric2.det_subScaled]
  dsimp [pencilCoeffA, pencilCoeffB, pencilCoeffC]
  ring

/-- The lower quadratic-formula value is a generalized pencil root. -/
theorem pencilRootLo_is_root
    (a b : Symmetric2)
    (ha : 0 < pencilCoeffA a b)
    (hD : 0 ≤ quadraticDiscriminant
      (pencilCoeffA a b) (pencilCoeffB a b) (pencilCoeffC a b)) :
    (a.subScaled b (pencilRootLo a b)).det = 0 := by
  rw [pencil_det_as_quadratic]
  exact quadraticRootLo_is_root _ _ _ ha hD

/-- The upper quadratic-formula value is a generalized pencil root. -/
theorem pencilRootHi_is_root
    (a b : Symmetric2)
    (ha : 0 < pencilCoeffA a b)
    (hD : 0 ≤ quadraticDiscriminant
      (pencilCoeffA a b) (pencilCoeffB a b) (pencilCoeffC a b)) :
    (a.subScaled b (pencilRootHi a b)).det = 0 := by
  rw [pencil_det_as_quadratic]
  exact quadraticRootHi_is_root _ _ _ ha hD

/-- The two generalized roots are ordered. -/
theorem pencilRootLo_le_hi
    (a b : Symmetric2) (ha : 0 < pencilCoeffA a b) :
    pencilRootLo a b ≤ pencilRootHi a b := by
  exact quadraticRootLo_le_hi _ _ _ ha

/--
Every Rayleigh quotient of a positive-metric 2-by-2 pencil lies between its
ordered generalized roots. This is the bespoke two-dimensional min-max bridge.
-/
theorem rayleigh_between_pencil_roots
    (a b : Symmetric2) (x y : ℝ)
    (hne : x ≠ 0 ∨ y ≠ 0)
    (hb : 0 < b.form x y)
    (ha : 0 < pencilCoeffA a b)
    (hD : 0 ≤ quadraticDiscriminant
      (pencilCoeffA a b) (pencilCoeffB a b) (pencilCoeffC a b)) :
    pencilRootLo a b ≤ a.form x y / b.form x y ∧
      a.form x y / b.form x y ≤ pencilRootHi a b := by
  have hdet := Symmetric2.rayleigh_det_nonpos a b x y hne hb
  have hp :
      pencilCoeffA a b * (a.form x y / b.form x y) ^ 2 +
        pencilCoeffB a b * (a.form x y / b.form x y) +
        pencilCoeffC a b ≤ 0 := by
    rw [← pencil_det_as_quadratic]
    exact hdet
  exact quadratic_nonpos_between_roots _ _ _ _ ha hD hp

end SpectralWitness
