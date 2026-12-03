import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace SpectralWitness

/-- Three entries of a real symmetric 2-by-2 matrix. -/
structure Symmetric2 where
  xx : ℝ
  xy : ℝ
  yy : ℝ

/-- Symmetric matrices are equal when their three stored entries agree. -/
@[ext] theorem Symmetric2.ext {a b : Symmetric2}
    (hxx : a.xx = b.xx) (hxy : a.xy = b.xy) (hyy : a.yy = b.yy) : a = b := by
  cases a
  cases b
  cases hxx
  cases hxy
  cases hyy
  rfl

def Symmetric2.det (m : Symmetric2) : ℝ := m.xx * m.yy - m.xy ^ 2

def Symmetric2.form (m : Symmetric2) (x y : ℝ) : ℝ :=
  m.xx * x ^ 2 + 2 * m.xy * x * y + m.yy * y ^ 2

/-- The symmetric pencil entrywise: `A - t B`. -/
def Symmetric2.subScaled (a b : Symmetric2) (t : ℝ) : Symmetric2 where
  xx := a.xx - t * b.xx
  xy := a.xy - t * b.xy
  yy := a.yy - t * b.yy

/-- Quadratic forms respect the pencil subtraction. -/
theorem Symmetric2.form_subScaled (a b : Symmetric2) (t x y : ℝ) :
    (a.subScaled b t).form x y = a.form x y - t * b.form x y := by
  dsimp [Symmetric2.subScaled, Symmetric2.form]
  ring

/-- Soundness of the strict 2-by-2 Sylvester test over the reals. -/
theorem Symmetric2.sylvester_sound (m : Symmetric2)
    (ha : 0 < m.xx) (hd : 0 < m.det)
    (x y : ℝ) (hne : x ≠ 0 ∨ y ≠ 0) : 0 < m.form x y := by
  have hid : m.xx * m.form x y =
      (m.xx * x + m.xy * y) ^ 2 + m.det * y ^ 2 := by
    dsimp [Symmetric2.form, Symmetric2.det]
    ring
  by_cases hy : y = 0
  · have hx : x ≠ 0 := hne.resolve_right (fun hyne => hyne hy)
    simpa [Symmetric2.form, hy] using mul_pos ha (sq_pos_of_ne_zero hx)
  · have hpos : 0 < m.det * y ^ 2 := mul_pos hd (sq_pos_of_ne_zero hy)
    have hprod : 0 < m.xx * m.form x y := by
      rw [hid]
      exact add_pos_of_nonneg_of_pos (sq_nonneg _) hpos
    exact (mul_pos_iff_of_pos_left ha).mp hprod

/-- A strict Sylvester certificate also gives nonnegativity on every vector. -/
theorem Symmetric2.sylvester_nonneg (m : Symmetric2)
    (ha : 0 < m.xx) (hd : 0 < m.det)
    (x y : ℝ) : 0 ≤ m.form x y := by
  by_cases hzero : x = 0 ∧ y = 0
  · rcases hzero with ⟨hx, hy⟩
    simp [Symmetric2.form, hx, hy]
  · have hne : x ≠ 0 ∨ y ≠ 0 := not_and_or.mp hzero
    exact le_of_lt (Symmetric2.sylvester_sound m ha hd x y hne)

/--
The exact implication used by the executable checker: if `B - β S` passes the
strict 2-by-2 Sylvester test, then `B(y) ≥ β S(y)` for every direction.
-/
theorem Symmetric2.subScaled_floor
    (b s : Symmetric2) (beta : ℝ)
    (hxx : 0 < (b.subScaled s beta).xx)
    (hdet : 0 < (b.subScaled s beta).det)
    (x y : ℝ) :
    beta * s.form x y ≤ b.form x y := by
  have hnonneg := Symmetric2.sylvester_nonneg (b.subScaled s beta) hxx hdet x y
  rw [Symmetric2.form_subScaled] at hnonneg
  linarith

/-- The determinant of A - x B has the coefficients used by the checker. -/
theorem pencil_polynomial_identity (a b : Symmetric2) (x : ℝ) :
    (a.xx - x * b.xx) * (a.yy - x * b.yy) - (a.xy - x * b.xy) ^ 2 =
      b.det * x ^ 2 -
        (a.xx * b.yy + a.yy * b.xx - 2 * a.xy * b.xy) * x + a.det := by
  dsimp [Symmetric2.det]
  ring

/-- The determinant of the explicit pencil is the checker polynomial. -/
theorem Symmetric2.det_subScaled (a b : Symmetric2) (x : ℝ) :
    (a.subScaled b x).det =
      b.det * x ^ 2 -
        (a.xx * b.yy + a.yy * b.xx - 2 * a.xy * b.xy) * x + a.det := by
  dsimp [Symmetric2.subScaled, Symmetric2.det]
  exact pencil_polynomial_identity a b x

/--
A real symmetric 2-by-2 matrix with a nonzero isotropic direction cannot have
positive determinant.
-/
theorem Symmetric2.isotropic_det_nonpos
    (m : Symmetric2) (x y : ℝ)
    (hne : x ≠ 0 ∨ y ≠ 0)
    (hiso : m.form x y = 0) :
    m.det ≤ 0 := by
  by_cases hy : y = 0
  · have hx : x ≠ 0 := hne.resolve_right (fun h => h hy)
    have hprod : m.xx * x ^ 2 = 0 := by
      simpa [Symmetric2.form, hy] using hiso
    have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
    have hxx : m.xx = 0 := (mul_eq_zero.mp hprod).resolve_right hx2
    dsimp [Symmetric2.det]
    rw [hxx]
    nlinarith [sq_nonneg m.xy]
  · have hy2 : 0 < y ^ 2 := sq_pos_of_ne_zero hy
    have hid : m.det * y ^ 2 =
        m.xx * m.form x y - (m.xx * x + m.xy * y) ^ 2 := by
      dsimp [Symmetric2.det, Symmetric2.form]
      ring
    rw [hiso, mul_zero, zero_sub] at hid
    have hprod : m.det * y ^ 2 ≤ 0 := by
      rw [hid]
      exact neg_nonpos.mpr (sq_nonneg _)
    exact nonpos_of_mul_nonpos_left hprod hy2

/--
The determinant of `A - R B` is nonpositive at every Rayleigh quotient `R`
computed on a nonzero direction with positive metric energy.
-/
theorem Symmetric2.rayleigh_det_nonpos
    (a b : Symmetric2) (x y : ℝ)
    (hne : x ≠ 0 ∨ y ≠ 0)
    (hb : 0 < b.form x y) :
    (a.subScaled b (a.form x y / b.form x y)).det ≤ 0 := by
  have hiso :
      (a.subScaled b (a.form x y / b.form x y)).form x y = 0 := by
    rw [Symmetric2.form_subScaled]
    field_simp [ne_of_gt hb]
    ring
  exact Symmetric2.isotropic_det_nonpos
    (a.subScaled b (a.form x y / b.form x y)) x y hne hiso

/--
Every singular real symmetric 2-by-2 matrix has a nonzero isotropic direction.
The witness is explicit, so later root arguments do not depend on an eigensolver.
-/
theorem Symmetric2.singular_has_isotropic (m : Symmetric2) (hdet : m.det = 0) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧ m.form x y = 0 := by
  by_cases hrow : m.xx = 0 ∧ m.xy = 0
  · refine ⟨1, 0, ?_, ?_⟩
    · exact Or.inl one_ne_zero
    · rcases hrow with ⟨hxx, hxy⟩
      simp [Symmetric2.form, hxx, hxy]
  · refine ⟨m.xy, -m.xx, ?_, ?_⟩
    · by_contra hzero
      push Not at hzero
      apply hrow
      exact ⟨neg_eq_zero.mp hzero.2, hzero.1⟩
    · calc
        m.form m.xy (-m.xx) = m.xx * m.det := by
          dsimp [Symmetric2.form, Symmetric2.det]
          ring
        _ = 0 := by rw [hdet, mul_zero]

/--
A generalized pencil root is attained as a Rayleigh quotient on an explicit
nonzero direction, provided the metric is positive on nonzero directions.
-/
theorem Symmetric2.pencil_root_has_quotient
    (a b : Symmetric2) (lam : ℝ)
    (hroot : (a.subScaled b lam).det = 0)
    (hbpos : ∀ x y : ℝ, x ≠ 0 ∨ y ≠ 0 → 0 < b.form x y) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧ b.form x y > 0 ∧
      a.form x y / b.form x y = lam := by
  rcases (a.subScaled b lam).singular_has_isotropic hroot with
    ⟨x, y, hxy, hiso⟩
  have hb : 0 < b.form x y := hbpos x y hxy
  have hlin : a.form x y - lam * b.form x y = 0 := by
    simpa [Symmetric2.form_subScaled] using hiso
  refine ⟨x, y, hxy, hb, ?_⟩
  apply (div_eq_iff (ne_of_gt hb)).2
  linarith

end SpectralWitness
