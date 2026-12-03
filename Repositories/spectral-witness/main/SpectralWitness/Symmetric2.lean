import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace SpectralWitness

/-- Three entries of a real symmetric 2-by-2 matrix. -/
structure Symmetric2 where
  xx : ℝ
  xy : ℝ
  yy : ℝ

def Symmetric2.det (m : Symmetric2) : ℝ := m.xx * m.yy - m.xy ^ 2

def Symmetric2.form (m : Symmetric2) (x y : ℝ) : ℝ :=
  m.xx * x ^ 2 + 2 * m.xy * x * y + m.yy * y ^ 2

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

/-- The determinant of A - x B has the coefficients used by the checker. -/
theorem pencil_polynomial_identity (a b : Symmetric2) (x : ℝ) :
    (a.xx - x * b.xx) * (a.yy - x * b.yy) - (a.xy - x * b.xy) ^ 2 =
      b.det * x ^ 2 -
        (a.xx * b.yy + a.yy * b.xx - 2 * a.xy * b.xy) * x + a.det := by
  dsimp [Symmetric2.det]
  ring

end SpectralWitness
