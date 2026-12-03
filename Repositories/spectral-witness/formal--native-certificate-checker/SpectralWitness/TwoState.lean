import SpectralWitness.Symmetric2
import Mathlib.Tactic

namespace SpectralWitness

/--
A two-state compressed feature map. Its columns are the two state feature
vectors. Writing the entries explicitly keeps the first model theorem small
and independent of a general matrix library API.
-/
structure TwoStateFeatures where
  p : ℝ
  q : ℝ
  r : ℝ
  s : ℝ

namespace TwoStateFeatures

/-- Determinant of the 2-by-2 feature matrix `[[p,q],[r,s]]`. -/
def det (o : TwoStateFeatures) : ℝ := o.p * o.s - o.q * o.r

/-- Exact metric `B = O Oᵀ`. -/
def metric (o : TwoStateFeatures) : Symmetric2 where
  xx := o.p ^ 2 + o.q ^ 2
  xy := o.p * o.r + o.q * o.s
  yy := o.r ^ 2 + o.s ^ 2

/-- Exact signal form `A = O diag(x₁,x₂) Oᵀ`. -/
def signal (o : TwoStateFeatures) (x₁ x₂ : ℝ) : Symmetric2 where
  xx := x₁ * o.p ^ 2 + x₂ * o.q ^ 2
  xy := x₁ * o.p * o.r + x₂ * o.q * o.s
  yy := x₁ * o.r ^ 2 + x₂ * o.s ^ 2

/-- The metric determinant is the square of the feature determinant. -/
theorem metric_det (o : TwoStateFeatures) :
    o.metric.det = o.det ^ 2 := by
  dsimp [metric, det, Symmetric2.det]
  ring

/--
The exact two-state pencil factors completely. This is the model-to-pencil
bridge: when the feature map is nonsingular, the only real roots of
`det(A - x B)` are the two hidden spectral values.
-/
theorem pencil_factorization (o : TwoStateFeatures) (x₁ x₂ x : ℝ) :
    (o.signal x₁ x₂).det
      - ((o.signal x₁ x₂).xx * o.metric.yy
          + (o.signal x₁ x₂).yy * o.metric.xx
          - 2 * (o.signal x₁ x₂).xy * o.metric.xy) * x
      + o.metric.det * x ^ 2
      = o.det ^ 2 * (x₁ - x) * (x₂ - x) := by
  dsimp [signal, metric, det, Symmetric2.det]
  ring

/-- A nonsingular two-state feature map gives a strictly positive metric determinant. -/
theorem metric_det_pos (o : TwoStateFeatures) (hdet : o.det ≠ 0) :
    0 < o.metric.det := by
  rw [metric_det]
  exact sq_pos_of_ne_zero hdet

/-- A nonsingular feature map also gives a positive first leading principal minor. -/
theorem metric_xx_pos (o : TwoStateFeatures) (hdet : o.det ≠ 0) :
    0 < o.metric.xx := by
  have hnot : ¬ (o.p = 0 ∧ o.q = 0) := by
    intro hpq
    rcases hpq with ⟨hp, hq⟩
    apply hdet
    simp [det, hp, hq]
  dsimp [metric]
  rcases not_and_or.mp hnot with hp | hq
  · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hp) (sq_nonneg _)
  · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hq)

/-- Hence the exact metric is positive on every nonzero vector. -/
theorem metric_positive (o : TwoStateFeatures) (hdet : o.det ≠ 0)
    (u v : ℝ) (huv : u ≠ 0 ∨ v ≠ 0) :
    0 < o.metric.form u v :=
  Symmetric2.sylvester_sound o.metric (metric_xx_pos o hdet)
    (metric_det_pos o hdet) u v huv

/-- Exact metric energy decomposes into squared state coordinates. -/
theorem metric_form_decomposition (o : TwoStateFeatures) (u v : ℝ) :
    o.metric.form u v =
      (o.p * u + o.r * v) ^ 2 + (o.q * u + o.s * v) ^ 2 := by
  dsimp [metric, Symmetric2.form]
  ring

/-- Exact signal energy is the same decomposition weighted by the hidden spectrum. -/
theorem signal_form_decomposition (o : TwoStateFeatures) (x₁ x₂ u v : ℝ) :
    (o.signal x₁ x₂).form u v =
      x₁ * (o.p * u + o.r * v) ^ 2 +
      x₂ * (o.q * u + o.s * v) ^ 2 := by
  dsimp [signal, Symmetric2.form]
  ring

/--
Every exact Rayleigh quotient is a weighted average of the two hidden values.
This is the range statement needed to control noisy pencil roots without a
black-box spectral theorem.
-/
theorem exact_rayleigh_between
    (o : TwoStateFeatures) (x₁ x₂ u v : ℝ)
    (hdet : o.det ≠ 0)
    (huv : u ≠ 0 ∨ v ≠ 0)
    (horder : x₁ ≤ x₂) :
    x₁ ≤ (o.signal x₁ x₂).form u v / o.metric.form u v ∧
      (o.signal x₁ x₂).form u v / o.metric.form u v ≤ x₂ := by
  have hB : 0 < o.metric.form u v := metric_positive o hdet u v huv
  have hlow : x₁ * o.metric.form u v ≤ (o.signal x₁ x₂).form u v := by
    rw [metric_form_decomposition, signal_form_decomposition]
    nlinarith [sq_nonneg (o.p * u + o.r * v),
      sq_nonneg (o.q * u + o.s * v)]
  have hupp : (o.signal x₁ x₂).form u v ≤ x₂ * o.metric.form u v := by
    rw [metric_form_decomposition, signal_form_decomposition]
    nlinarith [sq_nonneg (o.p * u + o.r * v),
      sq_nonneg (o.q * u + o.s * v)]
  constructor
  · exact (le_div_iff₀ hB).2 hlow
  · exact (div_le_iff₀ hB).2 hupp

/--
The unnormalised dual direction `(s,-q)` isolates state 1. Its exact metric
energy is `det(O)^2`.
-/
theorem state1_metric_form (o : TwoStateFeatures) :
    o.metric.form o.s (-o.q) = o.det ^ 2 := by
  dsimp [metric, det, Symmetric2.form]
  ring

/-- The same direction has exact signal energy `x₁ det(O)^2`. -/
theorem state1_signal_form (o : TwoStateFeatures) (x₁ x₂ : ℝ) :
    (o.signal x₁ x₂).form o.s (-o.q) = x₁ * o.det ^ 2 := by
  dsimp [signal, det, Symmetric2.form]
  ring

/-- The unnormalised dual direction `(-r,p)` isolates state 2. -/
theorem state2_metric_form (o : TwoStateFeatures) :
    o.metric.form (-o.r) o.p = o.det ^ 2 := by
  dsimp [metric, det, Symmetric2.form]
  ring

/-- The second dual direction has exact signal energy `x₂ det(O)^2`. -/
theorem state2_signal_form (o : TwoStateFeatures) (x₁ x₂ : ℝ) :
    (o.signal x₁ x₂).form (-o.r) o.p = x₂ * o.det ^ 2 := by
  dsimp [signal, det, Symmetric2.form]
  ring

/-- A nonsingular feature matrix makes the first dual direction nonzero. -/
theorem state1_direction_nonzero (o : TwoStateFeatures) (hdet : o.det ≠ 0) :
    o.s ≠ 0 ∨ -o.q ≠ 0 := by
  by_contra h
  push Not at h
  rcases h with ⟨hs, hq⟩
  have hq0 : o.q = 0 := neg_eq_zero.mp hq
  apply hdet
  simp [det, hs, hq0]

/-- A nonsingular feature matrix makes the second dual direction nonzero. -/
theorem state2_direction_nonzero (o : TwoStateFeatures) (hdet : o.det ≠ 0) :
    -o.r ≠ 0 ∨ o.p ≠ 0 := by
  by_contra h
  push Not at h
  rcases h with ⟨hr, hp⟩
  have hr0 : o.r = 0 := neg_eq_zero.mp hr
  apply hdet
  simp [det, hr0, hp]

/--
If the feature map is nonsingular, a real root of the exact pencil polynomial
must equal one of the two hidden spectral values.
-/
theorem exact_pencil_root (o : TwoStateFeatures) (x₁ x₂ x : ℝ)
    (hdet : o.det ≠ 0)
    (hroot :
      (o.signal x₁ x₂).det
        - ((o.signal x₁ x₂).xx * o.metric.yy
          + (o.signal x₁ x₂).yy * o.metric.xx
          - 2 * (o.signal x₁ x₂).xy * o.metric.xy) * x
        + o.metric.det * x ^ 2 = 0) :
    x = x₁ ∨ x = x₂ := by
  have hfac := pencil_factorization o x₁ x₂ x
  have hz : o.det ^ 2 * (x₁ - x) * (x₂ - x) = 0 := by
    linarith
  rcases mul_eq_zero.mp hz with hleft | h2
  · rcases mul_eq_zero.mp hleft with hsq | h1
    · exact False.elim (hdet (sq_eq_zero_iff.mp hsq))
    · left
      linarith
  · right
    linarith

end TwoStateFeatures

end SpectralWitness
