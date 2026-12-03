import SpectralWitness.TwoState
import SpectralWitness.Perturbation
import SpectralWitness.Symmetric2
import Mathlib.Tactic

namespace SpectralWitness
namespace TwoStateFeatures

private theorem euclidean_scale_pos (u v : ℝ) (h : u ≠ 0 ∨ v ≠ 0) :
    0 < u ^ 2 + v ^ 2 := by
  rcases h with hu | hv
  · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hu) (sq_nonneg _)
  · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hv)

/--
Reference-form version of the noisy-root perturbation theorem.

The common scale can be any positive quadratic form on nonzero directions.
For the executable checker this scale is `y ↦ yᵀ (PᵀP) y`, not necessarily
Euclidean length. This formulation is therefore the bridge needed for raw
compression certificates.
-/
theorem noisy_root_in_expanded_hull_scale
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax lam : ℝ)
    (ahat bhat : Symmetric2)
    (scale : ℝ → ℝ → ℝ)
    (hdet : o.det ≠ 0)
    (hbeta : 0 < beta)
    (hx₁0 : 0 ≤ x₁)
    (horder : x₁ ≤ x₂)
    (hx₂max : x₂ ≤ xmax)
    (heta1 : 0 ≤ eta1)
    (heta0 : 0 ≤ eta0)
    (hxmax : 0 ≤ xmax)
    (hscale : ∀ u v : ℝ, u ≠ 0 ∨ v ≠ 0 → 0 < scale u v)
    (hfloor : ∀ u v : ℝ,
      beta * scale u v ≤ bhat.form u v)
    (haerr : ∀ u v : ℝ,
      |ahat.form u v - (o.signal x₁ x₂).form u v|
        ≤ eta1 * scale u v)
    (hberr : ∀ u v : ℝ,
      |bhat.form u v - o.metric.form u v|
        ≤ eta0 * scale u v)
    (hroot : (ahat.subScaled bhat lam).det = 0) :
    x₁ - (eta1 + xmax * eta0) / beta ≤ lam ∧
      lam ≤ x₂ + (eta1 + xmax * eta0) / beta := by
  have hbpos : ∀ u v : ℝ, u ≠ 0 ∨ v ≠ 0 → 0 < bhat.form u v := by
    intro u v huv
    have hs : 0 < scale u v := hscale u v huv
    have hbs : 0 < beta * scale u v := mul_pos hbeta hs
    exact lt_of_lt_of_le hbs (hfloor u v)
  rcases Symmetric2.pencil_root_has_quotient ahat bhat lam hroot hbpos with
    ⟨u, v, huv, hbhat, hqhat⟩
  have hs : 0 < scale u v := hscale u v huv
  have hbex : 0 < o.metric.form u v := metric_positive o hdet u v huv
  have hrange := exact_rayleigh_between o x₁ x₂ u v hdet huv horder
  let qex : ℝ := (o.signal x₁ x₂).form u v / o.metric.form u v
  have hq0 : 0 ≤ qex := by
    dsimp [qex]
    exact le_trans hx₁0 hrange.1
  have hqx : qex ≤ xmax := by
    dsimp [qex]
    exact le_trans hrange.2 hx₂max
  have hqdef : (o.signal x₁ x₂).form u v = qex * o.metric.form u v := by
    dsimp [qex]
    field_simp [ne_of_gt hbex]
  have hpert := rayleigh_quotient_perturbation
      (ahat.form u v) (bhat.form u v)
      ((o.signal x₁ x₂).form u v) (o.metric.form u v)
      qex eta1 eta0 beta xmax (scale u v)
      hs hbeta (hfloor u v) (haerr u v) (hberr u v)
      hqdef hq0 hqx heta1 heta0 hxmax
  have hlam : |lam - qex| ≤ (eta1 + xmax * eta0) / beta := by
    rw [← hqhat]
    exact hpert
  have habs := abs_le.mp hlam
  have hq_low : x₁ ≤ qex := by
    dsimp [qex]
    exact hrange.1
  have hq_high : qex ≤ x₂ := by
    dsimp [qex]
    exact hrange.2
  constructor
  · linarith [habs.1, hq_low]
  · linarith [habs.2, hq_high]

/--
Euclidean specialization retained for compatibility with the first formal
milestone. The executable checker uses the more general theorem above.
-/
theorem noisy_root_in_expanded_hull
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax lam : ℝ)
    (ahat bhat : Symmetric2)
    (hdet : o.det ≠ 0)
    (hbeta : 0 < beta)
    (hx₁0 : 0 ≤ x₁)
    (horder : x₁ ≤ x₂)
    (hx₂max : x₂ ≤ xmax)
    (heta1 : 0 ≤ eta1)
    (heta0 : 0 ≤ eta0)
    (hxmax : 0 ≤ xmax)
    (hfloor : ∀ u v : ℝ,
      beta * (u ^ 2 + v ^ 2) ≤ bhat.form u v)
    (haerr : ∀ u v : ℝ,
      |ahat.form u v - (o.signal x₁ x₂).form u v|
        ≤ eta1 * (u ^ 2 + v ^ 2))
    (hberr : ∀ u v : ℝ,
      |bhat.form u v - o.metric.form u v|
        ≤ eta0 * (u ^ 2 + v ^ 2))
    (hroot : (ahat.subScaled bhat lam).det = 0) :
    x₁ - (eta1 + xmax * eta0) / beta ≤ lam ∧
      lam ≤ x₂ + (eta1 + xmax * eta0) / beta := by
  exact noisy_root_in_expanded_hull_scale
    o x₁ x₂ eta1 eta0 beta xmax lam ahat bhat
    (fun u v => u ^ 2 + v ^ 2)
    hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    euclidean_scale_pos hfloor haerr hberr hroot

end TwoStateFeatures
end SpectralWitness
