import SpectralWitness.PencilRoots
import SpectralWitness.TwoStatePerturbation
import SpectralWitness.TwoStateRoot
import Mathlib.Tactic

namespace SpectralWitness
namespace TwoStateFeatures

private theorem pair_scale_pos (u v : ℝ) (h : u ≠ 0 ∨ v ≠ 0) :
    0 < u ^ 2 + v ^ 2 := by
  rcases h with hu | hv
  · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hu) (sq_nonneg _)
  · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hv)

/--
Reference-form version of ordered noisy-root pairing. The same positive scale
controls the noisy metric floor and both form-error budgets. For the executable
checker this scale is the compressed reference metric `PᵀP`.
-/
theorem ordered_noisy_roots_pair_with_states_scale
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax : ℝ)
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
    (hpencil : 0 < pencilCoeffA ahat bhat)
    (hD : 0 ≤ quadraticDiscriminant
      (pencilCoeffA ahat bhat)
      (pencilCoeffB ahat bhat)
      (pencilCoeffC ahat bhat)) :
    let radius := (eta1 + xmax * eta0) / beta
    x₁ - radius ≤ pencilRootLo ahat bhat ∧
    pencilRootLo ahat bhat ≤ x₁ + radius ∧
    x₂ - radius ≤ pencilRootHi ahat bhat ∧
    pencilRootHi ahat bhat ≤ x₂ + radius := by
  let radius := (eta1 + xmax * eta0) / beta
  have hloRoot := pencilRootLo_is_root ahat bhat hpencil hD
  have hhiRoot := pencilRootHi_is_root ahat bhat hpencil hD
  have hloHull := noisy_root_in_expanded_hull_scale
    o x₁ x₂ eta1 eta0 beta xmax (pencilRootLo ahat bhat)
    ahat bhat scale hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    hscale hfloor haerr hberr hloRoot
  have hhiHull := noisy_root_in_expanded_hull_scale
    o x₁ x₂ eta1 eta0 beta xmax (pencilRootHi ahat bhat)
    ahat bhat scale hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    hscale hfloor haerr hberr hhiRoot

  have hdir1 := state1_direction_nonzero o hdet
  have hs1 : 0 < scale o.s (-o.q) := hscale o.s (-o.q) hdir1
  have hb1 : 0 < bhat.form o.s (-o.q) := by
    have hbs : 0 < beta * scale o.s (-o.q) := mul_pos hbeta hs1
    exact lt_of_lt_of_le hbs (hfloor o.s (-o.q))
  have hq1 := rayleigh_quotient_perturbation
    (ahat.form o.s (-o.q)) (bhat.form o.s (-o.q))
    ((o.signal x₁ x₂).form o.s (-o.q)) (o.metric.form o.s (-o.q))
    x₁ eta1 eta0 beta xmax (scale o.s (-o.q))
    hs1 hbeta (hfloor o.s (-o.q)) (haerr o.s (-o.q))
    (hberr o.s (-o.q))
    (by rw [state1_signal_form, state1_metric_form])
    hx₁0 (le_trans horder hx₂max) heta1 heta0 hxmax
  have hbetween1 := rayleigh_between_pencil_roots
    ahat bhat o.s (-o.q) hdir1 hb1 hpencil hD
  have hq1upper : ahat.form o.s (-o.q) / bhat.form o.s (-o.q) ≤ x₁ + radius := by
    dsimp [radius]
    linarith [(abs_le.mp hq1).2]
  have hloUpper : pencilRootLo ahat bhat ≤ x₁ + radius :=
    le_trans hbetween1.1 hq1upper

  have hdir2 := state2_direction_nonzero o hdet
  have hs2 : 0 < scale (-o.r) o.p := hscale (-o.r) o.p hdir2
  have hb2 : 0 < bhat.form (-o.r) o.p := by
    have hbs : 0 < beta * scale (-o.r) o.p := mul_pos hbeta hs2
    exact lt_of_lt_of_le hbs (hfloor (-o.r) o.p)
  have hq2 := rayleigh_quotient_perturbation
    (ahat.form (-o.r) o.p) (bhat.form (-o.r) o.p)
    ((o.signal x₁ x₂).form (-o.r) o.p) (o.metric.form (-o.r) o.p)
    x₂ eta1 eta0 beta xmax (scale (-o.r) o.p)
    hs2 hbeta (hfloor (-o.r) o.p) (haerr (-o.r) o.p)
    (hberr (-o.r) o.p)
    (by rw [state2_signal_form, state2_metric_form])
    (le_trans hx₁0 horder) hx₂max heta1 heta0 hxmax
  have hbetween2 := rayleigh_between_pencil_roots
    ahat bhat (-o.r) o.p hdir2 hb2 hpencil hD
  have hq2lower : x₂ - radius ≤ ahat.form (-o.r) o.p / bhat.form (-o.r) o.p := by
    dsimp [radius]
    linarith [(abs_le.mp hq2).1]
  have hhiLower : x₂ - radius ≤ pencilRootHi ahat bhat :=
    le_trans hq2lower hbetween2.2

  dsimp [radius] at hloHull hhiHull ⊢
  exact ⟨hloHull.1, hloUpper, hhiLower, hhiHull.2⟩

/-- Euclidean specialization retained for the first formal milestone. -/
theorem ordered_noisy_roots_pair_with_states
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax : ℝ)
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
    (hpencil : 0 < pencilCoeffA ahat bhat)
    (hD : 0 ≤ quadraticDiscriminant
      (pencilCoeffA ahat bhat)
      (pencilCoeffB ahat bhat)
      (pencilCoeffC ahat bhat)) :
    let radius := (eta1 + xmax * eta0) / beta
    x₁ - radius ≤ pencilRootLo ahat bhat ∧
    pencilRootLo ahat bhat ≤ x₁ + radius ∧
    x₂ - radius ≤ pencilRootHi ahat bhat ∧
    pencilRootHi ahat bhat ≤ x₂ + radius := by
  exact ordered_noisy_roots_pair_with_states_scale
    o x₁ x₂ eta1 eta0 beta xmax ahat bhat
    (fun u v => u ^ 2 + v ^ 2)
    hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    pair_scale_pos hfloor haerr hberr hpencil hD

end TwoStateFeatures
end SpectralWitness
