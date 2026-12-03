import SpectralWitness.QuadraticWitnessRoots
import SpectralWitness.TwoStatePairing
import Mathlib.Tactic

namespace SpectralWitness
namespace TwoStateFeatures

/--
Certificate-level two-state enclosure theorem with an arbitrary positive
reference quadratic scale. This matches the executable checker when
`scale u v = (PᵀP).form u v`.
-/
theorem accepted_witness_encloses_hidden_states_scale
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax : ℝ)
    (ahat bhat : Symmetric2)
    (scale : ℝ → ℝ → ℝ)
    (w : QuadraticWitness)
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
    (hcheck : w.check = true)
    (hwa : (w.a : ℝ) = pencilCoeffA ahat bhat)
    (hwb : (w.b : ℝ) = pencilCoeffB ahat bhat)
    (hwc : (w.c : ℝ) = pencilCoeffC ahat bhat) :
    let radius := (eta1 + xmax * eta0) / beta
    let leftLo := (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ))
    let leftHi := (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightLo := (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightHi := (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ))
    leftLo - radius ≤ x₁ ∧ x₁ ≤ leftHi + radius ∧
      rightLo - radius ≤ x₂ ∧ x₂ ≤ rightHi + radius := by
  have hv : w.Valid := of_decide_eq_true hcheck
  have hwaPos : 0 < (w.a : ℝ) := by exact_mod_cast hv.1
  have hpencil : 0 < pencilCoeffA ahat bhat := by
    rw [← hwa]
    exact hwaPos
  have hdiscW : 0 ≤ quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) := by
    have hl : (w.lo : ℝ) ^ 2 ≤
        quadraticDiscriminant (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) := by
      dsimp [quadraticDiscriminant]
      exact_mod_cast hv.2.2.2.1
    exact le_trans (sq_nonneg (w.lo : ℝ)) hl
  have hdisc : 0 ≤ quadraticDiscriminant
      (pencilCoeffA ahat bhat) (pencilCoeffB ahat bhat) (pencilCoeffC ahat bhat) := by
    rw [← hwa, ← hwb, ← hwc]
    exact hdiscW
  have hpair := ordered_noisy_roots_pair_with_states_scale
    o x₁ x₂ eta1 eta0 beta xmax ahat bhat scale
    hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    hscale hfloor haerr hberr hpencil hdisc
  have hloW := QuadraticWitness.lower_root_enclosure w hcheck
  have hhiW := QuadraticWitness.upper_root_enclosure w hcheck
  have hloEq :
      pencilRootLo ahat bhat = quadraticRootLo (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) := by
    dsimp [pencilRootLo]
    rw [← hwa, ← hwb, ← hwc]
  have hhiEq :
      pencilRootHi ahat bhat = quadraticRootHi (w.a : ℝ) (w.b : ℝ) (w.c : ℝ) := by
    dsimp [pencilRootHi]
    rw [← hwa, ← hwb, ← hwc]
  let radius := (eta1 + xmax * eta0) / beta
  let leftLo := (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ))
  let leftHi := (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))
  let rightLo := (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ))
  let rightHi := (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ))
  dsimp only at hpair
  have hloLower : leftLo ≤ pencilRootLo ahat bhat := by
    dsimp [leftLo]
    rw [hloEq]
    exact hloW.1
  have hloUpper : pencilRootLo ahat bhat ≤ leftHi := by
    dsimp [leftHi]
    rw [hloEq]
    exact hloW.2
  have hhiLower : rightLo ≤ pencilRootHi ahat bhat := by
    dsimp [rightLo]
    rw [hhiEq]
    exact hhiW.1
  have hhiUpper : pencilRootHi ahat bhat ≤ rightHi := by
    dsimp [rightHi]
    rw [hhiEq]
    exact hhiW.2
  dsimp [radius, leftLo, leftHi, rightLo, rightHi] at ⊢
  constructor
  · linarith [hloLower, hpair.1]
  constructor
  · linarith [hloUpper, hpair.2.1]
  constructor
  · linarith [hhiLower, hpair.2.2.1]
  · linarith [hhiUpper, hpair.2.2.2]

/--
Checker-shaped compressed certificate theorem.

The executable verifies strict Sylvester predicates for the reference metric
`S` and for `B - βS`, plus `β > η₀`. Those exact predicates imply the positive
reference scale and metric-floor hypotheses required by the theorem above.
The remaining unformalized bridge is deriving `haerr` and `hberr` from raw
coefficient-matrix operator-norm budgets and the compression basis.
-/
theorem accepted_witness_encloses_hidden_states_metric
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax : ℝ)
    (ahat bhat sref : Symmetric2)
    (w : QuadraticWitness)
    (hdet : o.det ≠ 0)
    (hx₁0 : 0 ≤ x₁)
    (horder : x₁ ≤ x₂)
    (hx₂max : x₂ ≤ xmax)
    (heta1 : 0 ≤ eta1)
    (heta0 : 0 ≤ eta0)
    (hxmax : 0 ≤ xmax)
    (hmargin : eta0 < beta)
    (hsxx : 0 < sref.xx)
    (hsdet : 0 < sref.det)
    (hfloorxx : 0 < (bhat.subScaled sref beta).xx)
    (hfloordet : 0 < (bhat.subScaled sref beta).det)
    (haerr : ∀ u v : ℝ,
      |ahat.form u v - (o.signal x₁ x₂).form u v|
        ≤ eta1 * sref.form u v)
    (hberr : ∀ u v : ℝ,
      |bhat.form u v - o.metric.form u v|
        ≤ eta0 * sref.form u v)
    (hcheck : w.check = true)
    (hwa : (w.a : ℝ) = pencilCoeffA ahat bhat)
    (hwb : (w.b : ℝ) = pencilCoeffB ahat bhat)
    (hwc : (w.c : ℝ) = pencilCoeffC ahat bhat) :
    let radius := (eta1 + xmax * eta0) / beta
    let leftLo := (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ))
    let leftHi := (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightLo := (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightHi := (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ))
    leftLo - radius ≤ x₁ ∧ x₁ ≤ leftHi + radius ∧
      rightLo - radius ≤ x₂ ∧ x₂ ≤ rightHi + radius := by
  have hbeta : 0 < beta := lt_of_le_of_lt heta0 hmargin
  have hscale : ∀ u v : ℝ, u ≠ 0 ∨ v ≠ 0 → 0 < sref.form u v := by
    intro u v huv
    exact Symmetric2.sylvester_sound sref hsxx hsdet u v huv
  have hfloor : ∀ u v : ℝ, beta * sref.form u v ≤ bhat.form u v := by
    intro u v
    exact Symmetric2.subScaled_floor bhat sref beta hfloorxx hfloordet u v
  exact accepted_witness_encloses_hidden_states_scale
    o x₁ x₂ eta1 eta0 beta xmax ahat bhat sref.form w
    hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    hscale hfloor haerr hberr hcheck hwa hwb hwc

/-- Euclidean specialization retained for compatibility. -/
theorem accepted_witness_encloses_hidden_states
    (o : TwoStateFeatures)
    (x₁ x₂ eta1 eta0 beta xmax : ℝ)
    (ahat bhat : Symmetric2)
    (w : QuadraticWitness)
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
    (hcheck : w.check = true)
    (hwa : (w.a : ℝ) = pencilCoeffA ahat bhat)
    (hwb : (w.b : ℝ) = pencilCoeffB ahat bhat)
    (hwc : (w.c : ℝ) = pencilCoeffC ahat bhat) :
    let radius := (eta1 + xmax * eta0) / beta
    let leftLo := (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ))
    let leftHi := (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightLo := (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightHi := (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ))
    leftLo - radius ≤ x₁ ∧ x₁ ≤ leftHi + radius ∧
      rightLo - radius ≤ x₂ ∧ x₂ ≤ rightHi + radius := by
  exact accepted_witness_encloses_hidden_states_scale
    o x₁ x₂ eta1 eta0 beta xmax ahat bhat
    (fun u v => u ^ 2 + v ^ 2) w
    hdet hbeta hx₁0 horder hx₂max heta1 heta0 hxmax
    (by
      intro u v huv
      rcases huv with hu | hv
      · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hu) (sq_nonneg _)
      · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hv))
    hfloor haerr hberr hcheck hwa hwb hwc

end TwoStateFeatures
end SpectralWitness
