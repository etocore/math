import SpectralWitness.TwoStateRawModel
import SpectralWitness.TwoStateCertificate
import SpectralWitness.VerifiedRank

namespace SpectralWitness
namespace TwoStateFeatures

/--
Conditional mathematical soundness for the two-channel raw-data path.

Starting from four observed/exact coefficient matrices, valid bilinear error
bounds, and the actual compression columns, the theorem constructs the block
Hankels and S = PᵀP. The verified metric margin implies that the hidden
compressed feature map is nonsingular; no separate hidden-rank hypothesis is
required. The exact model representation and input-error bounds remain
explicit hypotheses. This is not a theorem about Python execution or parsing.
-/
theorem two_channel_raw_certificate_sound
    (o : TwoStateFeatures)
    (x₁ x₂ xmax beta : ℝ)
    (obs0 obs1 obs2 obs3 ex0 ex1 ex2 ex3 : Symmetric2)
    (eps0 eps1 eps2 eps3 : ℝ)
    (nrm : ChannelVec → ℝ)
    (p q : LiftedVec)
    (w : QuadraticWitness)
    (hE0 : CoeffErrorBound obs0 ex0 eps0 nrm)
    (hE1 : CoeffErrorBound obs1 ex1 eps1 nrm)
    (hE2 : CoeffErrorBound obs2 ex2 eps2 nrm)
    (hE3 : CoeffErrorBound obs3 ex3 eps3 nrm)
    (hmetric : compressHankel ex0 ex1 ex2 p q = o.metric)
    (hsignal : compressHankel ex1 ex2 ex3 p q = o.signal x₁ x₂)
    (hx₁0 : 0 ≤ x₁)
    (horder : x₁ ≤ x₂)
    (hx₂max : x₂ ≤ xmax)
    (hxmax : 0 ≤ xmax)
    (hmargin : max (eps0 + eps1) (eps1 + eps2) < beta)
    (hsxx : 0 < (LiftedVec.gram p q).xx)
    (hsdet : 0 < (LiftedVec.gram p q).det)
    (hfloorxx : 0 <
      ((compressHankel obs0 obs1 obs2 p q).subScaled
        (LiftedVec.gram p q) beta).xx)
    (hfloordet : 0 <
      ((compressHankel obs0 obs1 obs2 p q).subScaled
        (LiftedVec.gram p q) beta).det)
    (hcheck : w.check = true)
    (hwa : (w.a : ℝ) = pencilCoeffA
      (compressHankel obs1 obs2 obs3 p q)
      (compressHankel obs0 obs1 obs2 p q))
    (hwb : (w.b : ℝ) = pencilCoeffB
      (compressHankel obs1 obs2 obs3 p q)
      (compressHankel obs0 obs1 obs2 p q))
    (hwc : (w.c : ℝ) = pencilCoeffC
      (compressHankel obs1 obs2 obs3 p q)
      (compressHankel obs0 obs1 obs2 p q)) :
    let eta0 := max (eps0 + eps1) (eps1 + eps2)
    let eta1 := max (eps1 + eps2) (eps2 + eps3)
    let radius := (eta1 + xmax * eta0) / beta
    let leftLo := (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ))
    let leftHi := (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightLo := (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightHi := (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ))
    leftLo - radius ≤ x₁ ∧ x₁ ≤ leftHi + radius ∧
      rightLo - radius ≤ x₂ ∧ x₂ ≤ rightHi + radius := by
  let eta0 := max (eps0 + eps1) (eps1 + eps2)
  let eta1 := max (eps1 + eps2) (eps2 + eps3)
  have heps0 : 0 ≤ eps0 := hE0.1
  have heps1 : 0 ≤ eps1 := hE1.1
  have heps2 : 0 ≤ eps2 := hE2.1
  have heps3 : 0 ≤ eps3 := hE3.1
  have heta0 : 0 ≤ eta0 := by
    dsimp [eta0]
    exact hankel_eta_nonneg eps0 eps1 eps2 heps0 heps1 heps2
  have heta1 : 0 ≤ eta1 := by
    dsimp [eta1]
    exact hankel_eta_nonneg eps1 eps2 eps3 heps1 heps2 heps3
  have hberrRaw := two_channel_compressed_error_bound
    obs0 obs1 obs2 ex0 ex1 ex2 eps0 eps1 eps2 nrm p q hE0 hE1 hE2
  have haerrRaw := two_channel_compressed_error_bound
    obs1 obs2 obs3 ex1 ex2 ex3 eps1 eps2 eps3 nrm p q hE1 hE2 hE3
  have hberr : ∀ u v : ℝ,
      |(compressHankel obs0 obs1 obs2 p q).form u v - o.metric.form u v| ≤
        eta0 * (LiftedVec.gram p q).form u v := by
    intro u v
    have h := hberrRaw u v
    rw [hmetric] at h
    exact h
  have hdet : o.det ≠ 0 :=
    det_ne_zero_of_verified_metric o (compressHankel obs0 obs1 obs2 p q)
      (LiftedVec.gram p q) beta eta0 hmargin
      hsxx hsdet hfloorxx hfloordet hberr
  have haerr : ∀ u v : ℝ,
      |(compressHankel obs1 obs2 obs3 p q).form u v -
        (o.signal x₁ x₂).form u v| ≤
        eta1 * (LiftedVec.gram p q).form u v := by
    intro u v
    have h := haerrRaw u v
    rw [hsignal] at h
    exact h
  dsimp only
  exact accepted_witness_encloses_hidden_states_metric
    o x₁ x₂ eta1 eta0 beta xmax
    (compressHankel obs1 obs2 obs3 p q)
    (compressHankel obs0 obs1 obs2 p q)
    (LiftedVec.gram p q) w
    hdet hx₁0 horder hx₂max heta1 heta0 hxmax
    (by simpa [eta0] using hmargin)
    hsxx hsdet hfloorxx hfloordet haerr hberr hcheck hwa hwb hwc

/--
Raw-data enclosure for C_r = x₁^r v₁v₁ᵀ + x₂^r v₂v₂ᵀ.

The exact compressed factorizations are proved from the moment definitions,
and nonsingularity is proved from the observed metric checks and valid error
bounds. Neither fact is assumed separately about the hidden feature map.
The coefficient/pencil identities for the rational witness are still explicit
hypotheses: correspondence with Python/JSON execution is not proved here.
-/
theorem two_state_moment_certificate_sound
    (x₁ x₂ xmax beta : ℝ)
    (v₁ v₂ : ChannelVec)
    (obs0 obs1 obs2 obs3 : Symmetric2)
    (eps0 eps1 eps2 eps3 : ℝ)
    (nrm : ChannelVec → ℝ)
    (p q : LiftedVec)
    (w : QuadraticWitness)
    (hE0 : CoeffErrorBound obs0 (twoStateC0 v₁ v₂) eps0 nrm)
    (hE1 : CoeffErrorBound obs1 (twoStateC1 x₁ x₂ v₁ v₂) eps1 nrm)
    (hE2 : CoeffErrorBound obs2 (twoStateC2 x₁ x₂ v₁ v₂) eps2 nrm)
    (hE3 : CoeffErrorBound obs3 (twoStateC3 x₁ x₂ v₁ v₂) eps3 nrm)
    (hx₁0 : 0 ≤ x₁)
    (horder : x₁ ≤ x₂)
    (hx₂max : x₂ ≤ xmax)
    (hxmax : 0 ≤ xmax)
    (hmargin : max (eps0 + eps1) (eps1 + eps2) < beta)
    (hsxx : 0 < (LiftedVec.gram p q).xx)
    (hsdet : 0 < (LiftedVec.gram p q).det)
    (hfloorxx : 0 <
      ((compressHankel obs0 obs1 obs2 p q).subScaled
        (LiftedVec.gram p q) beta).xx)
    (hfloordet : 0 <
      ((compressHankel obs0 obs1 obs2 p q).subScaled
        (LiftedVec.gram p q) beta).det)
    (hcheck : w.check = true)
    (hwa : (w.a : ℝ) = pencilCoeffA
      (compressHankel obs1 obs2 obs3 p q)
      (compressHankel obs0 obs1 obs2 p q))
    (hwb : (w.b : ℝ) = pencilCoeffB
      (compressHankel obs1 obs2 obs3 p q)
      (compressHankel obs0 obs1 obs2 p q))
    (hwc : (w.c : ℝ) = pencilCoeffC
      (compressHankel obs1 obs2 obs3 p q)
      (compressHankel obs0 obs1 obs2 p q)) :
    let eta0 := max (eps0 + eps1) (eps1 + eps2)
    let eta1 := max (eps1 + eps2) (eps2 + eps3)
    let radius := (eta1 + xmax * eta0) / beta
    let leftLo := (-(w.b : ℝ) - (w.hi : ℝ)) / (2 * (w.a : ℝ))
    let leftHi := (-(w.b : ℝ) - (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightLo := (-(w.b : ℝ) + (w.lo : ℝ)) / (2 * (w.a : ℝ))
    let rightHi := (-(w.b : ℝ) + (w.hi : ℝ)) / (2 * (w.a : ℝ))
    leftLo - radius ≤ x₁ ∧ x₁ ≤ leftHi + radius ∧
      rightLo - radius ≤ x₂ ∧ x₂ ≤ rightHi + radius := by
  exact two_channel_raw_certificate_sound
    (rawCompressedFeatures p q x₁ x₂ v₁ v₂)
    x₁ x₂ xmax beta
    obs0 obs1 obs2 obs3
    (twoStateC0 v₁ v₂)
    (twoStateC1 x₁ x₂ v₁ v₂)
    (twoStateC2 x₁ x₂ v₁ v₂)
    (twoStateC3 x₁ x₂ v₁ v₂)
    eps0 eps1 eps2 eps3 nrm p q w
    hE0 hE1 hE2 hE3
    (two_state_exact_compressed_metric p q x₁ x₂ v₁ v₂)
    (two_state_exact_compressed_signal p q x₁ x₂ v₁ v₂)
    hx₁0 horder hx₂max hxmax hmargin hsxx hsdet
    hfloorxx hfloordet hcheck hwa hwb hwc

end TwoStateFeatures
end SpectralWitness
