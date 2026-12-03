import SpectralWitness.TwoChannelCertificate

namespace SpectralWitness
namespace RawCertificateExamples

/-- These observations match the JSON demo; all four budgets below are nonzero. -/
def obs0 : Symmetric2 := ⟨1, 0, 1⟩
noncomputable def obs1 : Symmetric2 := ⟨1 / 4, 0, 3 / 4⟩
noncomputable def obs2 : Symmetric2 := ⟨1 / 16, 0, 9 / 16⟩
noncomputable def obs3 : Symmetric2 := ⟨1 / 64, 0, 27 / 64⟩

/-- Nonorthogonal compression columns: S = [[1,1],[1,5]], not the identity. -/
def basisP : LiftedVec := ⟨⟨1, 0⟩, ⟨0, 0⟩⟩
def basisQ : LiftedVec := ⟨⟨1, 2⟩, ⟨0, 0⟩⟩

/-- det(A - t B) = 4 t² - 4 t + 3/4; its discriminant is exactly 4. -/
def witness : QuadraticWitness where
  a := 4
  b := -4
  c := 3 / 4
  lo := 2
  hi := 2

theorem witness_checked : witness.check = true := by
  norm_num [QuadraticWitness.check, QuadraticWitness.Valid, witness]

/--
A full raw-data replay: the hidden masses and residues are arbitrary here.
Every compatible ordered model is enclosed; their values are not supplied to
prove the numerical checks. In particular no hidden determinant is assumed.
This is a theorem about the stated constants, not about parsing a JSON file.
-/
theorem sheared_demo_encloses_compatible_states
    (x₁ x₂ : ℝ) (v₁ v₂ : ChannelVec) (nrm : ChannelVec → ℝ)
    (hE0 : CoeffErrorBound obs0 (twoStateC0 v₁ v₂) (1 / 10000) nrm)
    (hE1 : CoeffErrorBound obs1 (twoStateC1 x₁ x₂ v₁ v₂) (1 / 10000) nrm)
    (hE2 : CoeffErrorBound obs2 (twoStateC2 x₁ x₂ v₁ v₂) (1 / 10000) nrm)
    (hE3 : CoeffErrorBound obs3 (twoStateC3 x₁ x₂ v₁ v₂) (1 / 10000) nrm)
    (hx₁ : 0 ≤ x₁) (horder : x₁ ≤ x₂) (hx₂ : x₂ ≤ 1) :
    623 / 2500 ≤ x₁ ∧ x₁ ≤ 627 / 2500 ∧
      1873 / 2500 ≤ x₂ ∧ x₂ ≤ 1877 / 2500 := by
  have h := TwoStateFeatures.two_state_moment_certificate_sound
    x₁ x₂ 1 (1 / 2) v₁ v₂ obs0 obs1 obs2 obs3
    (1 / 10000) (1 / 10000) (1 / 10000) (1 / 10000)
    nrm basisP basisQ witness hE0 hE1 hE2 hE3 hx₁ horder hx₂
    (by norm_num)
    (by norm_num)
    (by norm_num [LiftedVec.gram, LiftedVec.inner, ChannelVec.inner, basisP, basisQ])
    (by norm_num [LiftedVec.gram, LiftedVec.inner, ChannelVec.inner,
      basisP, basisQ, Symmetric2.det])
    (by norm_num [compressHankel, hankelBilin, Symmetric2.bilin,
      Symmetric2.subScaled, LiftedVec.gram, LiftedVec.inner, ChannelVec.inner,
      basisP, basisQ, obs0, obs1, obs2])
    (by norm_num [compressHankel, hankelBilin, Symmetric2.bilin,
      Symmetric2.subScaled, Symmetric2.det, LiftedVec.gram, LiftedVec.inner,
      ChannelVec.inner, basisP, basisQ, obs0, obs1, obs2])
    witness_checked
    (by norm_num [witness, pencilCoeffA, compressHankel, hankelBilin,
      Symmetric2.bilin, Symmetric2.det, basisP, basisQ, obs0, obs1, obs2])
    (by norm_num [witness, pencilCoeffB, compressHankel, hankelBilin,
      Symmetric2.bilin, basisP, basisQ, obs0, obs1, obs2, obs3])
    (by norm_num [witness, pencilCoeffC, compressHankel, hankelBilin,
      Symmetric2.bilin, Symmetric2.det, basisP, basisQ, obs1, obs2, obs3])
  norm_num [witness] at h
  exact h

/-- The observations really do have a positive two-state representation. -/
theorem demo_model_exists :
    ∃ v₁ v₂ : ChannelVec,
      twoStateC0 v₁ v₂ = obs0 ∧
      twoStateC1 (1 / 4) (3 / 4) v₁ v₂ = obs1 ∧
      twoStateC2 (1 / 4) (3 / 4) v₁ v₂ = obs2 ∧
      twoStateC3 (1 / 4) (3 / 4) v₁ v₂ = obs3 := by
  refine ⟨⟨1, 0⟩, ⟨0, 1⟩, ?_, ?_, ?_, ?_⟩
  all_goals
    apply Symmetric2.ext <;>
      norm_num [twoStateC0, twoStateC1, twoStateC2, twoStateC3,
        obs0, obs1, obs2, obs3]

/-- A deliberately exaggerated floor cannot pass the first Sylvester check. -/
theorem forged_floor_rejected :
    ¬ 0 < ((compressHankel obs0 obs1 obs2 basisP basisQ).subScaled
      (LiftedVec.gram basisP basisQ) 2).xx := by
  norm_num [compressHankel, hankelBilin, Symmetric2.bilin, Symmetric2.subScaled,
    LiftedVec.gram, LiftedVec.inner, ChannelVec.inner, basisP, basisQ, obs0, obs1, obs2]

end RawCertificateExamples
end SpectralWitness
