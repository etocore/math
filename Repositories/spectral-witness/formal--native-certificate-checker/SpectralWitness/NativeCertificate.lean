import SpectralWitness.TwoChannelCertificate
import Mathlib.Tactic

/-! Exact-rational acceptance, separate from parsing and compiled execution.

All calculations in `CertificateV1.check` are over rationals. The real-valued
interpretation is used only in the soundness theorem. No input supplies the
pencil coefficients or a hidden rank proof: those facts are derived here.
-/

namespace SpectralWitness
namespace Native

structure RatSymmetric2 where
  xx : ℚ
  xy : ℚ
  yy : ℚ
  deriving Repr, DecidableEq

structure RatChannelVec where
  x : ℚ
  y : ℚ
  deriving Repr, DecidableEq

structure RatLiftedVec where
  top : RatChannelVec
  bot : RatChannelVec
  deriving Repr, DecidableEq

def RatSymmetric2.det (m : RatSymmetric2) : ℚ := m.xx * m.yy - m.xy ^ 2

def RatSymmetric2.subScaled (a b : RatSymmetric2) (t : ℚ) : RatSymmetric2 :=
  ⟨a.xx - t * b.xx, a.xy - t * b.xy, a.yy - t * b.yy⟩

def RatSymmetric2.bilin (m : RatSymmetric2) (z w : RatChannelVec) : ℚ :=
  m.xx * z.x * w.x + m.xy * (z.x * w.y + z.y * w.x) + m.yy * z.y * w.y

def RatChannelVec.inner (z w : RatChannelVec) : ℚ := z.x * w.x + z.y * w.y

def RatLiftedVec.inner (z w : RatLiftedVec) : ℚ :=
  z.top.inner w.top + z.bot.inner w.bot

def gram (p q : RatLiftedVec) : RatSymmetric2 :=
  ⟨p.inner p, p.inner q, q.inner q⟩

def hankelBilin (c0 c1 c2 : RatSymmetric2) (z w : RatLiftedVec) : ℚ :=
  c0.bilin z.top w.top + c1.bilin z.top w.bot +
    c1.bilin z.bot w.top + c2.bilin z.bot w.bot

def compressHankel (c0 c1 c2 : RatSymmetric2) (p q : RatLiftedVec) : RatSymmetric2 :=
  ⟨hankelBilin c0 c1 c2 p p, hankelBilin c0 c1 c2 p q, hankelBilin c0 c1 c2 q q⟩

noncomputable def RatSymmetric2.toReal (m : RatSymmetric2) : Symmetric2 :=
  ⟨m.xx, m.xy, m.yy⟩

noncomputable def RatChannelVec.toReal (z : RatChannelVec) : ChannelVec := ⟨z.x, z.y⟩

noncomputable def RatLiftedVec.toReal (z : RatLiftedVec) : LiftedVec :=
  ⟨z.top.toReal, z.bot.toReal⟩

@[simp] theorem det_toReal (m : RatSymmetric2) :
    m.toReal.det = (m.det : ℝ) := by
  simp [RatSymmetric2.toReal, RatSymmetric2.det, Symmetric2.det]

@[simp] theorem subScaled_toReal (a b : RatSymmetric2) (t : ℚ) :
    (a.subScaled b t).toReal = a.toReal.subScaled b.toReal (t : ℝ) := by
  apply Symmetric2.ext <;>
    simp [RatSymmetric2.toReal, RatSymmetric2.subScaled, Symmetric2.subScaled]

@[simp] theorem gram_toReal (p q : RatLiftedVec) :
    (gram p q).toReal = LiftedVec.gram p.toReal q.toReal := by
  apply Symmetric2.ext <;>
    simp [gram, RatSymmetric2.toReal, RatLiftedVec.inner, RatChannelVec.inner,
      RatLiftedVec.toReal, RatChannelVec.toReal, LiftedVec.gram,
      LiftedVec.inner, ChannelVec.inner]

@[simp] theorem compressHankel_toReal
    (c0 c1 c2 : RatSymmetric2) (p q : RatLiftedVec) :
    (compressHankel c0 c1 c2 p q).toReal =
      SpectralWitness.compressHankel c0.toReal c1.toReal c2.toReal p.toReal q.toReal := by
  apply Symmetric2.ext <;>
    simp [compressHankel, hankelBilin, RatSymmetric2.bilin,
      RatSymmetric2.toReal, RatLiftedVec.toReal, RatChannelVec.toReal,
      SpectralWitness.compressHankel, SpectralWitness.hankelBilin, Symmetric2.bilin]

/-- Typed version-1 payload for exactly two observed channels.
Schema validation, sizes, symmetry, and numeric-string syntax belong to parsing.
The state-count declaration is checked, not inferred from measurements. -/
structure CertificateV1 where
  assumedStateCount : Nat
  xmax : ℚ
  obs0 : RatSymmetric2
  obs1 : RatSymmetric2
  obs2 : RatSymmetric2
  obs3 : RatSymmetric2
  eps0 : ℚ
  eps1 : ℚ
  eps2 : ℚ
  eps3 : ℚ
  basisP : RatLiftedVec
  basisQ : RatLiftedVec
  beta : ℚ
  sqrtLo : ℚ
  sqrtHi : ℚ
  leftLo : ℚ
  leftHi : ℚ
  rightLo : ℚ
  rightHi : ℚ
  deriving Repr, DecidableEq

namespace CertificateV1

def eta0 (c : CertificateV1) : ℚ := max (c.eps0 + c.eps1) (c.eps1 + c.eps2)
def eta1 (c : CertificateV1) : ℚ := max (c.eps1 + c.eps2) (c.eps2 + c.eps3)
def metric (c : CertificateV1) : RatSymmetric2 :=
  compressHankel c.obs0 c.obs1 c.obs2 c.basisP c.basisQ
def signal (c : CertificateV1) : RatSymmetric2 :=
  compressHankel c.obs1 c.obs2 c.obs3 c.basisP c.basisQ
def reference (c : CertificateV1) : RatSymmetric2 := gram c.basisP c.basisQ
def floor (c : CertificateV1) : RatSymmetric2 := c.metric.subScaled c.reference c.beta

def witness (c : CertificateV1) : QuadraticWitness where
  a := c.metric.det
  b := -(c.signal.xx * c.metric.yy + c.signal.yy * c.metric.xx -
    2 * c.signal.xy * c.metric.xy)
  c := c.signal.det
  lo := c.sqrtLo
  hi := c.sqrtHi

def radius (c : CertificateV1) : ℚ := (c.eta1 + c.xmax * c.eta0) / c.beta
def computedLeftLo (c : CertificateV1) : ℚ :=
  (-c.witness.b - c.witness.hi) / (2 * c.witness.a) - c.radius
def computedLeftHi (c : CertificateV1) : ℚ :=
  (-c.witness.b - c.witness.lo) / (2 * c.witness.a) + c.radius
def computedRightLo (c : CertificateV1) : ℚ :=
  (-c.witness.b + c.witness.lo) / (2 * c.witness.a) - c.radius
def computedRightHi (c : CertificateV1) : ℚ :=
  (-c.witness.b + c.witness.hi) / (2 * c.witness.a) + c.radius

/-- Exactly the mathematical acceptance predicates. In particular, a wider but
noncanonical interval is rejected just as in schema v1 of the Python checker. -/
def Valid (c : CertificateV1) : Prop :=
  c.assumedStateCount = 2 ∧ 0 < c.xmax ∧
  0 ≤ c.eps0 ∧ 0 ≤ c.eps1 ∧ 0 ≤ c.eps2 ∧ 0 ≤ c.eps3 ∧
  c.eta0 < c.beta ∧
  0 < c.reference.xx ∧ 0 < c.reference.det ∧
  0 < c.floor.xx ∧ 0 < c.floor.det ∧
  c.witness.Valid ∧
  c.leftLo = c.computedLeftLo ∧ c.leftHi = c.computedLeftHi ∧
  c.rightLo = c.computedRightLo ∧ c.rightHi = c.computedRightHi

instance (c : CertificateV1) : Decidable c.Valid := by
  unfold Valid
  infer_instance

/-- Native exact-rational acceptance; does not invoke a floating-point solver. -/
def check (c : CertificateV1) : Bool := decide c.Valid

noncomputable def channelNorm (z : ChannelVec) : ℝ := Real.sqrt z.normSq

/-- Real-world assumptions are kept separate from computable acceptance.
Compatibility does not assert the desired spectral conclusion or hidden rank. -/
def Compatible (c : CertificateV1) (x₁ x₂ : ℝ) (v₁ v₂ : ChannelVec) : Prop :=
  CoeffErrorBound c.obs0.toReal (twoStateC0 v₁ v₂) (c.eps0 : ℝ) channelNorm ∧
  CoeffErrorBound c.obs1.toReal (twoStateC1 x₁ x₂ v₁ v₂) (c.eps1 : ℝ) channelNorm ∧
  CoeffErrorBound c.obs2.toReal (twoStateC2 x₁ x₂ v₁ v₂) (c.eps2 : ℝ) channelNorm ∧
  CoeffErrorBound c.obs3.toReal (twoStateC3 x₁ x₂ v₁ v₂) (c.eps3 : ℝ) channelNorm ∧
  0 ≤ x₁ ∧ x₁ ≤ x₂ ∧ x₂ ≤ (c.xmax : ℝ)

def Encloses (c : CertificateV1) (x₁ x₂ : ℝ) : Prop :=
  (c.leftLo : ℝ) ≤ x₁ ∧ x₁ ≤ (c.leftHi : ℝ) ∧
  (c.rightLo : ℝ) ≤ x₂ ∧ x₂ ≤ (c.rightHi : ℝ)

/-- General typed-input soundness. Every certificate-specific predicate and
pencil identity is derived from rational computation and `check = true`. -/
theorem check_sound (c : CertificateV1) (hc : c.check = true)
    (x₁ x₂ : ℝ) (v₁ v₂ : ChannelVec)
    (hmodel : c.Compatible x₁ x₂ v₁ v₂) : c.Encloses x₁ x₂ := by
  have hv : c.Valid := of_decide_eq_true hc
  rcases hv with ⟨_hcount, hxmax, _he0, _he1, _he2, _he3,
    hmargin, hsxx, hsdet, hfxx, hfdet, hw, hll, hlh, hrl, hrh⟩
  rcases hmodel with ⟨hE0, hE1, hE2, hE3, hx₁, horder, hx₂⟩
  have hmarginR : max ((c.eps0 : ℝ) + c.eps1) (c.eps1 + c.eps2) < c.beta := by
    exact_mod_cast hmargin
  have hsxxR : 0 < (LiftedVec.gram c.basisP.toReal c.basisQ.toReal).xx := by
    rw [← gram_toReal]
    change (0 : ℝ) < ((c.reference.xx : ℚ) : ℝ)
    exact_mod_cast hsxx
  have hsdetR : 0 < (LiftedVec.gram c.basisP.toReal c.basisQ.toReal).det := by
    rw [← gram_toReal, det_toReal]
    exact_mod_cast hsdet
  have hfloorR : c.floor.toReal =
      (SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal).subScaled
        (LiftedVec.gram c.basisP.toReal c.basisQ.toReal) (c.beta : ℝ) := by
    simp [floor, metric, reference]
  have hfxxR : 0 <
      ((SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal).subScaled
        (LiftedVec.gram c.basisP.toReal c.basisQ.toReal) (c.beta : ℝ)).xx := by
    rw [← hfloorR]
    change (0 : ℝ) < (c.floor.xx : ℝ)
    exact_mod_cast hfxx
  have hfdetR : 0 <
      ((SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal).subScaled
        (LiftedVec.gram c.basisP.toReal c.basisQ.toReal) (c.beta : ℝ)).det := by
    rw [← hfloorR, det_toReal]
    exact_mod_cast hfdet
  have hwa : (c.witness.a : ℝ) = pencilCoeffA
      (SpectralWitness.compressHankel c.obs1.toReal c.obs2.toReal c.obs3.toReal
        c.basisP.toReal c.basisQ.toReal)
      (SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal) := by
    change (c.metric.det : ℝ) =
      (SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal).det
    rw [← compressHankel_toReal]
    exact (det_toReal c.metric).symm
  have hwb : (c.witness.b : ℝ) = pencilCoeffB
      (SpectralWitness.compressHankel c.obs1.toReal c.obs2.toReal c.obs3.toReal
        c.basisP.toReal c.basisQ.toReal)
      (SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal) := by
    rw [← compressHankel_toReal, ← compressHankel_toReal]
    simp [witness, metric, signal, pencilCoeffB, RatSymmetric2.toReal]
  have hwc : (c.witness.c : ℝ) = pencilCoeffC
      (SpectralWitness.compressHankel c.obs1.toReal c.obs2.toReal c.obs3.toReal
        c.basisP.toReal c.basisQ.toReal)
      (SpectralWitness.compressHankel c.obs0.toReal c.obs1.toReal c.obs2.toReal
        c.basisP.toReal c.basisQ.toReal) := by
    change (c.signal.det : ℝ) =
      (SpectralWitness.compressHankel c.obs1.toReal c.obs2.toReal c.obs3.toReal
        c.basisP.toReal c.basisQ.toReal).det
    rw [← compressHankel_toReal]
    exact (det_toReal c.signal).symm
  have h := TwoStateFeatures.two_state_moment_certificate_sound
    x₁ x₂ (c.xmax : ℝ) (c.beta : ℝ) v₁ v₂
    c.obs0.toReal c.obs1.toReal c.obs2.toReal c.obs3.toReal
    (c.eps0 : ℝ) (c.eps1 : ℝ) (c.eps2 : ℝ) (c.eps3 : ℝ)
    channelNorm c.basisP.toReal c.basisQ.toReal c.witness
    hE0 hE1 hE2 hE3 hx₁ horder hx₂
    (by exact_mod_cast le_of_lt hxmax) hmarginR hsxxR hsdetR hfxxR hfdetR
    (by exact decide_eq_true hw) hwa hwb hwc
  change (c.leftLo : ℝ) ≤ x₁ ∧ x₁ ≤ (c.leftHi : ℝ) ∧
    (c.rightLo : ℝ) ≤ x₂ ∧ x₂ ≤ (c.rightHi : ℝ)
  rw [hll, hlh, hrl, hrh]
  simpa [computedLeftLo, computedLeftHi, computedRightLo, computedRightHi,
    radius, eta0, eta1] using h

end CertificateV1
end Native
end SpectralWitness
