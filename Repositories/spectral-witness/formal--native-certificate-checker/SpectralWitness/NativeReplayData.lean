import SpectralWitness.NativeReplaySupport

/-! Arithmetic replay for proposed payloads is compiled independently of parsing.
The original input is bound to each payload only by the separate parsed-input
proofs in NativeReplay. No numerical or parsing identity is assumed. -/

namespace SpectralWitness.Native.Replay

/-- Proposed decoded payload. `demo_parsed` must verify every field against the
original input, so this definition is not an assumed parser result. -/
def demoCertificate : CertificateV1 where
  assumedStateCount := 2
  xmax := 1
  obs0 := ⟨1, 0, 1⟩
  obs1 := ⟨1/4, 0, 3/4⟩
  obs2 := ⟨1/16, 0, 9/16⟩
  obs3 := ⟨1/64, 0, 27/64⟩
  eps0 := 1/10000
  eps1 := 1/10000
  eps2 := 1/10000
  eps3 := 1/10000
  basisP := ⟨⟨1, 0⟩, ⟨0, 0⟩⟩
  basisQ := ⟨⟨0, 1⟩, ⟨0, 0⟩⟩
  beta := 1/2
  sqrtLo := 1/2
  sqrtHi := 1/2
  leftLo := 623/2500
  leftHi := 627/2500
  rightLo := 1873/2500
  rightHi := 1877/2500

def shearedCertificate : CertificateV1 :=
  { demoCertificate with
    basisQ := ⟨⟨1, 2⟩, ⟨0, 0⟩⟩
    sqrtLo := 2
    sqrtHi := 2 }

theorem demo_checked : demoCertificate.check = true := by
  change decide demoCertificate.Valid = true
  apply decide_eq_true
  norm_num [demoCertificate, CertificateV1.Valid, CertificateV1.eta0, CertificateV1.eta1,
    CertificateV1.reference, CertificateV1.floor, CertificateV1.metric,
    CertificateV1.signal, CertificateV1.witness, CertificateV1.radius,
    CertificateV1.computedLeftLo, CertificateV1.computedLeftHi,
    CertificateV1.computedRightLo, CertificateV1.computedRightHi,
    QuadraticWitness.Valid, gram, compressHankel, hankelBilin,
    RatLiftedVec.inner, RatChannelVec.inner, RatSymmetric2.bilin,
    RatSymmetric2.det, RatSymmetric2.subScaled]

theorem sheared_checked : shearedCertificate.check = true := by
  change decide shearedCertificate.Valid = true
  apply decide_eq_true
  norm_num [shearedCertificate, demoCertificate, CertificateV1.Valid,
    CertificateV1.eta0, CertificateV1.eta1, CertificateV1.reference,
    CertificateV1.floor, CertificateV1.metric, CertificateV1.signal,
    CertificateV1.witness, CertificateV1.radius, CertificateV1.computedLeftLo,
    CertificateV1.computedLeftHi, CertificateV1.computedRightLo,
    CertificateV1.computedRightHi, QuadraticWitness.Valid, gram, compressHankel,
    hankelBilin, RatLiftedVec.inner, RatChannelVec.inner, RatSymmetric2.bilin,
    RatSymmetric2.det, RatSymmetric2.subScaled]

end SpectralWitness.Native.Replay
