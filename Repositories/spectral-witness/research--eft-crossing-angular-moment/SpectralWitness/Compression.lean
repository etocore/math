import SpectralWitness.Symmetric2

namespace SpectralWitness

/--
Relative quadratic-form error bounds are preserved exactly by compression.

`lift u v` represents the raw vector `P * (u,v)`.  The reference quadratic
form is its raw squared norm.  No matrix coordinates are needed for this
bridge, so it applies equally to one-channel and two-channel certificates.
-/
theorem compression_preserves_form_error
    {Raw : Type}
    (exactForm noisyForm normSq : Raw → ℝ)
    (lift : ℝ → ℝ → Raw)
    (exactCompressed noisyCompressed sref : Symmetric2)
    (eta : ℝ)
    (hraw : ∀ z : Raw,
      |noisyForm z - exactForm z| ≤ eta * normSq z)
    (hexact : ∀ u v : ℝ,
      exactCompressed.form u v = exactForm (lift u v))
    (hnoisy : ∀ u v : ℝ,
      noisyCompressed.form u v = noisyForm (lift u v))
    (href : ∀ u v : ℝ,
      sref.form u v = normSq (lift u v)) :
    ∀ u v : ℝ,
      |noisyCompressed.form u v - exactCompressed.form u v| ≤
        eta * sref.form u v := by
  intro u v
  rw [hnoisy, hexact, href]
  exact hraw (lift u v)

/--
A raw positive norm becomes a positive compressed reference form whenever the
compression map has no nonzero vector in its kernel. This isolates the rank
assumption used by the checker when it verifies `PᵀP` is positive definite.
-/
theorem compression_reference_positive
    {Raw : Type}
    (normSq : Raw → ℝ)
    (lift : ℝ → ℝ → Raw)
    (sref : Symmetric2)
    (hnorm : ∀ z : Raw, z ≠ lift 0 0 → 0 < normSq z)
    (hinjective0 : ∀ u v : ℝ,
      u ≠ 0 ∨ v ≠ 0 → lift u v ≠ lift 0 0)
    (href : ∀ u v : ℝ,
      sref.form u v = normSq (lift u v)) :
    ∀ u v : ℝ, u ≠ 0 ∨ v ≠ 0 → 0 < sref.form u v := by
  intro u v huv
  rw [href]
  exact hnorm (lift u v) (hinjective0 u v huv)

end SpectralWitness
