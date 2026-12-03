import Mathlib

/-! Exact rational checks for the anisotropic pressure estimate.
    This file does NOT formalize the Wilson transfer operator or prove the
    isotropic continuum mass gap. The analytic arguments are separate.
    Lean execution was not available in the authoring environment. -/

namespace AnisotropicPressure

theorem original_budget : (1 : ℚ) / 4097 - 1 / 28390 = 1429 / 6841990 := by
  norm_num

theorem plaquette_integral_budget :
    ((1 : ℚ) / 4097 - 1 / 28390) / 96 = 1429 / 656831040 := by
  norm_num

theorem exponential_taylor_lower :
    (1 : ℚ) + 1 + 1/2 + 1/6 + 1/24 > 8/3 := by
  norm_num

theorem anisotropic_rational_certificate :
    (672 : ℚ) * 31^6 * (3/8)^41 < 1/4097 := by
  norm_num

theorem anisotropic_below_original_budget :
    (672 : ℚ) * 31^6 * (3/8)^41 < 1429/6841990 := by
  norm_num

-- Algebraic part of the one-link Bessel-ratio bound, assuming the
-- integration-by-parts estimate 3r ≤ 2b(1-r).
theorem ratio_bound (b r : ℝ) (hb : 0 ≤ b)
    (h : 3*r ≤ 2*b*(1-r)) : r ≤ 2*b/(2*b+3) := by
  have hpos : 0 < 2*b+3 := by linarith
  apply (le_div_iff₀ hpos).2
  nlinarith

end AnisotropicPressure
