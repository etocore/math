import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace SpectralWitness

/--
The scalar inequality behind the executable checker's Hankel error budgets.

If diagonal block errors are bounded by `eps0 * nu²` and `eps2 * nv²`, and
the mixed block error is bounded by `eps1 * nu * nv`, then the symmetric
Hankel quadratic-form error

`e0 + 2 e1 + e2`

is bounded by

`max (eps0 + eps1) (eps1 + eps2) * (nu² + nv²)`.

In the matrix application, `nu` and `nv` are Euclidean norms of the two channel
blocks. The mixed estimate comes from the operator-norm bound by Cauchy-Schwarz.
-/
theorem hankel_quadratic_error_bound
    (e0 e1 e2 eps0 eps1 eps2 nu nv : ℝ)
    (_heps0 : 0 ≤ eps0) (heps1 : 0 ≤ eps1) (_heps2 : 0 ≤ eps2)
    (_hnu : 0 ≤ nu) (_hnv : 0 ≤ nv)
    (h0 : |e0| ≤ eps0 * nu ^ 2)
    (h1 : |e1| ≤ eps1 * nu * nv)
    (h2 : |e2| ≤ eps2 * nv ^ 2) :
    |e0 + 2 * e1 + e2| ≤
      max (eps0 + eps1) (eps1 + eps2) * (nu ^ 2 + nv ^ 2) := by
  have htri : |e0 + 2 * e1 + e2| ≤ |e0| + 2 * |e1| + |e2| := by
    calc
      |e0 + 2 * e1 + e2| ≤ |e0 + 2 * e1| + |e2| := abs_add_le _ _
      _ ≤ (|e0| + |2 * e1|) + |e2| := by
        gcongr
        exact abs_add_le _ _
      _ = |e0| + 2 * |e1| + |e2| := by
        rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 2)]
  have hab : 2 * nu * nv ≤ nu ^ 2 + nv ^ 2 := by
    nlinarith [sq_nonneg (nu - nv)]
  have hweighted :
      eps0 * nu ^ 2 + 2 * (eps1 * nu * nv) + eps2 * nv ^ 2 ≤
        (eps0 + eps1) * nu ^ 2 + (eps1 + eps2) * nv ^ 2 := by
    have hmixed : 2 * (eps1 * nu * nv) ≤ eps1 * (nu ^ 2 + nv ^ 2) := by
      nlinarith
    nlinarith
  have hraw : |e0| + 2 * |e1| + |e2| ≤
      eps0 * nu ^ 2 + 2 * (eps1 * nu * nv) + eps2 * nv ^ 2 := by
    nlinarith
  let eta := max (eps0 + eps1) (eps1 + eps2)
  have heta0 : eps0 + eps1 ≤ eta := by
    dsimp [eta]
    exact le_max_left _ _
  have heta1 : eps1 + eps2 ≤ eta := by
    dsimp [eta]
    exact le_max_right _ _
  have hmax :
      (eps0 + eps1) * nu ^ 2 + (eps1 + eps2) * nv ^ 2 ≤
        eta * (nu ^ 2 + nv ^ 2) := by
    have hnu2 : 0 ≤ nu ^ 2 := sq_nonneg _
    have hnv2 : 0 ≤ nv ^ 2 := sq_nonneg _
    nlinarith
  exact le_trans htri (le_trans hraw (le_trans hweighted hmax))

/-- The two error radii used by the checker are nonnegative. -/
theorem hankel_eta_nonneg
    (eps0 eps1 eps2 : ℝ)
    (h0 : 0 ≤ eps0) (h1 : 0 ≤ eps1) (_h2 : 0 ≤ eps2) :
    0 ≤ max (eps0 + eps1) (eps1 + eps2) := by
  exact le_trans (add_nonneg h0 h1) (le_max_left _ _)

end SpectralWitness
