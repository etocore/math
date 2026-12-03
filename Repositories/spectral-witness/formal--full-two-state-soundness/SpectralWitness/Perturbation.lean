import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace SpectralWitness

/--
A scalar form of the perturbation estimate used by the two-state certificate.

Think of `a / b = q` as an exact Rayleigh quotient, while `ahat / bhat`
is the quotient formed from noisy compressed forms. The common scale `s`
corresponds to the Euclidean quadratic form of the compression coefficient
vector. The theorem is deliberately independent of any eigensolver.
-/
theorem rayleigh_quotient_perturbation
    (ahat bhat a b q eta1 eta0 beta xmax s : ℝ)
    (hs : 0 < s)
    (hbeta : 0 < beta)
    (hbhat : beta * s ≤ bhat)
    (haerr : |ahat - a| ≤ eta1 * s)
    (hberr : |bhat - b| ≤ eta0 * s)
    (hqdef : a = q * b)
    (hq0 : 0 ≤ q)
    (hqx : q ≤ xmax)
    (heta1 : 0 ≤ eta1)
    (heta0 : 0 ≤ eta0)
    (hxmax : 0 ≤ xmax) :
    |ahat / bhat - q| ≤ (eta1 + xmax * eta0) / beta := by
  have hbs : 0 < beta * s := mul_pos hbeta hs
  have hbhat_pos : 0 < bhat := lt_of_lt_of_le hbs hbhat
  have hqabs : |q| = q := abs_of_nonneg hq0
  have hdiff : ahat - q * bhat = (ahat - a) + q * (b - bhat) := by
    rw [hqdef]
    ring
  have habs_b : |b - bhat| = |bhat - b| := by
    rw [abs_sub_comm]
  have hnum : |ahat - q * bhat| ≤ (eta1 + xmax * eta0) * s := by
    rw [hdiff]
    calc
      |(ahat - a) + q * (b - bhat)|
          ≤ |ahat - a| + |q * (b - bhat)| := abs_add_le _ _
      _ = |ahat - a| + q * |bhat - b| := by
        rw [abs_mul, hqabs, habs_b]
      _ ≤ eta1 * s + xmax * (eta0 * s) := by
        gcongr
      _ = (eta1 + xmax * eta0) * s := by ring
  have hA : 0 ≤ eta1 + xmax * eta0 := by positivity
  have hdenom : (eta1 + xmax * eta0) * s ≤
      ((eta1 + xmax * eta0) / beta) * bhat := by
    have hmul := mul_le_mul_of_nonneg_left hbhat hA
    have hcross : (eta1 + xmax * eta0) * s * beta ≤
        (eta1 + xmax * eta0) * bhat := by
      calc
        (eta1 + xmax * eta0) * s * beta
            = (eta1 + xmax * eta0) * (beta * s) := by ring
        _ ≤ (eta1 + xmax * eta0) * bhat := hmul
    rw [div_mul_eq_mul_div]
    exact (le_div_iff₀ hbeta).2 hcross
  have hquotient_identity : ahat / bhat - q = (ahat - q * bhat) / bhat := by
    field_simp [ne_of_gt hbhat_pos]
  rw [hquotient_identity, abs_div, abs_of_pos hbhat_pos]
  apply (div_le_iff₀ hbhat_pos).2
  exact le_trans hnum hdenom

/--
Transfer a certified lower bound on a noisy quadratic form to the exact form.
If `bhat ≥ beta * s` and the metric error is at most `eta0 * s`, then the
exact form is at least `(beta - eta0) * s`.
-/
theorem exact_metric_floor
    (bhat b beta eta0 s : ℝ)
    (hbhat : beta * s ≤ bhat)
    (hberr : |bhat - b| ≤ eta0 * s) :
    (beta - eta0) * s ≤ b := by
  have hlower : bhat - eta0 * s ≤ b := by
    have hright : bhat - b ≤ eta0 * s := (abs_le.mp hberr).2
    linarith
  calc
    (beta - eta0) * s = beta * s - eta0 * s := by ring
    _ ≤ bhat - eta0 * s := sub_le_sub_right hbhat _
    _ ≤ b := hlower

/--
A strict noisy metric margin survives in the exact form whenever the declared
metric error is smaller than the verified noisy floor.
-/
theorem exact_metric_positive
    (bhat b beta eta0 s : ℝ)
    (hs : 0 < s)
    (hmargin : eta0 < beta)
    (hbhat : beta * s ≤ bhat)
    (hberr : |bhat - b| ≤ eta0 * s) :
    0 < b := by
  have hfloor := exact_metric_floor bhat b beta eta0 s hbhat hberr
  have hpos : 0 < (beta - eta0) * s := mul_pos (sub_pos.mpr hmargin) hs
  exact lt_of_lt_of_le hpos hfloor

end SpectralWitness
