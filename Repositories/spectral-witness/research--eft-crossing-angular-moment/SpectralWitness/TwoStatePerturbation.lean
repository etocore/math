import SpectralWitness.TwoState
import SpectralWitness.Perturbation
import Mathlib.Tactic

namespace SpectralWitness
namespace TwoStateFeatures

private theorem scale_pos_of_pair_nonzero (u v : ℝ) (h : u ≠ 0 ∨ v ≠ 0) :
    0 < u ^ 2 + v ^ 2 := by
  rcases h with hu | hv
  · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hu) (sq_nonneg _)
  · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hv)

/--
The noisy Rayleigh quotient evaluated on the explicit state-1 dual direction
is certified close to the hidden value `x₁`.

The hypotheses `haerr`, `hberr`, and `hbhat` are exactly the per-direction
consequences that an end-to-end certificate must derive from its matrix error
budget and verified metric floor.
-/
theorem state1_noisy_quotient_bound
    (o : TwoStateFeatures) (x₁ x₂ ahat bhat eta1 eta0 beta xmax : ℝ)
    (hdet : o.det ≠ 0)
    (hbeta : 0 < beta)
    (hx0 : 0 ≤ x₁)
    (hxx : x₁ ≤ xmax)
    (heta1 : 0 ≤ eta1)
    (heta0 : 0 ≤ eta0)
    (hxmax : 0 ≤ xmax)
    (hbhat : beta * (o.s ^ 2 + (-o.q) ^ 2) ≤ bhat)
    (haerr :
      |ahat - (o.signal x₁ x₂).form o.s (-o.q)|
        ≤ eta1 * (o.s ^ 2 + (-o.q) ^ 2))
    (hberr :
      |bhat - o.metric.form o.s (-o.q)|
        ≤ eta0 * (o.s ^ 2 + (-o.q) ^ 2)) :
    |ahat / bhat - x₁| ≤ (eta1 + xmax * eta0) / beta := by
  have hs : 0 < o.s ^ 2 + (-o.q) ^ 2 :=
    scale_pos_of_pair_nonzero o.s (-o.q) (state1_direction_nonzero o hdet)
  apply rayleigh_quotient_perturbation
      ahat bhat
      ((o.signal x₁ x₂).form o.s (-o.q))
      (o.metric.form o.s (-o.q))
      x₁ eta1 eta0 beta xmax
      (o.s ^ 2 + (-o.q) ^ 2)
      hs hbeta hbhat haerr hberr
  · rw [state1_signal_form, state1_metric_form]
  · exact hx0
  · exact hxx
  · exact heta1
  · exact heta0
  · exact hxmax

/-- The corresponding certified noisy Rayleigh quotient for state 2. -/
theorem state2_noisy_quotient_bound
    (o : TwoStateFeatures) (x₁ x₂ ahat bhat eta1 eta0 beta xmax : ℝ)
    (hdet : o.det ≠ 0)
    (hbeta : 0 < beta)
    (hx0 : 0 ≤ x₂)
    (hxx : x₂ ≤ xmax)
    (heta1 : 0 ≤ eta1)
    (heta0 : 0 ≤ eta0)
    (hxmax : 0 ≤ xmax)
    (hbhat : beta * ((-o.r) ^ 2 + o.p ^ 2) ≤ bhat)
    (haerr :
      |ahat - (o.signal x₁ x₂).form (-o.r) o.p|
        ≤ eta1 * ((-o.r) ^ 2 + o.p ^ 2))
    (hberr :
      |bhat - o.metric.form (-o.r) o.p|
        ≤ eta0 * ((-o.r) ^ 2 + o.p ^ 2)) :
    |ahat / bhat - x₂| ≤ (eta1 + xmax * eta0) / beta := by
  have hs : 0 < (-o.r) ^ 2 + o.p ^ 2 :=
    scale_pos_of_pair_nonzero (-o.r) o.p (state2_direction_nonzero o hdet)
  apply rayleigh_quotient_perturbation
      ahat bhat
      ((o.signal x₁ x₂).form (-o.r) o.p)
      (o.metric.form (-o.r) o.p)
      x₂ eta1 eta0 beta xmax
      ((-o.r) ^ 2 + o.p ^ 2)
      hs hbeta hbhat haerr hberr
  · rw [state2_signal_form, state2_metric_form]
  · exact hx0
  · exact hxx
  · exact heta1
  · exact heta0
  · exact hxmax

end TwoStateFeatures
end SpectralWitness
