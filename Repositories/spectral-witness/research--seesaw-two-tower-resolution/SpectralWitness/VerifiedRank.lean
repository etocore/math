import SpectralWitness.TwoState
import SpectralWitness.Perturbation

namespace SpectralWitness
namespace TwoStateFeatures

/--
The exact compressed feature map is nonsingular as a consequence of observable
metric checks and valid error bounds. Its determinant need not be supplied as
a separate, inaccessible hypothesis about the hidden states.

This proves rank only conditional on the exact two-state model and its metric
error bound. It does not infer the number of states in an arbitrary system.
-/
theorem det_ne_zero_of_verified_metric
    (o : TwoStateFeatures) (bhat sref : Symmetric2) (beta eta0 : ℝ)
    (hmargin : eta0 < beta)
    (hsxx : 0 < sref.xx) (hsdet : 0 < sref.det)
    (hfloorxx : 0 < (bhat.subScaled sref beta).xx)
    (hfloordet : 0 < (bhat.subScaled sref beta).det)
    (hberr : ∀ u v : ℝ,
      |bhat.form u v - o.metric.form u v| ≤ eta0 * sref.form u v) :
    o.det ≠ 0 := by
  intro hzero
  have hmetric_det : o.metric.det = 0 := by
    simpa [hzero] using metric_det o
  obtain ⟨u, v, huv, hiso⟩ :=
    Symmetric2.singular_has_isotropic o.metric hmetric_det
  have hs : 0 < sref.form u v :=
    Symmetric2.sylvester_sound sref hsxx hsdet u v huv
  have hf : beta * sref.form u v ≤ bhat.form u v :=
    Symmetric2.subScaled_floor bhat sref beta hfloorxx hfloordet u v
  have hp : 0 < o.metric.form u v :=
    exact_metric_positive (bhat.form u v) (o.metric.form u v)
      beta eta0 (sref.form u v) hs hmargin hf (hberr u v)
  exact (ne_of_gt hp) hiso

end TwoStateFeatures
end SpectralWitness
