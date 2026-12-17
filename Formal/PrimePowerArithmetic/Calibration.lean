import Std

/-! Polynomial parts of the frequency acquisition and cleanup argument. -/
namespace Calibration

-- Twice each displacement kick in coordinates rotating with the oscillator.
theorem acquire_kick (x s : Int) : 4*x - 2*(2*x-s) - 2*s = 0 := by omega
theorem erase_kick (x s : Int) : 2*(2*x+s) - 4*x - 2*s = 0 := by omega

-- Initial displacement, twice its negative, then the displacement.
theorem three_translations (x a : Int) : (x+a)-2*a+a=x := by omega

-- Fourier weights. The nonconstant harmonics contribute half their squares.
theorem moments :
    2*10^2+15^2+6^2+1=2*231 ∧
    15^2+2^2*6^2+3^2=2*189 ∧ 15^2+2^4*6^2+3^4=2*441 := by decide

-- One term of the derivative with respect to the estimate.
theorem double_zero (v n : Int) :
    4*v^3-4*v*n^2=4*v*(v^2-n^2) := by grind

theorem phase_sum (a b k : Int) : k*a*(-b)+k*b*a=0 := by grind

-- The register momentum kick is independent of the partition of the drive.
theorem common_kick (a b norm k : Int) (h : a^2+b^2=norm) :
    k*a^2+k*b^2-k*norm=0 := by
  rw [← h]
  grind

-- Completing the squared norm in the force integral (common scale removed).
theorem force_norm (v n : Int) :
    (v^2-n^2)^2 = n^4-2*v^2*n^2+v^4 := by grind

#print axioms acquire_kick
#print axioms erase_kick
#print axioms three_translations
#print axioms moments
#print axioms double_zero
#print axioms phase_sum
#print axioms common_kick
#print axioms force_norm
end Calibration
