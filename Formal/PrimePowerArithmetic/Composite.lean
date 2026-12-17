import Std

/-! Integer identities and rational margins for the five-pulse exchange. -/
namespace Composite

-- Middle three pulses sandwiched between the two X half pulses.
-- z is cosine squared. Common factors and denominators have been removed.
theorem scalar_part (z : Int) :
    8 - 4*z*(1-z) - (1-z)*(8-z) = z*(5+3*z) := by grind

theorem transmitted_part (z : Int) :
    8 - 4*z*(1-z) + z*(8-z) = 8+4*z+3*z^2 := by grind

-- Fractional power outside the real transfer coefficient, multiplied by 64.
theorem residual (z : Int) :
    64-(1-z)*(8+4*z+3*z^2)^2 = z^3*(40+15*z+9*z^2) := by grind

theorem residual_axes (z : Int) :
    (5+3*z)^2 + 15*(1-z) = 40+15*z+9*z^2 := by grind

-- Transfer of a partial sum with a pre-existing signed error.
theorem propagate (t a e : Int) :
    t*(a+e)-a = t*e-(1-t)*a := by grind

-- Telescoping real losses and the additional imaginary cross term.
theorem real_loss (a b x y : Int) :
    1-(a*x-b*y) = (1-a) + a*(1-x) + b*y := by grind

theorem path_lengths :
    1+2+3+4+5+6+7+8=36 ∧
    1^2+2^2+3^2+4^2+5^2+6^2+7^2+8^2=204 := by decide

-- At e = 0.0448, 11e/7 = 44/625. Test the squared coefficient.
theorem bb_bound :
    (625^2-44^2)*(8*625^4+4*44^2*625^2+3*44^4)^2*10000000000^2 >
    64*625^10*(10000000000-382)^2 := by decide

theorem direct_bound :
    (11*175)^2*10000000000 < 2*(7*1000000)^2*382 := by decide

-- The extremal mass and slack are supplied by the enumeration.
theorem grid_margin :
    42573625155*382 < 1630*10000000000 := by decide

theorem witness_loss :
    2*42573625155*504*(10000000000-510)^7 >
    (15015-2*5370)*10000000000^8 := by decide

#print axioms scalar_part
#print axioms transmitted_part
#print axioms residual
#print axioms residual_axes
#print axioms propagate
#print axioms real_loss
#print axioms path_lengths
#print axioms bb_bound
#print axioms direct_bound
#print axioms grid_margin
#print axioms witness_loss
end Composite
