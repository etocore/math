import Std

/-! Algebra behind the paced clock, the direct control and the gain margin. -/
namespace PacedClock

-- A radial quadratic action is fixed even for a time-dependent angular speed.
theorem action (q p rate : Int) :
    q*(rate*p) + p*(-rate*q) = 0 := by grind

-- The sum and difference generators separately preserve both squared radii.
theorem modes (q p d b rate extra : Int) :
    q*(rate*p) + p*(-rate*q) + d*((rate+extra)*b) +
      b*(-(rate+extra)*d) = 0 := by grind

-- h = 1 + e*f.  Clock energy is l/h + a*f, with a = g*J.
theorem clock_energy (e f a initial : Int) :
    (1+e*f)*(initial-a*f) + (1+e*f)*a*f = (1+e*f)*initial := by grind

-- The integrand of the phase recoil after changing variables from time to s.
theorem recoil (e f a initial : Int) :
    (1+e*f)*a-e*(initial-a*f) = a-e*initial+2*e*a*f := by grind

-- Fourier numerators for the squared norm and the derivative inner product.
theorem shape_power (c s : Int) :
    c*c+(-c)*(-c)+s*s+(-s)*(-s) = 2*(c^2+s^2) := by grind

theorem shape_derivative (c s : Int) :
    c*(-s)+(-c)*s+s*c+(-s)*(-c) = 0 := by grind

-- With the constant Fourier component removed only the quadratic term remains.
theorem time_weight (e f g : Int) :
    g*f*(1+e*f)-g*f = g*e*f^2 := by grind

-- The product of the two orthogonal Pauli axes uses the same sine/cosine pair.
theorem axes (c s : Int) :
    (-s)*c+c*s=0 ∧ c*c-(-s)*s=c^2+s^2 := by
  constructor <;> grind

-- Reverse the difference coordinate and keep the sum. Applies also to momenta.
theorem exchange (x y : Int) :
    (x+y-(x-y),x+y+(x-y))=(2*y,2*x) := by
  apply Prod.ext <;> simp <;> omega

-- Number of swaps between each load and the final mark, squared and summed.
theorem paths :
    8^2+9^2+10^2+11^2+12^2+13^2+14^2+15^2+16^2 = 1356 := by decide

-- Conservative rational bounds via pi < 22/7, using parts per million.
theorem gain_margin :
    3234846615*1356*22^2*11^2 < 4*1540*7^2*1000000^2 ∧
    3234846615*1356*22^2*23^2 < 16*1540*7^2*1000000^2 := by decide

#print axioms action
#print axioms modes
#print axioms clock_energy
#print axioms recoil
#print axioms shape_power
#print axioms shape_derivative
#print axioms time_weight
#print axioms axes
#print axioms exchange
#print axioms paths
#print axioms gain_margin
end PacedClock
