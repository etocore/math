import Std

/-! Integer identities for the relative-frame derivation in Tracking.md. -/
namespace Tracking

-- The dot and determinant numerators are invariant under common rotation.
theorem common_dot (x y u v w : Int) :
    (w*y)*u + x*(w*v) + (-w*x)*v + y*(-w*u) = 0 := by grind

theorem common_det (x y u v w : Int) :
    (w*v)*y + u*(-w*x) - (-w*u)*x - v*(w*y) = 0 := by grind

theorem relative_norm (x y u v : Int) :
    (u*x+v*y)^2 + (u*y-v*x)^2 = (u^2+v^2)*(x^2+y^2) := by grind

-- The radial recoil removes exactly the work on the environment.
-- Multiply the action derivative by the pilot radius.
theorem recoil (x y u v dx dy : Int) :
    x*(u*dx-v*dy)+y*(v*dx+u*dy) -
      (dx*(u*x+v*y)+dy*(u*y-v*x)) = 0 := by grind

-- Closure, stationary endpoint, first moment with denominator cleared.
theorem path_conditions :
    (1: Int)-6+9-4=0 ∧ (1: Int)-12+27-16=0 ∧
    (12: Int)-36+36-12=0 := by decide

theorem area_and_power :
    (1: Int)+2*6^2+3*9^2+4*4^2=380 ∧
    (1: Int)+6^2+9^2+4^2=134 := by decide

-- The four signed integrals of an affine error sum to zero.
theorem affine_moment (a b : Int) :
    (a+b)-(a+3*b)-(a+5*b)+(a+7*b)=0 := by omega

-- At quarter turns of the protocol each signed area contributes the
-- same rotation because the amplitude-squared slope changes sign too.
theorem orientation (a : Int) :
    a + (-1)*(-a) + (-1)*(-a) + a = 4*a := by omega

-- The difference reverses, and the sum is unchanged. Apply twice,
-- once to the positions and once to the momenta.
theorem doubled_swap (a b : Int) :
    (a+b-(a-b),a+b+(a-b)) = (2*b,2*a) := by
  apply Prod.ext <;> simp <;> omega

-- In the clock integral the term proportional to the path speed cancels.
theorem clock_integrand (dx dy a u v d : Int) :
    dx*(-d*u+a*dy)-dy*(d*v+a*dx) = -d*(dx*u+dy*v) := by grind

#print axioms common_dot
#print axioms common_det
#print axioms relative_norm
#print axioms recoil
#print axioms path_conditions
#print axioms area_and_power
#print axioms affine_moment
#print axioms orientation
#print axioms doubled_swap
#print axioms clock_integrand
end Tracking
