import Std

/-! Cleared denominator identities for matched-reference transport. -/
namespace Reference

-- A common linear map preserves a scaled copy.
theorem linear_copy (a b x y t : Int) :
    a*(t*x)+b*(t*y) = t*(a*x+b*y) := by grind

theorem recover (t u v : Int) :
    (t*u)*u + (t*v)*v = t*(u^2+v^2) := by grind

-- The two normalized dot products have opposite first-order terms.
theorem swapped (a b c d : Int) :
    (a*c+b*d)*((a^2+b^2)+(c^2+d^2))-2*(a^2+b^2)*(c^2+d^2) =
      (a-c)*(c*(a^2+b^2)-a*(c^2+d^2)) +
      (b-d)*(d*(a^2+b^2)-b*(c^2+d^2)) := by grind

-- ||A/||A||² - B/||B||²|| = ||A-B||/(||A|| ||B||).
theorem inversion_distance (a b c d : Int) :
    (c*(a^2+b^2)-a*(c^2+d^2))^2+(d*(a^2+b^2)-b*(c^2+d^2))^2 =
      ((a-c)^2+(b-d)^2)*(a^2+b^2)*(c^2+d^2) := by grind

theorem dot_square (x y u v : Int) :
    (x*u+y*v)^2+(x*v-y*u)^2 = (x^2+y^2)*(u^2+v^2) := by grind

-- M=3234846615. Bound all products of up to eight gains.
theorem path_margin :
    18*3234846615*26*(1000000026:Nat)^7 < 1540*(1000000000:Nat)^8 := by decide

-- The bound C = (22/7)(5/4)/(1-11/84) = 330/73.
theorem differential :
    2*(330*25:Nat)^2*1000000000 < 26*(73*1000000:Nat)^2 := by decide

#print axioms linear_copy
#print axioms recover
#print axioms swapped
#print axioms inversion_distance
#print axioms dot_square
#print axioms path_margin
#print axioms differential
end Reference
