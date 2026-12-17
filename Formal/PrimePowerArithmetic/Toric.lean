import Std

/- A certificate for the two monomial exponents.
Write x = exp(2πi X/N), y = exp(2πi Y/N) and A = [[a,b],[c,d]].
The hypotheses say both image coordinates are sixth roots of unity.
The conclusion certifies the common denominator bound by adjugate identities.
The complex and geometric parts are proved separately in the accompanying note. -/

namespace Toric

theorem exponent_bound (a b c d X Y N : Int)
    (hx : N ∣ 6 * (a*X + b*Y)) (hy : N ∣ 6 * (c*X + d*Y)) :
    (N ∣ 6 * (a*d - b*c) * X) ∧ (N ∣ 6 * (a*d - b*c) * Y) := by
  obtain ⟨p,hp⟩ := hx
  obtain ⟨q,hq⟩ := hy
  exact ⟨⟨d*p - b*q, by grind⟩, ⟨a*q - c*p, by grind⟩⟩

#print axioms exponent_bound
end Toric
