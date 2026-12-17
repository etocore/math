import Std

/-! Discrete certificates used by the harmonic selector.
The analytic transfer functions and the Hamiltonian are in Harmonics.md. -/
namespace Harmonics

-- A denominator divides out its own phase shift exactly.
theorem fold (p a d u m : Int) :
    p * (u + a*d*m) - (a*d)*(p*m) = p*u := by grind

-- A different prime cannot fold a nonzero rational numerator onto an integer.
theorem other_prime (p q k l s t : Int)
    (cop : s*p+t*q = 1) (h : ¬ q ∣ k) : p*k ≠ q*l := by
  intro e
  apply h
  refine ⟨s*l+t*k, ?_⟩
  calc
    k = (s*p+t*q)*k := by rw [cop,Int.one_mul]
    _ = s*(p*k)+t*q*k := by grind
    _ = q*(s*l+t*k) := by rw [e]; grind

-- Multiply a nonzero integer difference by the common denominator M/q.
theorem separation (m v p : Int) (hp : 0 < p)
    (big : 15015*p ≤ m) (nz : v ≠ 0) :
    15015*p ≤ m*v ∨ m*v ≤ -15015*p := by
  have hm : 0 ≤ m := by omega
  by_cases h : 1 ≤ v
  · have e := Int.mul_le_mul_of_nonneg_left h hm
    rw [Int.mul_one] at e
    omega
  · have hneg : v ≤ -1 := by omega
    have e := Int.mul_le_mul_of_nonneg_left hneg hm
    have neg : m * (-1) = -m := by grind
    rw [neg] at e
    omega

-- No wrong channel enters the support, even with the allowed centered drift.
theorem reject (p drift gap : Int) (hp : 0 < p)
    (small : -7000*p ≤ drift ∧ drift ≤ 7000*p)
    (far : 15015*p ≤ gap ∨ gap ≤ -15015*p) :
    15015*p < 2*(gap+drift) ∨ 2*(gap+drift) < -15015*p := by omega

theorem accept (p u : Int) (hp : 0 < p) (h : -7000 ≤ u ∧ u ≤ 7000) :
    -7000*p ≤ p*u ∧ p*u ≤ 7000*p := by
  rw [Int.mul_comm p u]
  have hn : 0 ≤ p := by omega
  exact ⟨Int.mul_le_mul_of_nonneg_right h.1 hn, Int.mul_le_mul_of_nonneg_right h.2 hn⟩

-- For the matched harmonic the nearest integer equals a*d modulo p.
theorem magnitude (p a b d k t s : Int) (inv : b*a = 1+p*t)
    (localPhase : k = a*d+p*s) : p ∣ b*k-d := by
  refine ⟨t*d+b*s, ?_⟩
  calc
    b*k-d = (b*a)*d + b*p*s - d := by rw [localPhase]; grind
    _ = _ := by rw [inv]; grind

-- One bounded sharpening step squares the odds without division in this identity.
theorem sharpen (u v : Int) :
    (u*u)*(v*v) = (u*v)^2 := by grind

#print axioms fold
#print axioms other_prime
#print axioms separation
#print axioms reject
#print axioms accept
#print axioms magnitude
#print axioms sharpen
end Harmonics
