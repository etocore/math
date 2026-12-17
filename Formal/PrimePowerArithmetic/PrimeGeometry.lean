import TrajectoryRing

namespace PrimeGeometry

/-- If two candidates match the same report off their respective suspect
channels, the common good channels determine a unique bounded value. -/
theorem unique_lift {qs : List Int} {m x y : Int}
    (h : TrajectoryRing.Channels qs m)
    (bounds : 0 ≤ x ∧ x < m ∧ 0 ≤ y ∧ y < m)
    (shared : ∀ q ∈ qs, q ∣ x - y) : x = y := by
  obtain ⟨k,hk⟩ := (h.all_iff (x-y)).mp shared
  have hm : 0 ≤ m := by omega
  by_cases hp : 1 ≤ k
  · have e := Int.mul_le_mul_of_nonneg_left hp hm
    rw [Int.mul_one] at e
    omega
  by_cases hn : k ≤ -1
  · have e := Int.mul_le_mul_of_nonneg_left hn hm
    have b : m * (-1) = -m := by grind
    rw [b] at e
    omega
  have hzero : k = 0 := by omega
  rw [hzero, Int.mul_zero] at hk
  omega

theorem mac_bound (a b c : Nat) (ha : a ≤ 104) (hb : b ≤ 104) (hc : c ≤ 104) :
    a*b+c ≤ 10920 ∧ a*b+c < 3*5*7*11*13 := by
  have h : a*b ≤ 104*104 := Nat.mul_le_mul ha hb
  omega

/-- Equality of a pair sum can match at most its two endpoints. -/
theorem reflection_overlap {X Y : Type} (pair : X → X → Y)
    (distinct : ∀ a b c d, pair a b = pair c d → (a = c ∧ b = d) ∨ (a = d ∧ b = c))
    (a b c d e f : X) (ab : pair a b = pair c d) (ef : pair a b = pair e f) :
    a = c ∨ a = e ∨ c = e := by
  rcases distinct a b c d ab with h|h
  · exact Or.inl h.1
  rcases distinct a b e f ef with k|k
  · exact Or.inr (Or.inl k.1)
  exact Or.inr (Or.inr (h.2.symm.trans k.2))

/-- Unique template match under losses and substitutions, given the overlap bound. -/
theorem vote_gap (lost changed good rival : Nat)
    (budget : lost + 2*changed ≤ 10)
    (kept : 13 ≤ good + lost + changed) (cap : rival ≤ 2 + changed) :
    rival < good := by omega

/-- The same score threshold works for all masks with this certified margin. -/
theorem score_gap (ideal measured err : Int) (lo : 5000 ≤ ideal)
    (bound : err ≤ 800) (drift : ideal - measured ≤ 4*err) :
    1000 < measured := by omega

#print axioms unique_lift
#print axioms mac_bound
#print axioms reflection_overlap
#print axioms vote_gap
#print axioms score_gap
end PrimeGeometry
