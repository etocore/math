import Std

/-! Discrete pieces of Scaling.md. No numerical or physical assumptions in these lemmas. -/
namespace Scaling

-- Minimize the cumulative signed count when reading primes largest first.
theorem least_prefix (f : Nat → Int) (n : Nat) :
    ∃ r, r ≤ n ∧ ∀ j, j ≤ n → f r ≤ f j := by
  induction n with
  | zero =>
    refine ⟨0, Nat.le_refl _, ?_⟩
    intro j h
    have : j = 0 := by omega
    subst j
    exact Int.le_refl _
  | succ n ih =>
    obtain ⟨r,hr,low⟩ := ih
    by_cases h : f r ≤ f (n+1)
    · refine ⟨r, by omega, ?_⟩
      intro j hj
      by_cases e : j = n+1
      · subst j
        exact h
      exact low j (by omega)
    · refine ⟨n+1, by omega, ?_⟩
      intro j hj
      by_cases e : j = n+1
      · subst j
        exact Int.le_refl _
      have u := low j (by omega)
      omega

theorem balanced_cut (f : Nat → Int) (n t : Nat) (start : f 0 = 0)
    (budget : ∀ i, i ≤ n → (i : Int) - 2*(t : Int) ≤ f i) :
    ∃ r, r ≤ n ∧ r ≤ 2*t ∧ (n : Int) - 2*(t : Int) ≤ f n - f r ∧
      ∀ j, r ≤ j → j ≤ n → 0 ≤ f j - f r := by
  obtain ⟨r,hr,low⟩ := least_prefix f n
  have u := low 0 (Nat.zero_le _)
  have v := budget r hr
  have w := budget n (Nat.le_refl _)
  refine ⟨r,hr,by omega,by omega,?_⟩
  intro j _ hj
  have h := low j hj
  omega

-- Pairing a good modulus g with a bad modulus b preserves the product bound.
theorem pair_step (N D K g b : Nat) (prev : D*D*K ≤ N) (order : b ≤ g) :
    (D*b)*(D*b)*K ≤ N*g*b := by
  calc
    (D*b)*(D*b)*K = (D*D*K)*b*b := by grind
    _ ≤ N*g*b := Nat.mul_le_mul_right _ (Nat.mul_le_mul prev order)

-- For rational candidates of height at most R the nonzero cross product
-- has magnitude at least one. This proves separation without division.
theorem separated (a b c d R : Int) (hb : 0 < b) (hd : 0 < d)
    (ub : b ≤ R) (ud : d ≤ R) (ne : a*d ≠ c*b) :
    b*d ≤ R*R*(a*d-c*b) ∨ b*d ≤ R*R*(c*b-a*d) := by
  have br := Int.mul_le_mul_of_nonneg_right ub (show 0 ≤ d by omega)
  have dr := Int.mul_le_mul_of_nonneg_left ud (show 0 ≤ R by omega)
  have pos : 0 ≤ R*R := Int.mul_nonneg (by omega) (by omega)
  by_cases h : 1 ≤ a*d-c*b
  · have e := Int.mul_le_mul_of_nonneg_left h pos
    rw [Int.mul_one] at e
    omega
  · have e := Int.mul_le_mul_of_nonneg_left (show 1 ≤ c*b-a*d by omega) pos
    rw [Int.mul_one] at e
    omega

-- Angles in units of 1/64 turn. A 5/32-turn budget still gives strict
-- separation of the two branches, at distance 1/2 from each other.
theorem half_turn (localErr fineErr : Int)
    (h : -10 ≤ localErr ∧ localErr ≤ 10) (k : -10 ≤ fineErr ∧ fineErr ≤ 10) :
    -32 < 2*localErr-fineErr ∧ 2*localErr-fineErr < 32 := by omega

-- The same bound without requiring quantized errors.
theorem lift_margin (a b scale : Int) (pos : 0 < scale)
    (h : -5*scale ≤ 32*a ∧ 32*a ≤ 5*scale)
    (k : -5*scale ≤ 32*b ∧ 32*b ≤ 5*scale) :
    -scale < 4*a-2*b ∧ 4*a-2*b < scale := by omega

-- If the label is computed from the received word, restore it before
-- undoing the label update. No measurement history enters the inverse.
theorem reversible {X R : Type} (label : X → R) (toggle : R → R → R)
    (shift restore : R → X → X)
    (twice : ∀ a b, toggle a (toggle a b) = b)
    (cancel : ∀ r x, restore r (shift r x) = x) (x : X) (r : R) :
    let s := toggle (label x) r
    let y := restore s (shift s x)
    (y, toggle (label y) s) = (x,r) := by
  simp [cancel, twice]

#print axioms least_prefix
#print axioms balanced_cut
#print axioms pair_step
#print axioms separated
#print axioms half_turn
#print axioms lift_margin
#print axioms reversible
end Scaling
