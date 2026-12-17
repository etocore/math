import Skolem

/-!
A finite zero and sign test after a single, exact second-difference check
on three whole states. Coefficients follow ModularSkolem.step.
-/
namespace ModularSkolem.Affine

def extrap (x y : Int) := 2*y - x

def cert (c u : State) (b q : Nat) : Bool :=
  decide (0 < q) &&
    decide (orbit c u (b+q+q) = List.zipWith extrap (orbit c u b) (orbit c u (b+q)))

theorem orbit_length (c u : State) (n : Nat) : (orbit c u n).length = c.length := by
  induction n with
  | zero => simp [orbit,start]
  | succ n ih =>
    rw [orbit,step]
    split
    · rename_i hc; simp at hc; simp [hc]
    · rename_i hc
      have : c.length ≠ 0 := by simpa using hc
      simp [ih]
      omega

theorem dot_linear (c x y : State) (h : x.length = y.length) :
    dot c (List.zipWith extrap x y) = extrap (dot c x) (dot c y) := by
  induction c generalizing x y with
  | nil => simp [dot,extrap]
  | cons z c ih =>
    cases x <;> cases y
    · simp [dot,extrap]
    · simp at h
    · simp at h
    · rename_i x xs y ys
      change z * extrap x y + dot c (List.zipWith extrap xs ys) =
        extrap (z*x + dot c xs) (z*y + dot c ys)
      rw [ih _ _ (by simpa using h)]
      unfold extrap
      grind

theorem step_linear (c x y : State) (h : x.length = y.length) :
    step c (List.zipWith extrap x y) = List.zipWith extrap (step c x) (step c y) := by
  have ht : x.tail.length = y.tail.length := by simp [h]
  unfold step
  split
  · simp
  · rw [List.tail_zipWith,List.reverse_zipWith h,List.zipWith_append ht,
        dot_linear _ _ _ (by simp [h])]
    rfl

theorem head_linear (x y : State) (h : x.length = y.length) :
    (List.zipWith extrap x y).headD 0 = extrap (x.headD 0) (y.headD 0) := by
  cases x <;> cases y <;> simp_all [extrap]

variable {c u : State} {b q : Nat}

theorem propagate (h : cert c u b q = true) (i : Nat) :
    orbit c u (b+i+q+q) = List.zipWith extrap (orbit c u (b+i)) (orbit c u (b+i+q)) := by
  simp only [cert,Bool.and_eq_true,decide_eq_true_eq] at h
  induction i with
  | zero => exact h.2
  | succ i ih =>
    rw [show b+i.succ+q+q = (b+i+q+q)+1 by omega,
        show b+i.succ+q = (b+i+q)+1 by omega, show b+i.succ = b+i+1 by omega,
        orbit,orbit,orbit,ih,step_linear _ _ _ (by simp [orbit_length])]

theorem second (h : cert c u b q = true) (i : Nat) :
    term c u (b+i+q+q) = 2*term c u (b+i+q) - term c u (b+i) := by
  unfold term
  rw [propagate h,head_linear _ _ (by simp [orbit_length])]
  rfl

def slope (c u : State) (b q r : Nat) := term c u (b+r+q) - term c u (b+r)

theorem affine (h : cert c u b q = true) (r k : Nat) :
    term c u (b+r+q*k) = term c u (b+r) + (k : Int) * slope c u b q r := by
  induction k using Nat.strongRecOn with
  | ind k ih =>
    match k with
    | 0 => simp
    | 1 => simp [slope]; omega
    | k+2 =>
      have h1 := ih (k+1) (by omega)
      have h0 := ih k (by omega)
      have h2 := second h (r+q*k)
      rw [show b+(r+q*k) = b+r+q*k by omega,
          show b+r+q*k+q+q = b+r+q*(k+2) by grind,
          show b+r+q*k+q = b+r+q*(k+1) by grind, h1,h0] at h2
      rw [h2]
      simp
      grind


theorem decompose (h : cert c u b q = true) {n : Nat} (hn : b ≤ n) :
    ∃ r k, r < q ∧ n = b+r+q*k := by
  simp only [cert,Bool.and_eq_true,decide_eq_true_eq] at h
  refine ⟨(n-b)%q,(n-b)/q,Nat.mod_lt _ h.1,?_⟩
  have := Nat.mod_add_div (n-b) q
  omega

def root (a d : Int) : Bool :=
  decide (a + (((-a / d).toNat : Nat) : Int) * d = 0)

theorem root_iff (a d : Int) :
    root a d = true ↔ ∃ k : Nat, a + (k : Int)*d = 0 := by
  simp only [root,decide_eq_true_eq]
  constructor
  · exact fun h => ⟨_,h⟩
  · rintro ⟨k,h⟩
    by_cases hz : d = 0
    · simp [hz] at h ⊢; exact h
    · have hd : -a / d = (k : Int) := Int.ediv_eq_of_eq_mul_left hz (by omega)
      rw [hd]
      simpa using h

def hasZero (c u : State) (b q : Nat) : Bool :=
  (List.range b).any (fun i => decide (term c u i = 0)) ||
  (List.range q).any (fun r => root (term c u (b+r)) (slope c u b q r))

theorem zero_iff (h : cert c u b q = true) :
    hasZero c u b q = true ↔ ∃ n, term c u n = 0 := by
  simp only [hasZero,Bool.or_eq_true,List.any_eq_true,List.mem_range,
    decide_eq_true_eq,root_iff]
  constructor
  · rintro (⟨n,_,hz⟩ | ⟨r,_,k,hz⟩)
    · exact ⟨n,hz⟩
    · exact ⟨b+r+q*k,(affine h r k).trans hz⟩
  · rintro ⟨n,hz⟩
    by_cases hn : n < b
    · exact .inl ⟨n,hn,hz⟩
    obtain ⟨r,k,hr,rfl⟩ := decompose h (by omega : b ≤ n)
    exact .inr ⟨r,hr,k,(affine h r k).symm.trans hz⟩

def nonnegative (c u : State) (b q : Nat) : Bool :=
  (List.range b).all (fun i => decide (0 ≤ term c u i)) &&
  (List.range q).all (fun r => decide (0 ≤ term c u (b+r) ∧ 0 ≤ slope c u b q r))

theorem sign_iff (h : cert c u b q = true) :
    nonnegative c u b q = true ↔ ∀ n, 0 ≤ term c u n := by
  simp only [nonnegative,Bool.and_eq_true,List.all_eq_true,List.mem_range,
    decide_eq_true_eq]
  constructor
  · rintro ⟨he,ht⟩ n
    by_cases hn : n < b
    · exact he n hn
    obtain ⟨r,k,hr,rfl⟩ := decompose h (by omega : b ≤ n)
    rw [affine h]
    exact Int.add_nonneg (ht r hr).1 (Int.mul_nonneg (by omega) (ht r hr).2)
  · intro ha
    refine ⟨fun i _ => ha i, fun r _ => ⟨ha _,?_⟩⟩
    let k := (term c u (b+r)).toNat+1
    have hn := ha (b+r+q*k)
    rw [affine h] at hn
    by_cases hd : 0 ≤ slope c u b q r
    · exact hd
    have hl : (k : Int)*slope c u b q r ≤ (k : Int)*(-1) :=
      Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    simp only [Int.mul_neg, Int.mul_one] at hl
    unfold k at *
    omega

theorem linear_case :
    (¬ ∃ n, term [2,-1] [1,2] n = 0) ∧
    (∀ n, 0 ≤ term [2,-1] [1,2] n) := by
  have h : cert [2,-1] [1,2] 0 1 = true := by decide
  rw [← zero_iff h, ← sign_iff h]
  decide

theorem late_hit : ∃ n, term [2,-1] [-1000000,-999999] n = 0 := by
  have h : cert [2,-1] [-1000000,-999999] 0 1 = true := by decide
  exact (zero_iff h).mp (by decide)

/-- On each infinite progression there is either a permanent zero,
one explicitly located hit, or no hit. -/
theorem exact_tail (h : cert c u b q = true) (r k : Nat) :
    term c u (b+r+q*k) = 0 ↔
      (term c u (b+r) = 0 ∧ slope c u b q r = 0) ∨
      (root (term c u (b+r)) (slope c u b q r) = true ∧
       k = (-term c u (b+r) / slope c u b q r).toNat) := by
  rw [affine h]
  generalize term c u (b+r) = a
  generalize slope c u b q r = d
  constructor
  · intro hz
    by_cases hd : d = 0
    · exact .inl ⟨by simpa [hd] using hz,hd⟩
    · have hq : -a / d = (k : Int) := Int.ediv_eq_of_eq_mul_left hd (by omega)
      exact .inr ⟨(root_iff a d).mpr ⟨k,hz⟩,by rw [hq]; simp⟩
  · rintro (⟨rfl,rfl⟩ | ⟨hr,rfl⟩)
    · simp
    · exact of_decide_eq_true hr

theorem million_index (n : Nat) :
    term [2,-1] [-1000000,-999999] n = 0 ↔ n = 1000000 := by
  have h : cert [2,-1] [-1000000,-999999] 0 1 = true := by decide
  have e := affine h 0 n
  have h0 : term [2,-1] [-1000000,-999999] (0+0) = -1000000 := by decide
  have h1 : slope [2,-1] [-1000000,-999999] 0 1 0 = 1 := by decide
  rw [h0,h1, Nat.one_mul,Nat.zero_add] at e
  rw [e,Int.mul_one]
  omega


#print axioms exact_tail
#print axioms million_index
#print axioms affine
#print axioms zero_iff
#print axioms sign_iff
#print axioms linear_case
#print axioms late_hit

end ModularSkolem.Affine

