import Std

/-!
A local estimate for grouping prime powers by an exponent k ≤ r.
It is entirely an inequality on integers. No Diophantine conclusion
for unrestricted triples is assumed or derived.
-/
namespace PrimeDepth

/-- Choose a bucket k and a depth q. The residual depth is v - k*q. -/
def choose (r v : Nat) : Nat × Nat :=
  let m := v / r
  if v % r ≤ m then (r, m) else (v / (m+1), m+1)

/-- At least (r−1)/(r+1) of the excess exponent v−1 is captured. -/
theorem capture (r v : Nat) (hr : 0 < r) (hv : 0 < v) :
    let (k,q) := choose r v
    1 ≤ k ∧ k ≤ r ∧ 1 ≤ q ∧ k*q ≤ v ∧
    (r-1)*(v-1) ≤ (r+1)*((k-1)*q) := by
  let m := v / r
  let t := v % r
  have dec : r*m + t = v := Nat.div_add_mod v r
  have ht : t < r := Nat.mod_lt _ hr
  change (let (k,q) := if t ≤ m then (r,m) else (v/(m+1),m+1)
          1 ≤ k ∧ k ≤ r ∧ 1 ≤ q ∧ k*q ≤ v ∧
          (r-1)*(v-1) ≤ (r+1)*((k-1)*q))
  by_cases h : t ≤ m
  · rw [if_pos h]
    have hm : 1 ≤ m := by
      by_cases h0 : m = 0
      · rw [h0,Nat.mul_zero] at dec
        omega
      · exact Nat.pos_of_ne_zero h0
    refine ⟨hr,Nat.le_refl _,hm,by omega,?_⟩
    have le : v - 1 ≤ (r+1)*m := by
      rw [Nat.add_mul, Nat.one_mul]
      omega
    exact Nat.le_trans (Nat.mul_le_mul_left (r-1) le)
      (Nat.le_of_eq (Nat.mul_left_comm (r-1) (r+1) m))
  · rw [if_neg h]
    let q := m+1
    let k := v/q
    have qpos : 0 < q := Nat.succ_pos m
    have hq : q ≤ v := by omega
    have kpos : 1 ≤ k := (Nat.le_div_iff_mul_le qpos).mpr (by simpa using hq)
    have kr : k ≤ r := Nat.div_le_of_le_mul (by
      change v ≤ q*r
      rw [Nat.mul_comm]
      dsimp [q]
      rw [Nat.mul_add, Nat.mul_one]
      omega)
    refine ⟨kpos,kr,qpos,Nat.div_mul_le_self v q,?_⟩
    have upper : v < k*q + q := by
      have hi := Nat.lt_mul_div_succ v qpos
      rw [Nat.mul_add, Nat.mul_one, Nat.mul_comm q (v/q)] at hi
      exact hi
    have eq : (k-1)*q + q = k*q := by
      rw [← Nat.succ_mul, Nat.succ_eq_add_one, Nat.sub_add_cancel kpos]
    have a : v-1 ≤ (k-1)*q + 2*m := by omega
    have b : (r+1)*m ≤ v-1 := by
      rw [Nat.add_mul,Nat.one_mul]
      omega
    have ha := Nat.mul_le_mul_left (r+1) a
    rw [Nat.mul_add, Nat.mul_left_comm (r+1) 2 m] at ha
    have hb := Nat.mul_le_mul_left 2 b
    have hc : (r+1)*(v-1) = (r-1)*(v-1) + 2*(v-1) := by
      rw [← Nat.add_mul]
      have : r-1+2 = r+1 := by omega
      rw [this]
    change (r-1)*(v-1) ≤ (r+1)*((k-1)*q)
    omega


/-- Entries are (positive depth, nonnegative integer weight).
Allowing zero depths as well is harmless. -/
def excess (xs : List (Nat × Nat)) : Nat :=
  match xs with
  | [] => 0
  | (v,w) :: ys => (v-1)*w + excess ys

def retained (r : Nat) (xs : List (Nat × Nat)) : Nat :=
  match xs with
  | [] => 0
  | (v,w) :: ys =>
      let (k,q) := choose r v
      (k-1)*q*w + retained r ys

theorem total (r : Nat) (xs : List (Nat × Nat)) (hr : 0 < r) :
    (r-1)*excess xs ≤ (r+1)*retained r xs := by
  induction xs with
  | nil => simp [excess,retained]
  | cons x xs ih =>
    obtain ⟨v,w⟩ := x
    obtain ⟨k,q,h⟩ : ∃ k q, choose r v = (k,q) := ⟨_,_,rfl⟩
    have he : (r-1)*(v-1) ≤ (r+1)*((k-1)*q) := by
      by_cases hv : v = 0
      · simp [hv]
      · have hx := capture r v hr (Nat.pos_of_ne_zero hv)
        rw [h] at hx
        exact hx.2.2.2.2
    simp only [excess, retained, h, Nat.mul_add]
    have ht := Nat.mul_le_mul_right w he
    rw [Nat.mul_assoc (r-1), Nat.mul_assoc (r+1)] at ht
    exact Nat.add_le_add ht ih

/-- For odd r≥3 the depth v=r+2 forces a loss of at least two
for every admissible single-bucket assignment. -/
theorem sharp (r k q : Nat) (hr : 3 ≤ r) (odd : r % 2 = 1)
    (hk : 1 ≤ k) (hkr : k ≤ r) (hcap : k*q ≤ r+2) :
    (k-1)*q ≤ r-1 := by
  have eq : (k-1)*q + q = k*q := by
    rw [← Nat.succ_mul, Nat.succ_eq_add_one, Nat.sub_add_cancel hk]
  by_cases h : 3 ≤ q
  · omega
  · have : q = 0 ∨ q = 1 ∨ q = 2 := by omega
    rcases this with h0|h1|h2
    · subst q; simp
    · subst q; omega
    · subst q; omega


def score (p : Nat × Nat) := (p.1-1)*p.2

def admissible (r v : Nat) (p : Nat × Nat) : Prop :=
  1 ≤ p.1 ∧ p.1 ≤ r ∧ 1 ≤ p.2 ∧ p.1*p.2 ≤ v

/-- This optional step keeps any better feasible comparison witness. -/
def better (r v : Nat) (other : Nat × Nat) :=
  if score (choose r v) < score other then other else choose r v

theorem dominates (r v : Nat) (hr : 0 < r) (hv : 0 < v)
    (other : Nat × Nat) (ok : admissible r v other) :
    admissible r v (better r v other) ∧
    score other ≤ score (better r v other) ∧
    (r-1)*(v-1) ≤ (r+1)*score (better r v other) := by
  obtain ⟨k,q,h⟩ : ∃ k q, choose r v = (k,q) := ⟨_,_,rfl⟩
  have cap := capture r v hr hv
  rw [h] at cap
  obtain ⟨hk,hkr,hq,hv',he⟩ := cap
  unfold better
  rw [h]
  split
  · rename_i hn
    exact ⟨ok, Nat.le_refl _, Nat.le_trans he (Nat.mul_le_mul_left _ (Nat.le_of_lt hn))⟩
  · rename_i hn
    exact ⟨⟨hk,hkr,hq,hv'⟩,Nat.le_of_not_lt hn,he⟩


/-- Allow a prime to appear at multiple exponents. An entry (k,q)
uses k*q of its depth and contributes (k-1)*q to the score. -/
def used : List (Nat × Nat) → Nat
  | [] => 0
  | (k,q) :: ys => k*q + used ys

def gain : List (Nat × Nat) → Nat
  | [] => 0
  | (k,q) :: ys => (k-1)*q + gain ys

def bounded (r : Nat) : List (Nat × Nat) → Prop
  | [] => True
  | (k,_) :: ys => 1 ≤ k ∧ k ≤ r ∧ bounded r ys

theorem split_bound (r : Nat) (xs : List (Nat × Nat)) (ok : bounded r xs) :
    r * gain xs ≤ (r-1) * used xs := by
  induction xs with
  | nil => simp [gain, used]
  | cons x xs ih =>
    obtain ⟨k,q⟩ := x
    obtain ⟨hk,hkr,hxs⟩ := ok
    have ha : r*(k-1) ≤ (r-1)*k := by
      rw [Nat.mul_sub, Nat.sub_mul, Nat.mul_one, Nat.one_mul]
      omega
    have hb := Nat.mul_le_mul_right q ha
    rw [Nat.mul_assoc, Nat.mul_assoc (r-1)] at hb
    simp only [gain, used, Nat.mul_add]
    exact Nat.add_le_add hb (ih hxs)

/-- Take exponent r as many times as possible and use one final copy
in the remainder group if needed. -/
def split (r v : Nat) :=
  if v % r = 0 then [(r, v/r)] else [(r,v/r),(v%r,1)]

theorem split_exact (r v : Nat) (hr : 0 < r) :
    bounded r (split r v) ∧ used (split r v) = v ∧
    (r-1)*(v-1) ≤ r * gain (split r v) ∧
    (r-1)*v < r*(gain (split r v)+1) := by
  let m := v / r
  let t := v % r
  have dec : r*m + t = v := Nat.div_add_mod v r
  have ht : t < r := Nat.mod_lt _ hr
  have eq : (r-1)*m + m = r*m := by
    rw [← Nat.succ_mul, Nat.succ_eq_add_one, Nat.sub_add_cancel hr]
  have ev : (r-1)*v + v = r*v := by
    rw [← Nat.succ_mul, Nat.succ_eq_add_one, Nat.sub_add_cancel hr]
  have low : (r-1)*(v-1) = (r-1)*v - (r-1) := by
    rw [Nat.mul_sub, Nat.mul_one]
  unfold split
  by_cases h : v%r = 0
  · rw [if_pos h]
    change t = 0 at h
    have he : (r-1)*v = r*((r-1)*m) := by
      rw [← dec,h,Nat.add_zero,Nat.mul_left_comm]
    simp only [bounded,used,gain,Nat.add_zero]
    change (1 ≤ r ∧ r ≤ r ∧ True) ∧ r*m = v ∧ (r-1)*(v-1) ≤ r*((r-1)*m) ∧ (r-1)*v < r*((r-1)*m+1)
    exact ⟨⟨hr,Nat.le_refl _,trivial⟩,by omega,by omega,by rw [Nat.mul_add,Nat.mul_one]; omega⟩
  · rw [if_neg h]
    have ht' : 1 ≤ t := Nat.pos_of_ne_zero h
    have hg : (r-1)*m + (t-1) + 1 + m = v := by omega
    have hr' := congrArg (fun a => r*a) hg
    rw [Nat.mul_add, Nat.mul_add r (_ + _) 1, Nat.mul_one] at hr'
    simp only [bounded,used,gain,Nat.add_zero,Nat.mul_one]
    change (1 ≤ r ∧ r ≤ r ∧ 1 ≤ t ∧ t ≤ r ∧ True) ∧ r*m+t = v ∧ (r-1)*(v-1) ≤ r*((r-1)*m+(t-1)) ∧ (r-1)*v < r*((r-1)*m+(t-1)+1)
    exact ⟨⟨hr,Nat.le_refl _,ht',Nat.le_of_lt ht,trivial⟩,dec,by omega,
      by rw [Nat.mul_add r (_ + _) 1, Nat.mul_one]; omega⟩

theorem optimal (r v : Nat) (hr : 0 < r) (xs : List (Nat × Nat))
    (ok : bounded r xs) (cap : used xs ≤ v) :
    gain xs ≤ gain (split r v) := by
  have hl := Nat.le_trans (split_bound r xs ok) (Nat.mul_le_mul_left (r-1) cap)
  have hu := (split_exact r v hr).2.2.2
  exact Nat.le_of_lt_succ (Nat.lt_of_mul_lt_mul_left (Nat.lt_of_le_of_lt hl hu))

#print axioms capture
#print axioms total
#print axioms sharp
#print axioms dominates
#print axioms split_exact
#print axioms optimal
end PrimeDepth
