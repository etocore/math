import Arithmetic

/-!
Some quantitative consequences, and a limitation, of prime-power observations.
The radical is specified by its divisibility universal property on positive inputs.
This file needs only Std and the earlier PartitionGeometry module.
-/
namespace CollisionAbc
open PartitionGeometry

def Covers (n r : Nat) : Prop := ∀ p, Prime p → p ∣ n → p ∣ r

def Radical (n r : Nat) : Prop :=
  0 < r ∧ Covers n r ∧ ∀ s, Covers n s → r ∣ s

/-- The least positive cover in the usual order divides every cover. -/
theorem radical_of_cover {n x : Nat} (hx : 0 < x) (h : Covers n x) :
    ∃ r, Radical n r := by
  induction x using Nat.strongRecOn with
  | ind x ih =>
    by_cases e : ∃ t, 0 < t ∧ Covers n t ∧ t < x
    · obtain ⟨t,ht,hc,lt⟩ := e
      exact ih t lt ht hc
    refine ⟨x,hx,h,?_⟩
    intro s hs
    have hg : Covers n (Nat.gcd x s) :=
      fun p hp hd => Nat.dvd_gcd (h p hp hd) (hs p hp hd)
    have he : x ≤ Nat.gcd x s := Nat.le_of_not_lt
      (fun lt => e ⟨_, Nat.gcd_pos_of_pos_left s hx, hg, lt⟩)
    exact Nat.gcd_eq_left_iff_dvd.mp
      (Nat.le_antisymm (Nat.le_of_dvd hx (Nat.gcd_dvd_left x s)) he)

theorem radical_exists {n : Nat} (hn : 0 < n) : ∃ r, Radical n r :=
  radical_of_cover hn (fun _ _ h => h)

theorem radical_unique {n r s : Nat} (hr : Radical n r) (hs : Radical n s) :
    r = s := Nat.dvd_antisymm (hr.2.2 s hs.2.1) (hs.2.2 r hr.2.1)

/-- An excess factor only needs to cover depths strictly beyond two. -/
def Tail (n E : Nat) : Prop :=
  ∀ p, Prime p → ∀ k : Nat, p^(k+2) ∣ n → p^k ∣ E

def CubeFree (n : Nat) : Prop := ∀ p, Prime p → ¬ p^3 ∣ n

theorem cube_tail {n : Nat} (h : CubeFree n) : Tail n 1 := by
  intro p hp k hd
  cases k with
  | zero => simp
  | succ k => exact False.elim (h p hp (Nat.dvd_trans (Nat.pow_dvd_pow p (by omega : 3 ≤ k.succ+2)) hd))

theorem recover {n D E : Nat} (cover : Covers n D) (tail : Tail n E) :
    n ∣ D^2 * E := by
  apply divisibility
  intro p hp k hk hd
  have hpD := cover p hp (Nat.dvd_trans
    (by simpa using (Nat.pow_dvd_pow p hk)) hd)
  have hsq : p^2 ∣ D^2 := (Nat.pow_dvd_pow_iff (by decide : 2 ≠ 0)).mpr hpD
  by_cases le : k ≤ 2
  · exact Nat.dvd_mul_right_of_dvd (Nat.dvd_trans (Nat.pow_dvd_pow p le) hsq) E
  obtain ⟨j,hj⟩ := Nat.exists_eq_add_of_le (by omega : 2 ≤ k)
  have ht := tail p hp j (by rw [Nat.add_comm j 2, ← hj]; exact hd)
  rw [hj, Nat.pow_add]
  exact Nat.mul_dvd_mul hsq ht

/-- For a primitive sum, primes spent on a cannot recur on b or c. -/
theorem remaining_cover {a b c A D : Nat}
    (cop : Nat.gcd a b = 1) (sum : a+b=c) (left : A ∣ a)
    (cover : Covers (a*b*c) (A*D)) : Covers (b*c) D := by
  intro p hp h
  have no : ¬ p ∣ A := by
    intro hA
    have ha := Nat.dvd_trans hA left
    have hb : p ∣ b := by
      by_cases dv : p ∣ b
      · exact dv
      have hc := removePrime hp dv h
      rw [← sum] at hc
      exact (Nat.dvd_add_iff_right ha).mpr hc
    have hg := Nat.dvd_gcd ha hb
    rw [cop] at hg
    have := Nat.eq_one_of_dvd_one hg
    have := hp.1
    omega
  exact removePrime hp no
    (cover p hp (by rw [Nat.mul_assoc]; exact Nat.dvd_mul_left_of_dvd h a))

/-- The height estimate in integer units. -/
theorem weighted {a b c A D E : Nat} (ord : a ≤ b) (sum : a+b=c)
    (cop : Nat.gcd a b = 1) (left : A ∣ a) (rd : Radical (a*b*c) (A*D))
    (hE : 0 < E) (tail : Tail (b*c) E) : c^2 ≤ 2 * (D^2 * E) := by
  have cv := remaining_cover cop sum left rd.2.1
  have hD : 0 < D := Nat.pos_of_ne_zero (by
    intro e
    have := rd.1
    simp [e] at this)
  have hbc := Nat.le_of_dvd (Nat.mul_pos (Nat.pow_pos hD) hE) (recover cv tail)
  calc
    c^2 = c*c := Nat.pow_two c
    _ ≤ (2*b)*c := Nat.mul_le_mul_right c (by omega)
    _ ≤ 2 * (D^2 * E) := by rw [Nat.mul_assoc]; exact Nat.mul_le_mul_left 2 hbc

/-- If the two largest entries are cube-free we have c ≤ sqrt(2) rad(abc).
The product condition is equivalent for a primitive triple. -/
theorem cubefree_abc {a b c R : Nat} (ord : a ≤ b) (sum : a+b=c)
    (cop : Nat.gcd a b = 1) (rd : Radical (a*b*c) R) (h : CubeFree (b*c)) :
    c^2 ≤ 2 * R^2 := by
  have r : Radical (a*b*c) (1*R) := by simpa
  simpa using weighted ord sum cop (Nat.one_dvd a) r (by decide : 0 < 1) (cube_tail h)

/-- d = n+1 in the rational abc target. This criterion charges extra layers
against support on the smaller summand and the allowed exponent slack. -/
theorem depth_budget {a b c A D E d : Nat} (ord : a ≤ b) (sum : a+b=c)
    (cop : Nat.gcd a b = 1) (left : A ∣ a) (rd : Radical (a*b*c) (A*D))
    (hE : 0 < E) (tail : Tail (b*c) E) (_hd : 0 < d)
    (budget : E^d ≤ (A^2)^d * (A*D)^2) :
    (c^d)^2 ≤ 2^d * ((A*D)^(d+1))^2 := by
  have h := Nat.pow_le_pow_left (weighted ord sum cop left rd hE tail) d
  have swap (x : Nat) : (x^d)^2 = (x^2)^d := by
    rw [← Nat.pow_mul, Nat.mul_comm d 2, Nat.pow_mul]
  rw [swap]
  refine Nat.le_trans h ?_
  rw [Nat.mul_pow,Nat.mul_pow (D^2)]
  apply Nat.mul_le_mul_left
  refine Nat.le_trans (Nat.mul_le_mul_left _ budget) ?_
  rw [Nat.pow_succ (A*D) d, Nat.mul_pow ( (A*D)^d), swap, Nat.mul_pow A D, Nat.mul_pow (A^2)]
  exact Nat.le_of_eq (by ac_rfl)

/-- The product of the distinct primes has the same first-level membership
as the number. A cover can be read from incidence alone. -/
theorem reads_cover (x R : Nat) :
    Covers x R ↔ ∀ (p : Nat) (hp : Prime p),
      rel ⟨p,1,hp,by decide⟩ (x : Int) 0 →
      rel ⟨p,1,hp,by decide⟩ (R : Int) 0 := by
  simp [Covers, rel]

/-- Cube-freeness is exactly rejection of the third layer at every prime. -/
theorem reads_cubefree (x : Nat) :
    CubeFree x ↔ ∀ (p : Nat) (hp : Prime p),
      ¬ rel ⟨p,3,hp,by decide⟩ (x : Int) 0 := by
  simp [CubeFree, rel]

/-- Combine the partition addition relation with a depth restriction on
the two larger terms. No estimate of this strength holds in general. -/
theorem incidence_abc {a b c R : Nat} (ord : a ≤ b)
    (sum : Plus rel 0 (a : Int) (b : Int) (c : Int)) (cop : Nat.gcd a b = 1)
    (rd : Radical (a*b*c) R)
    (h : ∀ (p : Nat) (hp : Prime p), ¬ rel ⟨p,3,hp,by decide⟩ ((b*c : Nat) : Int) 0) :
    c^2 ≤ 2 * R^2 := by
  rw [plus_iff] at sum
  exact cubefree_abc ord (by omega) cop rd ((reads_cubefree _).mpr h)

/-- A standard family showing why epsilon cannot simply be set to zero.
The output t satisfies 3^(2^n) - 1 = 2^(n+1) t. -/
theorem large_gap (n : Nat) :
    ∃ t : Nat, 0 < t ∧ (1 + 2^(n+1)*t = 3^(2^n)) := by
  induction n with
  | zero => exact ⟨1, by decide, by decide⟩
  | succ n ih =>
    obtain ⟨t,ht,e⟩ := ih
    refine ⟨t * (1 + 2^n*t),Nat.mul_pos ht (by omega),?_⟩
    rw [Nat.pow_succ 2 n, Nat.pow_mul 3, ← e]
    rw [Nat.pow_succ 2 (n+1), Nat.pow_succ 2 n]
    grind

private theorem cover_power {m : Nat} : Covers (3^m) 3 := by
  intro p hp
  induction m with
  | zero =>
    simp only [Nat.pow_zero, Nat.dvd_one]
    have := hp.1
    omega
  | succ m ih =>
    intro h
    by_cases e : p ∣ 3
    · exact e
    rw [Nat.pow_succ'] at h
    exact ih (removePrime hp e h)

private theorem cover_two {n t : Nat} : Covers (2^n*t) (2*t) := by
  intro p hp
  induction n with
  | zero =>
    rw [Nat.pow_zero,Nat.one_mul]
    exact fun h => Nat.dvd_mul_left_of_dvd h 2
  | succ n ih =>
    intro h
    rw [Nat.pow_succ',Nat.mul_assoc] at h
    by_cases e : p ∣ 2
    · exact Nat.dvd_mul_right_of_dvd e t
    exact ih (removePrime hp e h)

theorem ratio_family (n : Nat) :
    ∃ b c R : Nat, 0 < b ∧ Nat.gcd 1 b = 1 ∧ 1+b=c ∧ c=3^(2^n) ∧
      Radical (1*b*c) R ∧ 2^n * R < 3*c := by
  obtain ⟨t,ht,eq⟩ := large_gap n
  let b := 2^(n+1)*t
  let c : Nat := 3^(2^n)
  have hb : 0 < b := Nat.mul_pos (Nat.pow_pos (by decide : 0 < 2)) ht
  have hc : 0 < c := Nat.pow_pos (by decide)
  obtain ⟨R,rad⟩ := radical_exists (Nat.mul_pos (Nat.mul_pos (by decide : 0 < 1) hb) hc)
  have cv : Covers (1*b*c) (2*t*3) := by
    rw [Nat.one_mul]
    intro p hp h
    by_cases e : p ∣ b
    · exact Nat.dvd_mul_right_of_dvd (cover_two p hp e) 3
    exact Nat.dvd_mul_left_of_dvd (cover_power p hp (removePrime hp e h)) _
  have hr := Nat.le_of_dvd (Nat.mul_pos (Nat.mul_pos (by decide : 0 < 2) ht)
    (by decide : 0 < 3)) (rad.2.2 _ cv)
  refine ⟨b,c,R,hb,by simp,eq,rfl,rad,?_⟩
  calc
    2^n * R ≤ 2^n * (2*t*3) := Nat.mul_le_mul_left _ hr
    _ = 3*b := by unfold b; rw [Nat.pow_succ]; ac_rfl
    _ < 3*c := by change 1+b=c at eq; omega

theorem no_linear_abc (K : Nat) :
    ∃ b c R : Nat, 0 < b ∧ Nat.gcd 1 b = 1 ∧ 1+b=c ∧ Radical (1*b*c) R ∧ K*R < c := by
  obtain ⟨b,c,R,hb,hcop,he,_,rd,hi⟩ := ratio_family (3*K)
  have ht := Nat.mul_le_mul_right R (Nat.le_of_lt (Nat.lt_two_pow_self (n:=3*K)))
  rw [Nat.mul_assoc 3 K R] at ht
  exact ⟨b,c,R,hb,hcop,he,rd,by omega⟩

#print axioms radical_exists
#print axioms radical_unique
#print axioms reads_cover
#print axioms incidence_abc
#print axioms depth_budget
#print axioms ratio_family
#print axioms no_linear_abc
/-- A factor K, however large, cannot make the budget at d = 3 universal.
Take a = 1 and c = 2^(n+2). Any support on a is necessarily A = 1. -/
theorem budget_obstruction (K : Nat) :
    ∃ b c R : Nat, 0 < b ∧ Nat.gcd 1 b = 1 ∧ 1+b=c ∧ Radical (1*b*c) R ∧
      ∀ E : Nat, 0 < E → Tail (b*c) E → K * R^2 < E^3 := by
  let n := 64*K
  let t := 2^n
  let c := 2^(n+2)
  let b := c-1
  have ht : 64*K < t := Nat.lt_two_pow_self
  have hc : c = t * 4 := Nat.pow_add 2 n 2
  have hb : 0 < b := by unfold b; omega
  have eq : 1+b=c := by unfold b; omega
  obtain ⟨R,hr⟩ := radical_exists (Nat.mul_pos (Nat.mul_pos (by decide : 0 < 1) hb)
    (by omega : 0 < c))
  refine ⟨b,c,R,hb,by simp,eq,hr,?_⟩
  have cv : Covers (1*b*c) (2*b) := by
    rw [Nat.one_mul, Nat.mul_comm b c]
    exact cover_two
  have hR : R ≤ 8*t := by
    have := Nat.le_of_dvd (by omega : 0 < 2*b) (hr.2.2 _ cv)
    omega
  intro E hE tail
  have hEt : t ≤ E := Nat.le_of_dvd hE (tail 2 twoPrime n (Nat.dvd_mul_left c b))
  calc
    K * R^2 ≤ K * (8*t)^2 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hR 2)
    _ = (64*K)*t^2 := by rw [Nat.mul_pow]; change K*(64*t^2) = _; ac_rfl
    _ < t*t^2 := Nat.mul_lt_mul_of_pos_right ht (Nat.pow_pos (by omega))
    _ = t^3 := Nat.pow_succ'.symm
    _ ≤ E^3 := Nat.pow_le_pow_left hEt 3

#print axioms budget_obstruction

end CollisionAbc
