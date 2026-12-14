import Std

/-!
Arithmetic in the incidence structure of prime-power congruences.
Tested with Lean 4.32.1 and Std. No dependency on Mathlib.

The observation language below sees two points o and u and
a family of binary relations E. It never evaluates arithmetic on a point,
never inspects an index, and never compares the sizes of two classes.
-/
namespace PartitionGeometry
section Language
variable {X I : Type} (E : I → X → X → Prop)

def Same (a b c d : X) : Prop :=
  ∀ i, E i a b ↔ E i c d

def Coincide (a b : X) : Prop := Same E a b a a

def Plus (o a b c : X) : Prop :=
  Same E a o c b ∧ Same E b o c a ∧ (Coincide E c o → Coincide E a b → Coincide E a o)

def Square (o u x y : X) : Prop :=
  ∃ nx nu, Plus E o x nx o ∧ Plus E o u nu o ∧
    (∀ i, E i y x ↔ E i x o ∨ E i x u) ∧
    (∀ i, E i y nx ↔ E i x o ∨ E i x nu)

def Times (o u a b c : X) : Prop :=
  ∃ s t ss tt d q, Plus E o a b s ∧ Plus E o b t a ∧
    Square E o u s ss ∧ Square E o u t tt ∧
    Plus E o c c d ∧ Plus E o d d q ∧ Plus E o tt q ss
end Language

/- Elementary number theory in the standard library. -/
def Prime (p : Nat) : Prop :=
  1 < p ∧ ∀ d, d ∣ p → d = 1 ∨ d = p

theorem twoPrime : Prime 2 := by
  refine ⟨by decide, ?_⟩
  intro d hd
  have h := Nat.le_of_dvd (by decide : 0 < 2) hd
  have h0 : d ≠ 0 := by intro hz; subst d; simp at hd
  omega

theorem hasPrime {n : Nat} (hn : 1 < n) : ∃ p, Prime p ∧ p ∣ n := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases h : Prime n
    · exact ⟨n, h, Nat.dvd_refl n⟩
    have h' : ¬ ∀ d, d ∣ n → d = 1 ∨ d = n := fun t => h ⟨hn, t⟩
    obtain ⟨d, hd⟩ := Classical.not_forall.mp h'
    have dv : d ∣ n := by
      apply Classical.byContradiction; intro bad
      exact hd (fun hv => False.elim (bad hv))
    have hn1 : d ≠ 1 := fun e => hd (fun _ => .inl e)
    have hne : d ≠ n := fun e => hd (fun _ => .inr e)
    have h0 : d ≠ 0 := by intro hz; subst d; simp at dv; omega
    have := Nat.le_of_dvd (by omega : 0 < n) dv
    obtain ⟨p,hp,hpd⟩ := ih d (by omega) (by omega)
    exact ⟨p,hp,Nat.dvd_trans hpd dv⟩

theorem removePrime {p m n : Nat} (hp : Prime p) (hm : ¬ p ∣ m)
    (h : p ∣ m*n) : p ∣ n := by
  have hm0 : 0 < m := by
    apply Classical.byContradiction; intro bad
    have : m = 0 := by omega
    simp [this] at hm
  have hg : Nat.gcd m p = 1 := by
    rcases hp.2 _ (Nat.gcd_dvd_right m p) with e | e
    · exact e
    · have hd := Nat.gcd_dvd_left m p
      rw [e] at hd
      exact False.elim (hm hd)
  have he := Nat.lcm_dvd (Nat.dvd_mul_right m n) h
  rw [Nat.lcm_eq_mul_iff.mpr (.inr (.inr hg))] at he
  exact (Nat.mul_dvd_mul_iff_left hm0).mp he

theorem removePower {p k m n : Nat} (hp : Prime p) (hm : ¬ p ∣ m)
    (h : p^k ∣ m*n) : p^k ∣ n := by
  induction k generalizing n with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ'] at h ⊢
    have h1 := removePrime hp hm (Nat.dvd_trans (Nat.dvd_mul_right p _) h)
    obtain ⟨t, ht⟩ := h1
    rw [ht, Nat.mul_left_comm] at h
    have hpos := Nat.lt_trans (by decide : 0 < 1) hp.1
    rw [ht]
    exact (Nat.mul_dvd_mul_iff_left hpos).mpr (ih ((Nat.mul_dvd_mul_iff_left hpos).mp h))

/-- Every divisor is detected by the collection of prime-power divisors.
The case of zero is included. -/
theorem divisibility {a b : Nat}
    (h : ∀ p, Prime p → ∀ k : Nat, 0 < k → p^k ∣ a → p^k ∣ b) : a ∣ b := by
  induction a using Nat.strongRecOn generalizing b with
  | ind a ih =>
    by_cases ha : a = 0
    · subst a
      by_cases hb : b = 0
      · simp [hb]
      have h1 := h 2 twoPrime b (by omega) (Nat.dvd_zero _)
      have h2 := Nat.le_of_dvd (by omega : 0 < b) h1
      exact False.elim ((Nat.not_le_of_lt Nat.lt_two_pow_self) h2)
    by_cases ha1 : a = 1
    · simp [ha1]
    obtain ⟨p,hp,dv⟩ := hasPrime (by omega : 1 < a)
    have dv' : p ∣ b := by simpa using h p hp 1 (by decide) (by simpa using dv)
    obtain ⟨a',ea⟩ := dv
    obtain ⟨b',eb⟩ := dv'
    have hpos : 0 < p := Nat.lt_trans (by decide : 0 < 1) hp.1
    have ha' : 0 < a' := by
      apply Classical.byContradiction; intro bad
      have e : a' = 0 := by omega
      simp [e] at ea
      contradiction
    have lt : a' < a := by
      rw [ea]
      simpa using Nat.mul_lt_mul_of_pos_right hp.1 ha'
    rw [ea, eb]
    apply (Nat.mul_dvd_mul_iff_left hpos).mpr
    apply ih a' lt
    intro q hq k hk hd
    by_cases e : q = p
    · subst q
      have H := h p hp (k+1) (by omega) (by
        rw [ea, Nat.pow_succ']
        exact (Nat.mul_dvd_mul_iff_left hpos).mpr hd)
      rw [eb,Nat.pow_succ'] at H
      exact (Nat.mul_dvd_mul_iff_left hpos).mp H
    · have hn : ¬ q ∣ p := by
        intro hf
        rcases hp.2 q hf with e1 | e2
        · have := hq.1; omega
        · contradiction
      have H := h q hq k hk (by rw [ea]; exact Nat.dvd_mul_left_of_dvd hd p)
      rw [eb] at H
      exact removePower hq hn H

/-- The realization. Only this part refers to the numerical moduli. -/
structure Level where
  p : Nat
  k : Nat
  prime : Prime p
  pos : 0 < k

def rel (i : Level) (a b : Int) : Prop := i.p ^ i.k ∣ (a-b).natAbs

theorem matchAbs {x y : Int} :
    (∀ i : Level, i.p^i.k ∣ x.natAbs ↔ i.p^i.k ∣ y.natAbs) ↔ x = y ∨ x = -y := by
  rw [← Int.natAbs_eq_natAbs_iff]
  constructor
  · intro h
    exact Nat.dvd_antisymm
      (divisibility (fun p hp k hk => (h ⟨p,k,hp,hk⟩).mp))
      (divisibility (fun p hp k hk => (h ⟨p,k,hp,hk⟩).mpr))
  · intro h
    simp [h]

theorem same_iff (a b c d : Int) :
    Same rel a b c d ↔ a-b = c-d ∨ a-b = -(c-d) := matchAbs

theorem plus_iff (a b c : Int) : Plus rel 0 a b c ↔ c = a+b := by
  unfold Plus
  unfold Coincide
  simp only [same_iff]
  omega

/-- A prime power dividing the product of two consecutive integers divides
one of them. Units and zero require no exceptions. -/
theorem consecutive (i : Level) (x z : Int) (hz : x-z = 1 ∨ x-z = -1) :
    i.p^i.k ∣ (x*z).natAbs ↔ i.p^i.k ∣ x.natAbs ∨ i.p^i.k ∣ z.natAbs := by
  rw [Int.natAbs_mul]
  constructor
  · intro h
    by_cases hx : i.p ∣ x.natAbs
    · have hn : ¬i.p ∣ z.natAbs := by
        intro hz'
        have ux : (i.p : Int) ∣ x := Int.natAbs_dvd_natAbs.mp (by simpa using hx)
        have uz : (i.p : Int) ∣ z := Int.natAbs_dvd_natAbs.mp (by simpa using hz')
        have H := Int.natAbs_dvd_natAbs.mpr (Int.dvd_sub ux uz)
        have he : (x-z).natAbs = 1 := by omega
        rw [he,Int.natAbs_natCast] at H
        have := Nat.eq_one_of_dvd_one H
        have hh := i.prime.1
        omega
      rw [Nat.mul_comm] at h
      exact .inl (removePower i.prime hn h)
    · exact .inr (removePower i.prime hx h)
  · rintro (h | h)
    · exact Nat.dvd_mul_right_of_dvd h _
    · exact Nat.dvd_mul_left_of_dvd h _

theorem union_iff (x y e : Int) (he : e = 1 ∨ e = -1) :
    (∀ i, rel i y (e*x) ↔ rel i x 0 ∨ rel i x e) ↔
      y-e*x = x*(x-e) ∨ y-e*x = -(x*(x-e)) := by
  rw [← matchAbs]
  apply forall_congr'
  intro i
  unfold rel
  rw [Int.sub_zero,consecutive i x (x-e) (by omega)]

theorem square_iff (x y : Int) : Square rel 0 1 x y ↔ y = x*x := by
  have minus : (∀ i, rel i y x ↔ rel i x 0 ∨ rel i x 1) ↔
      y-x = x*(x-1) ∨ y-x = -(x*(x-1)) := by
    simpa using union_iff x y 1 (.inl rfl)
  have plus : (∀ i, rel i y (-x) ↔ rel i x 0 ∨ rel i x (-1)) ↔
      y-(-x) = x*(x-(-1)) ∨ y-(-x) = -(x*(x-(-1))) := by
    simpa using union_iff x y (-1) (.inr rfl)
  unfold Square
  constructor
  · rintro ⟨nx,nu,hx,hu,hm,hp⟩
    rw [plus_iff] at hx hu
    have enx : nx = -x := by omega
    have enu : nu = -1 := by omega
    rw [enx,enu] at hp
    have hm' := minus.mp hm
    have hp' := plus.mp hp
    rcases hm' with m|m
    · grind
    rcases hp' with h|h
    · grind
    have h0 : x = 0 := by grind
    subst x
    simpa using m
  · intro h
    refine ⟨-x,-1,(plus_iff ..).mpr (by omega),(plus_iff ..).mpr (by omega),
      minus.mpr (.inl ?_),plus.mpr (.inl ?_)⟩ <;> grind

theorem times_iff (a b c : Int) : Times rel 0 1 a b c ↔ c = a*b := by
  unfold Times
  simp only [plus_iff,square_iff]
  constructor
  · rintro ⟨s,t,ss,tt,d,q,hs,ht,hss,htt,hd,hq,hf⟩
    have et : t = a-b := by omega
    subst s t ss tt d q
    grind
  · intro h
    refine ⟨a+b,a-b,(a+b)*(a+b),(a-b)*(a-b),c+c,(c+c)+(c+c),
      rfl,by omega,rfl,rfl,rfl,rfl,?_⟩
    grind

/- A second presentation. Indices may be repeated and arbitrarily renamed.
We also make explicit the distinction between equality of points and the
positive-level incidence read from the score loss. -/
section Observations
variable {I : Type} (f : I → Level) (covers : ∀ l, ∃ i, f i = l)

def reindexed (i : I) (x y : Int) : Prop := rel (f i) x y

include covers in
theorem allLevels (P : Level → Prop) : (∀ i, P (f i)) ↔ ∀ l, P l := by
  constructor
  · intro h l
    obtain ⟨i,hi⟩ := covers l
    rw [← hi]
    exact h i
  · exact fun h i => h (f i)

include covers in
theorem plus_reindexed (a b c : Int) : Plus (reindexed f) 0 a b c ↔ c = a+b := by
  have equiv (x y z w : Int) : Same (reindexed f) x y z w ↔ Same rel x y z w :=
    allLevels f covers (fun l => rel l x y ↔ rel l z w)
  unfold Plus
  unfold Coincide
  simp only [equiv]
  exact plus_iff a b c

include covers in
theorem square_reindexed (x y : Int) : Square (reindexed f) 0 1 x y ↔ y = x*x := by
  have equiv (a b c d e g : Int) :
      (∀ i, reindexed f i a b ↔ reindexed f i c d ∨ reindexed f i e g) ↔
      (∀ l, rel l a b ↔ rel l c d ∨ rel l e g) :=
    allLevels f covers (fun l => rel l a b ↔ rel l c d ∨ rel l e g)
  rw [← square_iff]
  unfold Square
  simp only [equiv,plus_reindexed f covers,plus_iff]

include covers in
theorem times_reindexed (a b c : Int) : Times (reindexed f) 0 1 a b c ↔ c = a*b := by
  rw [← times_iff]
  unfold Times
  simp only [plus_reindexed f covers,plus_iff,square_reindexed f covers,square_iff]

/-- The positive-level loss bit, given the pair displacement identity.
Equal points always have zero measured loss. -/
def lossBit (i : I) (x y : Int) : Prop := x ≠ y ∧ reindexed f i x y

/-- Restore equality from the rows of the observation table. -/
def twins {X : Type} (L : I → X → X → Prop) (x y : X) : Prop :=
  ∀ i z, L i x z ↔ L i y z

def restored {X : Type} (L : I → X → X → Prop) (i : I) (x y : X) : Prop :=
  twins L x y ∨ L i x y

include covers in
theorem twins_iff (x y : Int) : twins (lossBit f) x y ↔ x = y := by
  constructor
  · intro h
    obtain ⟨i,hi⟩ := covers ⟨2,1,twoPrime,by decide⟩
    apply Classical.byContradiction
    intro ne
    have h1 := h i y
    have h2 := h i (x+2)
    simp only [lossBit, reindexed, hi, rel, Nat.pow_one] at h1 h2
    omega
  · intro eq
    subst y
    exact fun _ _ => Iff.rfl

include covers in
theorem restore_eq : restored (lossBit f) = reindexed f := by
  funext i x y
  apply propext
  unfold restored
  rw [twins_iff f covers]
  by_cases e : x = y
  · subst y
    simp [reindexed,rel]
  · simp [lossBit,e]

include covers in
theorem ring_from_loss (a b c : Int) :
    (Plus (restored (lossBit f)) 0 a b c ↔ c = a+b) ∧
    (Times (restored (lossBit f)) 0 1 a b c ↔ c = a*b) := by
  rw [restore_eq f covers]
  exact ⟨plus_reindexed f covers a b c, times_reindexed f covers a b c⟩

/-- Finite numerical observation. Depth is the largest exponent up to the
probe cutoff that divides the gap, including the case of gap zero. -/
def depth (p n : Nat) : Nat → Nat
  | 0 => 0
  | k+1 => if p^(k+1) ∣ n then k+1 else depth p n k

theorem depth_le (p n k : Nat) : depth p n k ≤ k := by
  induction k with
  | zero => simp [depth]
  | succ k ih =>
    rw [depth]
    split <;> omega

theorem depth_full (p n k : Nat) : depth p n k = k ↔ p^k ∣ n := by
  cases k with
  | zero => simp [depth]
  | succ k =>
    have := depth_le p n k
    rw [depth]
    split <;> simp_all <;> omega

def localScore (l : Level) (x y : Int) : Nat :=
  max l.k (2*l.k - depth l.p (x-y).natAbs l.k)

def globalScore (l : Level) (x y : Int) : Nat :=
  if x = y then l.k else 2*l.k

def saturation (i : I) (x y : Int) : Prop :=
  (f i).k ≤ globalScore (f i) x y - localScore (f i) x y

theorem saturation_eq : saturation f = lossBit f := by
  funext i x y
  apply propext
  have hpos := (f i).pos
  have hle := depth_le (f i).p (x-y).natAbs (f i).k
  unfold saturation globalScore localScore lossBit reindexed rel
  rw [← depth_full]
  split <;> omega

include covers in
theorem ring_from_scores (a b c : Int) :
    (Plus (restored (saturation f)) 0 a b c ↔ c = a+b) ∧
    (Times (restored (saturation f)) 0 1 a b c ↔ c = a*b) := by
  rw [saturation_eq]
  exact ring_from_loss f covers a b c
end Observations

/- A short test with numerical exponents retained. The right side of
each measurement identity can be read by adding prime depths. -/
theorem product_two_gaps (a b c : Int) :
    ((c = a*b ∨ c = -(a*b)) ∧
     (c-a = a*(b-1) ∨ c-a = -(a*(b-1)))) ↔ c = a*b := by
  constructor
  · rintro ⟨h,k⟩
    rcases h with h|h
    · exact h
    rcases k with k|k
    · grind
    · have ea : a = 0 := by grind
      subst a
      simp_all
  · intro h
    exact ⟨.inl h,.inl (by grind)⟩


/- Pull back along any surjection of point IDs onto the integers.
Neither unique IDs nor value equality is required by the formulas. -/
section Points
variable {I X : Type} (name : X → Int) (onto : ∀ z, ∃ x, name x = z)

def onIDs (R : I → Int → Int → Prop) (i : I) (x y : X) := R i (name x) (name y)

include onto in
theorem restored_ids (R : I → Int → Int → Prop) :
    restored (onIDs name R) = onIDs name (restored R) := by
  funext i x y
  apply propext
  have eq : twins (onIDs name R) x y ↔ twins R (name x) (name y) := by
    constructor
    · intro h l z
      obtain ⟨u,rfl⟩ := onto z
      exact h l u
    · exact fun h l u => h l (name u)
  change (twins (onIDs name R) x y ∨ R i (name x) (name y)) ↔
     (twins R (name x) (name y) ∨ R i (name x) (name y))
  rw [eq]

theorem plus_ids (R : I → Int → Int → Prop) (o a b c : X) :
    Plus (onIDs name R) o a b c ↔ Plus R (name o) (name a) (name b) (name c) := Iff.rfl

include onto in
theorem square_ids (R : I → Int → Int → Prop) (o u x y : X) :
    Square (onIDs name R) o u x y ↔ Square R (name o) (name u) (name x) (name y) := by
  constructor
  · rintro ⟨nx,nu,H⟩
    exact ⟨name nx,name nu,H⟩
  · rintro ⟨nx,nu,H⟩
    obtain ⟨tx,rfl⟩ := onto nx
    obtain ⟨tu,rfl⟩ := onto nu
    exact ⟨tx,tu,H⟩

include onto in
theorem times_ids (R : I → Int → Int → Prop) (o u a b c : X) :
    Times (onIDs name R) o u a b c ↔ Times R (name o) (name u) (name a) (name b) (name c) := by
  unfold Times
  simp only [plus_ids, square_ids name onto]
  constructor
  · rintro ⟨s,t,ss,tt,d,q,H⟩
    exact ⟨name s,name t,name ss,name tt,name d,name q,H⟩
  · rintro ⟨s,t,ss,tt,d,q,H⟩
    obtain ⟨s',rfl⟩ := onto s
    obtain ⟨t',rfl⟩ := onto t
    obtain ⟨ss',rfl⟩ := onto ss
    obtain ⟨tt',rfl⟩ := onto tt
    obtain ⟨d',rfl⟩ := onto d
    obtain ⟨q',rfl⟩ := onto q
    exact ⟨s',t',ss',tt',d',q',H⟩

/- Main result. The observed structure consists of a saturation bit
for every pair and layer, and two marked points. Its formulas see neither
the underlying values nor the numerical labels of the layers. -/
include onto in
theorem hidden_ring (f : I → Level) (covers : ∀ l, ∃ i, f i = l)
    (o u : X) (ho : name o = 0) (hu : name u = 1) (a b c : X) :
    (Plus (restored (onIDs name (saturation f))) o a b c ↔ name c = name a + name b) ∧
    (Times (restored (onIDs name (saturation f))) o u a b c ↔ name c = name a * name b) := by
  rw [restored_ids name onto, plus_ids, times_ids name onto, ho, hu]
  exact ring_from_scores f covers (name a) (name b) (name c)
end Points

#print axioms hidden_ring
#print axioms plus_iff
#print axioms square_iff
#print axioms times_iff
#print axioms ring_from_loss
#print axioms ring_from_scores
#print axioms product_two_gaps
end PartitionGeometry
