import Arithmetic

/-!
Recover the prime congruences from one ternary relation on the integer line.
The observable formulas quantify only over points and permit repeated names.
The ternary relation is inclusive, so a prime may divide a zero difference.
-/

namespace PartitionGeometry.PrimeRows

section Language
variable {X : Type} (R : X → X → X → Prop)

/-- Inclusion of the rows through the two pairs. -/
def subrow (x y u v : X) : Prop := ∀ z, R x y z → R u v z

/-- A minimal nonempty row. -/
def minimal (x y : X) : Prop :=
  (∃ z, R x y z) ∧ ∀ u v, (∃ z, R u v z) → subrow R u v x y → subrow R x y u v

/-- Among minimal rows, equality or disjointness identifies a common prime. -/
def parallel (x y u v : X) : Prop :=
  (subrow R x y u v ∧ subrow R u v x y) ∨ ¬ ∃ z, R x y z ∧ R u v z

/-- A pair giving a minimal row names a congruence layer on all points. -/
def decode (x y a b : X) : Prop :=
  ∃ c, minimal R a c ∧ parallel R x y a c ∧ R a c b

end Language

/-- Numerical interpretation, used only to certify the formulas. -/
def congr (p : Nat) (x y : Int) : Prop := (p : Int) ∣ x - y

def incidence (x y z : Int) : Prop := ∃ p, Prime p ∧ congr p x y ∧ congr p x z

def represents (x y : Int) (p : Nat) : Prop := ∀ z, incidence x y z ↔ congr p x z

private theorem refl (p : Nat) (x : Int) : congr p x x := by simp [congr]

private theorem swap {p : Nat} {x y : Int} (h : congr p x y) : congr p y x := by
  unfold congr at *
  rw [show y - x = -(x-y) by omega, Int.dvd_neg]
  exact h

private theorem chain {p : Nat} {x y z : Int} (h : congr p x y) (g : congr p y z) :
    congr p x z := by
  unfold congr at *
  rw [show x - z = x - y + (y - z) by omega]
  exact Int.dvd_add h g

private theorem shifted (p q : Nat) (x : Int) : congr p x (x + q) ↔ p ∣ q := by
  unfold congr
  rw [show x - (x + q) = -(q : Int) by omega, Int.dvd_neg, Int.ofNat_dvd]

private theorem prime_eq {p q : Nat} (hp : Prime p) (hq : Prime q) (h : p ∣ q) :
    p = q := by
  rcases hq.2 p h with h' | h'
  · have := hp.1
    omega
  · exact h'

theorem prime_row {p : Nat} (hp : Prime p) (x : Int) : represents x (x+p) p := by
  intro z
  constructor
  · rintro ⟨q,hq,h,g⟩
    have e := prime_eq hq hp ((shifted q p x).mp h)
    rwa [← e]
  · intro h
    exact ⟨p,hp,(shifted p p x).mpr (Nat.dvd_refl p),h⟩

private theorem contained {x y : Int} (h : ∃ z, incidence x y z) :
    ∃ p, Prime p ∧ ∀ z, congr p x z → incidence x y z := by
  obtain ⟨_,p,hp,hxy,_⟩ := h
  exact ⟨p,hp,fun _ g => ⟨p,hp,hxy,g⟩⟩

private theorem class_subset {p q : Nat} {x u : Int} (hp : Prime p) (hq : Prime q)
    (h : ∀ z, congr p x z → congr q u z) : p = q := by
  have h₀ := h x (refl p x)
  have h₁ := h (x+p) ((shifted p p x).mpr (Nat.dvd_refl p))
  exact (prime_eq hq hp ((shifted q p x).mp (chain (swap h₀) h₁))).symm

theorem minimal_iff (x y : Int) :
    minimal incidence x y ↔ ∃ p, Prime p ∧ represents x y p := by
  constructor
  · rintro ⟨ne,h⟩
    obtain ⟨p,hp,H⟩ := contained ne
    have h' := prime_row hp x
    have sub := h x (x+p) ⟨x,(h' x).mpr (refl p x)⟩ (fun z hz => H z ((h' z).mp hz))
    exact ⟨p,hp,fun z => ⟨fun g => (h' z).mp (sub z g), H z⟩⟩
  · rintro ⟨p,hp,H⟩
    refine ⟨⟨x,(H x).mpr (refl p x)⟩,?_⟩
    intro u v ne sub
    obtain ⟨q,hq,K⟩ := contained ne
    have e : q = p := class_subset hq hp (fun z h => (H z).mp (sub z (K z h)))
    subst q
    have hx := (H u).mp (sub u (K u (refl p u)))
    exact fun z h => K z (chain (swap hx) ((H z).mp h))

/-- The elementary Euclidean algorithm, with integer coefficients. -/
private theorem bezout (m n : Nat) :
    ∃ a b : Int, (Nat.gcd m n : Int) = m*a + n*b := by
  induction m, n using Nat.gcd.induction with
  | H0 n => exact ⟨0,1,by simp⟩
  | H1 m n _ ih =>
    obtain ⟨a,b,h⟩ := ih
    refine ⟨b - ((n : Int) / m)*a,a,?_⟩
    rw [Nat.gcd_rec, h, Int.natCast_emod, Int.emod_def]
    grind

theorem cross {p q : Nat} (hp : Prime p) (hq : Prime q) (ne : p ≠ q) (x u : Int) :
    ∃ z, congr p x z ∧ congr q u z := by
  have hg : Nat.gcd p q = 1 := by
    rcases hp.2 _ (Nat.gcd_dvd_left p q) with h | h
    · exact h
    · have dv := Nat.gcd_dvd_right p q
      rw [h] at dv
      exact False.elim (ne (prime_eq hp hq dv))
  obtain ⟨a,b,h⟩ := bezout p q
  rw [hg] at h
  have e : (1 : Int) = p*a + q*b := h
  refine ⟨x + p*(a*(u-x)),⟨-(a*(u-x)),by grind⟩,⟨b*(u-x),?_⟩⟩
  have t := congrArg (fun r : Int => r * (u-x)) e
  grind

theorem parallel_iff {x y u v : Int} {p q : Nat} (hp : Prime p) (hq : Prime q)
    (h : represents x y p) (g : represents u v q) :
    parallel incidence x y u v ↔ p = q := by
  constructor
  · rintro (⟨sub,_⟩ | disj)
    · exact class_subset hp hq (fun z hz => (g z).mp (sub z ((h z).mpr hz)))
    · apply Classical.byContradiction
      intro ne
      obtain ⟨z,hx,hu⟩ := cross hp hq ne x u
      exact disj ⟨z,(h z).mpr hx,(g z).mpr hu⟩
  · intro eq
    subst q
    by_cases e : congr p x u
    · exact Or.inl ⟨fun z hz => (g z).mpr (chain (swap e) ((h z).mp hz)),
                     fun z hz => (h z).mpr (chain e ((g z).mp hz))⟩
    · right
      rintro ⟨z,hx,hu⟩
      exact e (chain ((h z).mp hx) (swap ((g z).mp hu)))

theorem decode_iff {x y : Int} {p : Nat} (hp : Prime p) (h : represents x y p)
    (a b : Int) : decode incidence x y a b ↔ congr p a b := by
  constructor
  · rintro ⟨c,hm,hpar,hb⟩
    obtain ⟨q,hq,g⟩ := (minimal_iff a c).mp hm
    rw [(parallel_iff hp hq h g).mp hpar]
    exact (g b).mp hb
  · intro hab
    have t := prime_row hp a
    exact ⟨a+p,(minimal_iff ..).mpr ⟨p,hp,t⟩,
           (parallel_iff hp hp h t).mpr rfl,(t b).mpr hab⟩

section Hidden
variable {X : Type} (name : X → Int) (onto : ∀ z, ∃ x, name x = z)

def pull (x y z : X) : Prop := incidence (name x) (name y) (name z)

include onto in
private theorem subrow_ids (x y a b : X) :
    subrow (pull name) x y a b ↔ subrow incidence (name x) (name y) (name a) (name b) := by
  constructor
  · intro h n
    obtain ⟨z,rfl⟩ := onto n
    exact h z
  · exact fun h z => h (name z)

include onto in
private theorem inhabited_ids (x y : X) :
    (∃ z, pull name x y z) ↔ (∃ n, incidence (name x) (name y) n) := by
  constructor
  · rintro ⟨z,h⟩
    exact ⟨name z, h⟩
  · rintro ⟨n,h⟩
    obtain ⟨z,rfl⟩ := onto n
    exact ⟨z,h⟩

include onto in
theorem minimal_ids (x y : X) :
    minimal (pull name) x y ↔ minimal incidence (name x) (name y) := by
  unfold minimal
  simp only [inhabited_ids name onto, subrow_ids name onto]
  apply and_congr_right
  intro _
  constructor
  · intro h m n
    obtain ⟨a,rfl⟩ := onto m
    obtain ⟨b,rfl⟩ := onto n
    exact h a b
  · exact fun h a b => h (name a) (name b)

include onto in
theorem parallel_ids (x y a b : X) :
    parallel (pull name) x y a b ↔
      parallel incidence (name x) (name y) (name a) (name b) := by
  unfold parallel
  simp only [subrow_ids name onto]
  have e : (∃ z, pull name x y z ∧ pull name a b z) ↔
      (∃ n, incidence (name x) (name y) n ∧ incidence (name a) (name b) n) := by
    constructor
    · rintro ⟨z,h⟩
      exact ⟨name z,h⟩
    · rintro ⟨n,h⟩
      obtain ⟨z,rfl⟩ := onto n
      exact ⟨z,h⟩
  rw [e]

include onto in
theorem decode_ids (x y a b : X) :
    decode (pull name) x y a b ↔
      decode incidence (name x) (name y) (name a) (name b) := by
  unfold decode
  simp only [minimal_ids name onto, parallel_ids name onto]
  constructor
  · rintro ⟨z,h⟩
    exact ⟨name z,h⟩
  · rintro ⟨n,h⟩
    obtain ⟨z,rfl⟩ := onto n
    exact ⟨z,h⟩

include onto in
theorem hidden_prime_rows (x y : X) (h : minimal (pull name) x y) :
    ∃ p, Prime p ∧ ∀ a b, decode (pull name) x y a b ↔ congr p (name a) (name b) := by
  obtain ⟨p,hp,H⟩ := (minimal_iff ..).mp ((minimal_ids name onto x y).mp h)
  exact ⟨p,hp,fun a b => (decode_ids name onto x y a b).trans (decode_iff hp H _ _)⟩

include onto in
theorem hidden_coverage (p : Nat) (hp : Prime p) :
    ∃ x y, minimal (pull name) x y ∧ ∀ a b, decode (pull name) x y a b ↔ congr p (name a) (name b) := by
  obtain ⟨x,hx⟩ := onto 0
  obtain ⟨y,hy⟩ := onto p
  have h : represents (name x) (name y) p := by
    rw [hx,hy]
    simpa using prime_row hp 0
  exact ⟨x,y,(minimal_ids name onto ..).mpr ((minimal_iff ..).mpr ⟨p,hp,h⟩),
    fun a b => (decode_ids name onto x y a b).trans (decode_iff hp h _ _)⟩

end Hidden

#print axioms minimal_iff
#print axioms cross
#print axioms parallel_iff
#print axioms decode_iff
#print axioms hidden_prime_rows
#print axioms hidden_coverage

end PartitionGeometry.PrimeRows
