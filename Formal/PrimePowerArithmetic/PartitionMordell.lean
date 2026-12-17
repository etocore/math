import Arithmetic
import Mordell

/-! The analytic input stops at the score model in Arithmetic.lean.
The formula uses only the two marked points and the incidence predicates. -/
namespace MordellFamily.Observed
open PartitionGeometry
variable {I X : Type}

inductive Expr (X : Type)
  | atom (x : X)
  | add (a b : Expr X)
  | mul (a b : Expr X)

def Expr.square (p : Expr X) := p.mul p

def Holds (E : I → X → X → Prop) (o one : X) : Expr X → X → Prop
  | .atom a, z => Plus E o a o z
  | .add p q, z => ∃ x y, Holds E o one p x ∧ Holds E o one q y ∧ Plus E o x y z
  | .mul p q, z => ∃ x y, Holds E o one p x ∧ Holds E o one q y ∧ Times E o one x y z

def Divides (E : I → X → X → Prop) (o one a b : X) :=
  ∃ z, Times E o one a z b

def Reduced (E : I → X → X → Prop) (o one a b : X) :=
  ∀ t, Divides E o one t a → Divides E o one t b → Divides E o one t one

open Expr in
def Equation (E : I → X → X → Prop) (o one d a b u v : X) : Prop :=
  let B := (atom b).square
  let A := (atom a).square.add ((atom d).mul B)
  let lhs := ((atom u).mul ((atom b).mul B)).square
  let rhs := (A.mul (A.square.add B.square)).mul (atom v).square
  ∃ z, Holds E o one lhs z ∧ Holds E o one rhs z

def value (name : X → Int) : Expr X → Int
  | .atom a => name a
  | .add p q => value name p + value name q
  | .mul p q => value name p * value name q

variable (name : X → Int) (onto : ∀ z, ∃ x, name x = z)
  (f : I → Level) (covers : ∀ l, ∃ i, f i = l)
  (o one : X) (ho : name o = 0) (hu : name one = 1)
local notation "E" => restored (onIDs name (saturation f))
include onto covers ho hu

theorem holds_iff (p : Expr X) (z : X) : Holds E o one p z ↔ name z = value name p := by
  have R := hidden_ring name onto f covers o one ho hu
  induction p generalizing z with
  | atom a => simpa [Holds,value,ho] using (R a o z).1
  | add p q ih jh =>
    rw [Holds,value]
    constructor
    · rintro ⟨x,y,hx,hy,hz⟩
      rw [← (ih x).mp hx, ← (jh y).mp hy]
      exact (R x y z).1.mp hz
    · intro h
      obtain ⟨x,hx⟩ := onto (value name p)
      obtain ⟨y,hy⟩ := onto (value name q)
      exact ⟨x,y,(ih x).mpr hx,(jh y).mpr hy,(R x y z).1.mpr (by rwa [hx,hy])⟩
  | mul p q ih jh =>
    rw [Holds,value]
    constructor
    · rintro ⟨x,y,hx,hy,hz⟩
      rw [← (ih x).mp hx, ← (jh y).mp hy]
      exact (R x y z).2.mp hz
    · intro h
      obtain ⟨x,hx⟩ := onto (value name p)
      obtain ⟨y,hy⟩ := onto (value name q)
      exact ⟨x,y,(ih x).mpr hx,(jh y).mpr hy,(R x y z).2.mpr (by rwa [hx,hy])⟩

theorem divides_iff (a b : X) : Divides E o one a b ↔ name a ∣ name b := by
  have R := hidden_ring name onto f covers o one ho hu
  constructor
  · rintro ⟨z,hz⟩
    exact ⟨name z,(R a z b).2.mp hz⟩
  · rintro ⟨x,hx⟩
    obtain ⟨z,rfl⟩ := onto x
    exact ⟨z,(R a z b).2.mpr hx⟩

theorem reduced_iff (a b : X) :
    Reduced E o one a b ↔ (name a).natAbs.gcd (name b).natAbs = 1 := by
  unfold Reduced
  simp only [divides_iff name onto f covers o one ho hu, ← Int.natAbs_dvd_natAbs, hu, Int.natAbs_one]
  constructor
  · intro h
    obtain ⟨z,hz⟩ := onto (((name a).natAbs.gcd (name b).natAbs : Nat) : Int)
    specialize h z
    rw [hz,Int.natAbs_natCast] at h
    exact Nat.dvd_one.mp (h (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _))
  · intro h z ha hb
    rw [← h]
    exact Nat.dvd_gcd ha hb

theorem hidden_mordell (d a b u v : X)
    (hb : ¬Plus E o b o o) (hv : ¬Plus E o v o o) (g : Reduced E o one a b) :
    Equation E o one d a b u v ↔
      (name b = 1 ∨ name b = -1) ∧ (name a)^2 = -name d ∧ name u = 0 := by
  have R := hidden_ring name onto f covers o one ho hu
  rw [(R b o o).1, ho,Int.add_zero] at hb
  rw [(R v o o).1, ho,Int.add_zero] at hv
  have gc := (reduced_iff name onto f covers o one ho hu a b).mp g
  rw [← rational_iff (name d) (name a) (name b) (name u) (name v) (Ne.symm hb) (Ne.symm hv) gc]
  unfold Equation
  simp only [holds_iff name onto f covers o one ho hu,Expr.square,value]
  have eq (x y : Int) : (∃ z, name z = x ∧ name z = y) ↔ x = y := by
    constructor
    · rintro ⟨z,hx,hy⟩
      exact hx.symm.trans hy
    · rintro rfl
      obtain ⟨z,hz⟩ := onto x
      exact ⟨z,hz,hz⟩
  rw [eq]
  grind

/-- Both sides of this equivalence use incidence alone. -/
theorem intrinsic (d a b u v : X)
    (hb : ¬Plus E o b o o) (hv : ¬Plus E o v o o) (g : Reduced E o one a b) :
    Equation E o one d a b u v ↔
      Times E o one b b one ∧ (∃ t, Times E o one a a t ∧ Plus E o t d o) ∧ Plus E o u o o := by
  have R := hidden_ring name onto f covers o one ho hu
  rw [hidden_mordell name onto f covers o one ho hu d a b u v hb hv g,
    (R b b one).2, (R u o o).1, hu, ho]
  have ex : (∃ t, Times E o one a a t ∧ Plus E o t d o) ↔ (name a)^2 = -name d := by
    constructor
    · rintro ⟨t,ht,h⟩
      rw [(R a a t).2] at ht
      rw [(R t d o).1,ho,ht] at h
      grind
    · intro h
      obtain ⟨t,ht⟩ := onto (name a*name a)
      exact ⟨t,(R a a t).2.mpr ht,(R t d o).1.mpr (by grind)⟩
  have unit : 1 = name b * name b ↔ name b = 1 ∨ name b = -1 := by
    constructor
    · intro h
      have hh : (name b-1)*(name b+1) = 0 := by grind
      have := Int.mul_eq_zero.mp hh
      omega
    · rintro (h|h) <;> rw [h] <;> decide
  rw [ex, unit]
  omega

#print axioms hidden_mordell
#print axioms intrinsic
end MordellFamily.Observed
