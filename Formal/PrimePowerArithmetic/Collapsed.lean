import PrimeRows

/-!
The same anonymous saturation data can be compressed by two elementary
OR rules. The binary rule detects nonunit, nonzero gaps. The symmetric
ternary rule recovers the inclusive prime incidence of PrimeRows.lean.
Only the depth-one levels are required here.
-/
namespace PartitionGeometry.Collapsed
open PrimeRows

section Formula
variable {X I : Type}

def pair (L : I → X → X → Prop) (x y : X) := ∃ i, L i x y

def triple (L : I → X → X → Prop) (x y z : X) :=
  ∃ i, (L i x y ∧ L i x z) ∨ (L i x y ∧ L i y z) ∨ (L i x z ∧ L i y z)

def alias (F : X → X → Prop) (x y : X) := ∀ z, F x z ↔ F y z

def recover (R : X → X → X → Prop) (x y z : X) :=
  R x y z ∨ (alias (fun a b => R a b b) x y ∧ alias (fun a b => R a b b) x z)

def proceed (F : X → X → Prop) (x y z : X) := ¬ F y z ∧ F x z
end Formula

variable {I X : Type} (f : I → Level)
def basics := ∀ p, Prime p → ∃ i, (f i).p = p ∧ (f i).k = 1

private theorem down (i : I) {x y : Int} (h : saturation f i x y) :
    x ≠ y ∧ congr (f i).p x y := by
  rw [saturation_eq] at h
  obtain ⟨hne,hd⟩ := h
  have dvd : (f i).p ∣ (f i).p^(f i).k := by
    have := (f i).pos
    generalize (f i).k = k at *
    cases k with
    | zero => omega
    | succ k => rw [Nat.pow_succ]; exact Nat.dvd_mul_left _ _
  exact ⟨hne,Int.natAbs_dvd_natAbs.mp (by
    rw [Int.natAbs_natCast]; exact Nat.dvd_trans dvd hd)⟩

private theorem up (p : Nat) (i : I) (ep : (f i).p = p) (ek : (f i).k = 1)
    {x y : Int} (hne : x ≠ y) (h : congr p x y) : saturation f i x y := by
  rw [saturation_eq]
  exact ⟨hne,by
    unfold reindexed rel
    rw [ek,ep,Nat.pow_one]
    simpa using Int.natAbs_dvd_natAbs.mpr h⟩

variable (all : basics f)
include all in
theorem pair_iff (x y : Int) : pair (saturation f) x y ↔ 1 < (x-y).natAbs := by
  constructor
  · rintro ⟨i,hi⟩
    obtain ⟨hne,hd⟩ := down f i hi
    have h : (f i).p ∣ (x-y).natAbs := by simpa using Int.natAbs_dvd_natAbs.mpr hd
    exact Nat.lt_of_lt_of_le (f i).prime.1 (Nat.le_of_dvd (by omega) h)
  · intro h
    obtain ⟨p,hp,hd⟩ := hasPrime h
    obtain ⟨i,ep,ek⟩ := all p hp
    exact ⟨i,up f p i ep ek (by omega) (Int.natAbs_dvd_natAbs.mp (by simpa))⟩

include all in
theorem triple_iff (x y z : Int) : triple (saturation f) x y z ↔
    incidence x y z ∧ ¬ (x=y ∧ x=z) := by
  constructor
  · rintro ⟨i,hi⟩
    rcases hi with ⟨h,k⟩|⟨h,k⟩|⟨h,k⟩
    · have a := down f i h
      have b := down f i k
      exact ⟨⟨_,(f i).prime,a.2,b.2⟩,fun e => a.1 e.1⟩
    · have a := down f i h
      have b := down f i k
      refine ⟨⟨_,(f i).prime,a.2,?_⟩,fun e => a.1 e.1⟩
      unfold PrimeRows.congr
      rw [show x-z=x-y+(y-z) by omega]
      exact Int.dvd_add a.2 b.2
    · have a := down f i h
      have b := down f i k
      refine ⟨⟨_,(f i).prime,?_,a.2⟩,fun e => a.1 e.2⟩
      unfold PrimeRows.congr
      rw [show x-y=x-z-(y-z) by omega]
      exact Int.dvd_sub a.2 b.2
  · rintro ⟨⟨p,hp,a,b⟩,hne⟩
    obtain ⟨i,ep,ek⟩ := all p hp
    have c : congr p y z := by
      unfold PrimeRows.congr
      rw [show y-z=x-z-(x-y) by omega]
      exact Int.dvd_sub b a
    refine ⟨i,?_⟩
    by_cases h : x=y
    · exact .inr (.inr ⟨up f p i ep ek (by omega) b, up f p i ep ek (by omega) c⟩)
    by_cases g : x=z
    · exact .inr (.inl ⟨up f p i ep ek h a, up f p i ep ek (by omega) c⟩)
    exact .inl ⟨up f p i ep ek h a,up f p i ep ek g b⟩

variable (name : X → Int) (onto : ∀ z, ∃ t, name t = z)

include all onto in
theorem alias_iff (x y : X) :
    alias (pair (onIDs name (saturation f))) x y ↔ name x = name y := by
  have far (a b : X) : pair (onIDs name (saturation f)) a b ↔
      1 < (name a - name b).natAbs := pair_iff f all ..
  unfold alias
  simp only [far]
  constructor
  · intro h
    obtain ⟨u,hu⟩ := onto (name x - 1)
    obtain ⟨v,hv⟩ := onto (name x + 1)
    have := h u
    have := h v
    omega
  · intro h z
    rw [h]

include all in
theorem next_iff (x y z : X) (near : (name x - name y).natAbs = 1) :
    proceed (pair (onIDs name (saturation f))) x y z ↔ name z = 2*name y - name x := by
  change (¬ pair (saturation f) (name y) (name z)) ∧
    pair (saturation f) (name x) (name z) ↔ _
  rw [pair_iff f all,pair_iff f all]
  omega

include all onto in
theorem restore_triples :
    recover (triple (onIDs name (saturation f))) = pull name := by
  have pairEq : (fun a b => triple (onIDs name (saturation f)) a b b) =
      pair (onIDs name (saturation f)) := by
    funext a b
    apply propext
    unfold triple pair
    exact exists_congr fun i => by grind
  funext x y z
  apply propext
  unfold recover
  rw [pairEq,alias_iff f all name onto,alias_iff f all name onto]
  change triple (saturation f) (name x) (name y) (name z) ∨ _ ↔ incidence _ _ _
  rw [triple_iff f all]
  constructor
  · rintro (h|⟨a,b⟩)
    · exact h.1
    · rw [← a,← b]
      exact ⟨2,twoPrime,by simp [PrimeRows.congr],by simp [PrimeRows.congr]⟩
  · intro h
    by_cases e : name x = name y ∧ name x = name z
    · exact .inr e
    exact .inl ⟨h,e⟩

#print axioms pair_iff
#print axioms triple_iff
#print axioms alias_iff
#print axioms next_iff
#print axioms restore_triples
end PartitionGeometry.Collapsed
