import SquareWalk

/-!
The preprocessor is given a relation on levels pairing each odd depth
with its successor in the same prime chain. It outputs one bit per pair
of point identifiers. Neither the prime names nor the paired levels
themselves are inputs to the square-distance graph decoder.
-/
namespace SquareBit
open PartitionGeometry

/-- The preprocessor compares only paired hits. -/
def bit {I X : Type} (paired : I → I → Prop) (hit : I → X → X → Prop) (x y : X) : Prop :=
  ∀ i j, paired i j → hit i x y → hit j x y

/-- The supplied pairing for arbitrarily relabeled and repeated levels. -/
def pairs {I : Type} (f : I → Level) (i j : I) : Prop :=
  (f i).p = (f j).p ∧ ∃ k : Nat, (f i).k = 2*k+1 ∧ (f j).k = 2*k+2

def pairedPowers (n : Nat) : Prop :=
  ∀ p, Prime p → ∀ k : Nat, p^(2*k+1) ∣ n → p^(2*k+2) ∣ n

private theorem shift (p k : Nat) :
    p^(2*(k+1)+1) = p*p * p^(2*k+1) ∧
    p^(2*(k+1)+2) = p*p * p^(2*k+2) := by
  rw [show 2*(k+1)+1 = 2 + (2*k+1) by omega,
      show 2*(k+1)+2 = 2 + (2*k+2) by omega,
      Nat.pow_add p 2, Nat.pow_add p 2, Nat.pow_two]
  exact ⟨rfl, rfl⟩

private theorem strip {p n : Nat} (hp : Prime p)
    (h : pairedPowers (p*p*n)) : pairedPowers n := by
  intro q hq k hk
  by_cases e : q = p
  · subst q
    have pos : 0 < p := Nat.lt_trans (by decide : 0 < 1) hp.1
    have hpos := Nat.mul_pos pos pos
    have u := h p hp (k+1)
    rw [(shift p k).1, (shift p k).2] at u
    exact (Nat.mul_dvd_mul_iff_left hpos).mp
      (u ((Nat.mul_dvd_mul_iff_left hpos).mpr hk))
  · have ne : ¬ q ∣ p := by
      intro hd
      rcases hp.2 q hd with eq | eq
      · have := hq.1
        omega
      · exact e eq
    have ne2 : ¬ q ∣ p*p := fun hd => ne (removePrime hq ne hd)
    exact removePower hq ne2 (h q hq k (Nat.dvd_mul_left_of_dvd hk (p*p)))

private theorem root {n : Nat} (h : pairedPowers n) : ∃ m : Nat, n = m*m := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases small : n ≤ 1
    · have h01 : n = 0 ∨ n = 1 := by omega
      exact ⟨n, by rcases h01 with e|e <;> rw [e] <;> decide⟩
    obtain ⟨p,hp,hd⟩ := hasPrime (by omega : 1 < n)
    have hd2 : p*p ∣ n := by
      simpa [Nat.pow_two] using h p hp 0 (by simpa using hd)
    obtain ⟨m,hm⟩ := hd2
    have pm : 0 < m := by
      by_cases z : m = 0
      · simp [z] at hm
        omega
      · omega
    have pp : 0 < p := Nat.lt_trans (by decide : 0 < 1) hp.1
    have p2 : 1 < p*p := Nat.lt_trans hp.1 (by simpa using Nat.mul_lt_mul_of_pos_right hp.1 pp)
    have smaller : m < n := by
      rw [hm]
      simpa using Nat.mul_lt_mul_of_pos_right p2 pm
    rw [hm] at h
    obtain ⟨r,hr⟩ := ih m smaller (strip hp h)
    exact ⟨p*r, by rw [hm,hr,Nat.mul_mul_mul_comm p r p r]⟩

private theorem square (n : Nat) : pairedPowers (n*n) := by
  intro p hp k
  have pp : 0 < p := Nat.lt_trans (by decide : 0 < 1) hp.1
  have pp2 := Nat.mul_pos pp pp
  induction k generalizing n with
  | zero =>
    intro h
    have hd : p ∣ n := by
      by_cases d : p ∣ n
      · exact d
      · exact removePrime hp d (by simpa using h)
    simpa [Nat.pow_two] using Nat.mul_dvd_mul hd hd
  | succ k ih =>
    intro h
    rw [(shift p k).1] at h
    have dp : p ∣ n*n :=
      Nat.dvd_trans (Nat.dvd_trans (Nat.dvd_mul_right p p) (Nat.dvd_mul_right (p*p) _)) h
    have hd : p ∣ n := by
      by_cases d : p ∣ n
      · exact d
      · exact removePrime hp d dp
    obtain ⟨m,hm⟩ := hd
    rw [hm,Nat.mul_mul_mul_comm p m p m] at h ⊢
    rw [(shift p k).2]
    exact (Nat.mul_dvd_mul_iff_left pp2).mpr (ih m ((Nat.mul_dvd_mul_iff_left pp2).mp h))

theorem pairedPowers_iff (n : Nat) :
    pairedPowers n ↔ ∃ m : Nat, n = m*m := by
  constructor
  · exact root
  · rintro ⟨m,rfl⟩
    exact square m

theorem gap_iff (x y : Int) :
    pairedPowers (x-y).natAbs ↔ SquareWalk.Edge x y := by
  have flip : (x-y).natAbs = (y-x).natAbs := by omega
  rw [pairedPowers_iff,flip]
  constructor
  · rintro ⟨m,hm⟩
    refine ⟨(m : Int), Int.natAbs_eq_natAbs_iff.mp ?_⟩
    rw [Int.natAbs_mul,Int.natAbs_natCast,hm]
  · rintro ⟨m,hm⟩
    exact ⟨m.natAbs, (Int.natAbs_eq_natAbs_iff.mpr hm).trans (Int.natAbs_mul m m)⟩

/-- Equal values have no positive-loss hits and satisfy all the implications. -/
theorem bit_iff_edge {I : Type} (f : I → Level) (covers : ∀ l, ∃ i, f i = l)
    (x y : Int) : bit (pairs f) (saturation f) x y ↔ SquareWalk.Edge x y := by
  rw [← gap_iff,saturation_eq]
  constructor
  · intro h p hp k hk
    by_cases eq : x = y
    · simp [eq]
    obtain ⟨i,hi⟩ := covers ⟨p,2*k+1,hp,by omega⟩
    obtain ⟨j,hj⟩ := covers ⟨p,2*k+2,hp,by omega⟩
    have pair : pairs f i j := by
      unfold pairs
      rw [hi,hj]
      exact ⟨rfl,k,rfl,rfl⟩
    have hit : lossBit f i x y := ⟨eq, by unfold reindexed rel; rw [hi]; exact hk⟩
    have out := (h i j pair hit).2
    unfold reindexed rel at out
    rw [hj] at out
    exact out
  · rintro h i j ⟨e,k,hi,hj⟩ ⟨ne,hit⟩
    refine ⟨ne,?_⟩
    unfold reindexed rel at hit ⊢
    rw [hi,e] at hit
    rw [hj]
    exact h _ (f j).prime k hit

theorem bit_iff_edge_ids {I X : Type} (f : I → Level) (covers : ∀ l, ∃ i, f i = l)
    (name : X → Int) (x y : X) :
    bit (pairs f) (onIDs name (saturation f)) x y ↔ SquareWalk.Edge (name x) (name y) :=
  bit_iff_edge f covers (name x) (name y)

#print axioms pairedPowers_iff
#print axioms gap_iff
#print axioms bit_iff_edge
#print axioms bit_iff_edge_ids
end SquareBit
