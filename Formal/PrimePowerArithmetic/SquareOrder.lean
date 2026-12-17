import SquareWalk

/-!
Order from square-distance edges and two marked points.

The observable formulas Opposite, Step, Through and Lt use only the
graph, the marked 0 and 1, and the graph formula ModFour.
Through is a finite formula schema. Lt expands with a fixed bound of
15 edges and does not quantify over paths or natural numbers.
-/

namespace SquareOrder
open SquareWalk

def Opposite (x y : Int) : Prop :=
  ¬ ∃ z, ModFour z y ∧ Edge x z

/-- Orient odd square edges using the four classes and the two marks. -/
def Step (x y : Int) : Prop :=
  Edge x y ∧
    ((ModFour x 0 ∧ ModFour y 1) ∨ (ModFour x 1 ∧ Opposite y 0) ∨
     (Opposite x 0 ∧ Opposite y 1) ∨ (Opposite x 1 ∧ ModFour y 0))

/-- A nonempty directed walk with at most n+1 steps. -/
def Through : Nat → Int → Int → Prop
  | 0, x, y => Step x y
  | n+1, x, y => Through n x y ∨ ∃ z, Through n x z ∧ Step z y

def Lt (x y : Int) : Prop := Through 14 x y

/-- The only external number-theoretic premise needed for the forward
construction of a bounded walk is Lagrange's four-square theorem. -/
def Four : Prop :=
  ∀ m : Int, 0 ≤ m → ∃ a b c d : Int, m = a*a + b*b + c*c + d*d

private theorem square_residue (n : Int) : n*n % 4 = 0 ∨ n*n % 4 = 1 := by
  rw [Int.mul_emod]
  have h : n % 4 = 0 ∨ n % 4 = 1 ∨ n % 4 = 2 ∨ n % 4 = 3 := by omega
  rcases h with h|h|h|h <;> rw [h] <;> decide

theorem opposite_iff (x y : Int) : Opposite x y ↔ (y-x)%4 = 2 := by
  constructor
  · intro h
    have n₀ : (y-x)%4 ≠ 0 := by
      intro e
      exact h ⟨x,(modFour_iff ..).mpr (by omega),0,.inl (by omega)⟩
    have n₁ : (y-x)%4 ≠ 1 := by
      intro e
      exact h ⟨x+1,(modFour_iff ..).mpr (by omega),1,.inl (by omega)⟩
    have n₃ : (y-x)%4 ≠ 3 := by
      intro e
      exact h ⟨x-1,(modFour_iff ..).mpr (by omega),1,.inr (by omega)⟩
    omega
  · rintro h ⟨z,e,n,f⟩
    rw [modFour_iff] at e
    have := square_residue n
    omega

theorem oriented (x y : Int) : Step x y ↔ Edge x y ∧ (y-x)%4 = 1 := by
  unfold Step
  simp only [modFour_iff, opposite_iff]
  apply and_congr_right
  intro _
  omega

theorem step_iff (x y : Int) :
    Step x y ↔ ∃ n : Int, 0 ≤ n ∧ y-x = (2*n+1)*(2*n+1) := by
  rw [oriented]
  constructor
  · rintro ⟨⟨k,h|h⟩,e⟩
    · have odd : k % 2 = 1 := by
        have t : k*k % 2 = 1 := by omega
        rw [Int.mul_emod] at t
        have cases : k % 2 = 0 ∨ k % 2 = 1 := by omega
        rcases cases with z|z
        · rw [z] at t
          contradiction
        · exact z
      by_cases pos : 0 ≤ k
      · refine ⟨k/2,by omega,?_⟩
        rw [show 2*(k/2)+1 = k by omega, h]
      · refine ⟨(-k)/2,by omega,?_⟩
        rw [show 2*((-k)/2)+1 = -k by omega, h]
        grind
    · have := square_residue k
      omega
  · rintro ⟨n,_,e⟩
    refine ⟨⟨2*n+1,.inl e⟩,?_⟩
    rw [e,show (2*n+1)*(2*n+1) = 4*(n*n+n)+1 by grind]
    omega


private theorem step_pos {x y : Int} (h : Step x y) : x < y := by
  obtain ⟨n,hn,e⟩ := (step_iff x y).mp h
  have hp : 0 < 2*n+1 := by omega
  have := Int.mul_pos hp hp
  omega

theorem through_pos {x y : Int} {n : Nat} (h : Through n x y) : x < y := by
  induction n generalizing y with
  | zero => exact step_pos h
  | succ n ih =>
    rcases h with h | ⟨z,h,g⟩
    · exact ih h
    · exact Int.lt_trans (ih h) (step_pos g)

private theorem weaken {m n : Nat} {x y : Int} (h : Through m x y) (e : m ≤ n) :
    Through n x y := by
  induction n with
  | zero =>
    have he : m = 0 := by omega
    subst m
    exact h
  | succ n ih =>
    by_cases he : m = n+1
    · subst m
      exact h
    · exact .inl (ih (by omega))

private theorem join {m n : Nat} {x y z : Int} (h : Through m x y) (g : Through n y z) :
    Through (m+n+1) x z := by
  induction n generalizing z with
  | zero => exact .inr ⟨y,h,g⟩
  | succ n ih =>
    rcases g with g | ⟨w,g,f⟩
    · exact .inl (ih g)
    · exact .inr ⟨w,ih g,f⟩

private theorem odd_square (x a : Int) : Step x (x + (2*a+1)*(2*a+1)) := by
  rw [step_iff]
  by_cases h : 0 ≤ a
  · exact ⟨a,h,by omega⟩
  · exact ⟨-a-1,by omega,by grind⟩

/-- Two odd squares add to eight times a square plus two. -/
theorem pair (x a : Int) : Through 1 x (x+8*(a*a)+2) := by
  have t := odd_square (x+(2*a+1)*(2*a+1)) (-a)
  rw [show x+(2*a+1)*(2*a+1)+(2*(-a)+1)*(2*(-a)+1) = x+8*(a*a)+2 by grind] at t
  exact .inr ⟨_,odd_square x a,t⟩

theorem eight (h : Four) (x m : Int) (hm : 0 ≤ m) : Through 7 x (x+8*m+8) := by
  obtain ⟨a,b,c,d,he⟩ := h m hm
  have h₂ := join (pair x a) (pair _ b)
  have h₃ := join h₂ (pair _ c)
  have h₄ := join h₃ (pair _ d)
  rw [show x+8*m+8 = x+8*(a*a)+2+8*(b*b)+2+8*(c*c)+2+8*(d*d)+2 by omega]
  exact h₄

private theorem advance {x y : Int} {n : Nat} (h : Through n x y) (k : Nat) :
    Through (n+k) x (y+k) := by
  induction k with
  | zero => simpa using h
  | succ k ih =>
    exact .inr ⟨y+k,ih,(step_iff ..).mpr ⟨0,by decide,by omega⟩⟩

/-- Every positive gap uses at most fifteen positive odd squares. -/
theorem lt_iff (h : Four) (x y : Int) : Lt x y ↔ x < y := by
  constructor
  · exact fun e => through_pos (n := 14) e
  · intro pos
    unfold Lt
    by_cases short : y-x < 8
    · have first : Through 0 x (x+1) := (step_iff ..).mpr ⟨0,by decide,by omega⟩
      have t := advance first (y-x-1).toNat
      rw [show x+1+((y-x-1).toNat : Int) = y by omega] at t
      exact weaken t (by omega)
    · let m := (y-x-8)/8
      let k := ((y-x-8)%8).toNat
      have t := advance (eight h x m (by unfold m; omega)) k
      rw [show x+8*m+8+(k : Int) = y by unfold m k; omega] at t
      exact weaken t (by unfold k; omega)

#print axioms opposite_iff
#print axioms oriented
#print axioms step_iff
#print axioms through_pos
#print axioms pair
#print axioms eight
#print axioms lt_iff

end SquareOrder
