import Arithmetic

/-!
A first-order definition of congruence modulo four in the reflexive
square-distance graph on all integers. The predicates contain only
two-step walks and a common witness obstructing both walks.
-/
namespace SquareWalk

def Edge (x y : Int) : Prop := ∃ n : Int, y - x = n*n ∨ y - x = -(n*n)

def Two (x z : Int) : Prop := ∃ t : Int, Edge x t ∧ Edge t z

def ModFour (x y : Int) : Prop := ∃ z : Int, ¬ Two x z ∧ ¬ Two y z

theorem edge_symm {x y : Int} (h : Edge x y) : Edge y x := by
  obtain ⟨n, hn⟩ := h
  exact ⟨n, by omega⟩

/-- Every integer outside 2 modulo 4 is a difference of squares. -/
theorem two_of_gap {x z : Int} (h : (z-x) % 4 ≠ 2) : Two x z := by
  suffices ∃ a b : Int, z-x = a*a - b*b by
    obtain ⟨a,b,h⟩ := this
    exact ⟨x+a*a, ⟨a, .inl (by omega)⟩, ⟨b, .inr (by omega)⟩⟩
  by_cases even : (z-x) % 2 = 0
  · let k := (z-x)/4
    have eq : z-x = 4*k := by unfold k; omega
    exact ⟨k+1,k-1,by rw [eq]; grind⟩
  · let k := (z-x)/2
    have eq : z-x = 2*k+1 := by unfold k; omega
    exact ⟨k+1,k,by rw [eq]; grind⟩

private theorem square_mod_four (a : Int) : a*a % 4 = 0 ∨ a*a % 4 = 1 := by
  rw [Int.mul_emod]
  have h : a % 4 = 0 ∨ a % 4 = 1 ∨ a % 4 = 2 ∨ a % 4 = 3 := by omega
  rcases h with h|h|h|h <;> rw [h] <;> decide

/-- A sum of squares that vanishes modulo p vanishes modulo p squared
if (0,0) is the only zero of the form on residue pairs. -/
private def Anisotropic (p : Nat) : Prop :=
  ∀ i j : Fin p, ((i.val : Int)*i.val + (j.val : Int)*j.val) % (p : Int) = 0 →
    i.val = 0 ∧ j.val = 0

private theorem lift_sum {p : Nat} (hp : 0 < p) (test : Anisotropic p)
    (a b : Int) (h : (a*a + b*b) % (p : Int) = 0) :
    (a*a + b*b) % ((p : Int)*p) = 0 := by
  have hpos : 0 < (p : Int) := by omega
  let rep (x : Int) : Fin p := ⟨(x % (p : Int)).toNat, by
    have := Int.emod_lt_of_pos x hpos
    omega⟩
  have val (x : Int) : ((rep x).val : Int) = x % (p : Int) :=
    Int.toNat_of_nonneg (Int.emod_nonneg x (by omega))
  have r : (rep a).val = 0 ∧ (rep b).val = 0 := by
    apply test
    rw [val, val, Int.add_emod]
    rw [Int.add_emod, Int.mul_emod, Int.mul_emod b b] at h
    exact h
  have da : (p : Int) ∣ a := Int.dvd_of_emod_eq_zero (by rw [← val, r.1]; rfl)
  have db : (p : Int) ∣ b := Int.dvd_of_emod_eq_zero (by rw [← val, r.2]; rfl)
  exact Int.emod_eq_zero_of_dvd (Int.dvd_add (Int.mul_dvd_mul da da) (Int.mul_dvd_mul db db))

private theorem three (a b : Int) (h : (a*a + b*b) % 3 = 0) :
    (a*a + b*b) % 9 = 0 := lift_sum (p := 3) (by decide) (by unfold Anisotropic; decide) a b h

private theorem seven (a b : Int) (h : (a*a + b*b) % 7 = 0) :
    (a*a + b*b) % 49 = 0 := lift_sum (p := 7) (by decide) (by unfold Anisotropic; decide) a b h

private theorem obstruction {x z : Int} (h : (z-x) % 4 = 2)
    (h' : (z-x) % 9 = 3 ∨ (z-x) % 49 = 7) : ¬ Two x z := by
  rintro ⟨t,⟨a,ha⟩,⟨b,hb⟩⟩
  have sa := square_mod_four a
  have sb := square_mod_four b
  have heq : z-x = a*a+b*b ∨ z-x = -(a*a+b*b) := by omega
  rcases h' with h3|h7
  · have := three a b (by omega)
    omega
  · have := seven a b (by omega)
    omega

/-- A shared obstruction to a two-step walk detects equality modulo 4.
The witness uses 540 ≡ 0 mod 36 and 540 ≡ 1 mod 49. -/
theorem modFour_iff (x y : Int) : ModFour x y ↔ (x-y) % 4 = 0 := by
  constructor
  · rintro ⟨z,hx,hy⟩
    have ax : (z-x) % 4 = 2 := by
      apply Classical.byContradiction
      intro hn
      exact hx (two_of_gap hn)
    have ay : (z-y) % 4 = 2 := by
      apply Classical.byContradiction
      intro hn
      exact hy (two_of_gap hn)
    omega
  · intro h
    refine ⟨x-42+540*(y-x), obstruction ?_ (.inl ?_), obstruction ?_ (.inr ?_)⟩ <;> omega

#print axioms edge_symm
#print axioms two_of_gap
#print axioms modFour_iff

end SquareWalk

