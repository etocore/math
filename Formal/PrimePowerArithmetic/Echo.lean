import Std

/-! Integer polynomial identities for odd-period compensation. -/
namespace Echo

-- Clear the denominators after putting x = u/v.
theorem two_samples (u v : Int) :
    9*u*v^2-u*(3*v-4*u)^2 = 8*u^2*(3*v-2*u) := by grind

theorem three_samples (u v : Int) :
    150*u*v^4-25*u*(3*v-4*u)^2*v^2+3*u*(5*v^2-20*u*v+16*u^2)^2 =
      128*u^3*(10*v^2-15*u*v+6*u^2) := by grind

theorem complement (u v : Int) :
    u^3*(10*v^2-15*u*v+6*u^2) + (v-u)^3*(10*v^2-15*(v-u)*v+6*(v-u)^2)
      = v^5 := by grind

-- Product losses telescope. For denominators v,w use a/v and b/w as losses.
theorem product_bound (a b v w : Nat) (ha : a ≤ v) (hb : b ≤ w) :
    v*w ≤ (v-a)*(w-b)+a*w+b*v := by
  have h : v*w+a*b = (v-a)*(w-b)+a*w+b*v := by
    obtain ⟨c,hc⟩ := Nat.exists_eq_add_of_le ha
    obtain ⟨d,hd⟩ := Nat.exists_eq_add_of_le hb
    rw [hc, hd, Nat.add_sub_cancel_left, Nat.add_sub_cancel_left]
    grind
  omega

-- 18 times the maximum loss on each link controls the marked carrier.
theorem grid_margin :
    18*10*(22*5*100)^6*3234846615 < 1540*(7*4*40*298)^6 := by decide

-- Inverting a transport after recording cannot change an earlier mark.
theorem cleanup {X Y : Type} (route undo : X → X) (mark : X → Y)
    (h : ∀ x, undo (route x) = x) (x : X) :
    (undo (route x), mark (route x)) = (x,mark (route x)) := by rw [h]

#print axioms two_samples
#print axioms three_samples
#print axioms complement
#print axioms product_bound
#print axioms grid_margin
#print axioms cleanup
end Echo
