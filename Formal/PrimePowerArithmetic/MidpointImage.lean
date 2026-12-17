import Std

/-!
The image of the three fixed leaf maps, working with arbitrary integer
representatives. The argument also applies to composite moduli.
-/
namespace MidpointImage

private theorem bezoutNat (m n : Nat) :
    ∃ u v : Int, (m.gcd n : Int) = m * u + n * v := by
  induction m, n using Nat.gcd.induction with
  | H0 n => exact ⟨0, 1, by simp⟩
  | H1 m n _ ih =>
    obtain ⟨u,v,e⟩ := ih
    rw [Nat.gcd_rec, e, Int.natCast_emod, Int.emod_def]
    exact ⟨v - ((n : Int) / m) * u, u, by grind⟩

private theorem signed (x : Int) : ∃ u : Int, (x.natAbs : Int) = x * u := by
  rcases Int.natAbs_eq x with h | h
  · exact ⟨1, by omega⟩
  · exact ⟨-1, by omega⟩

theorem bezout (m n : Int) : ∃ u v : Int, (m.gcd n : Int) = m * u + n * v := by
  obtain ⟨x,y,e⟩ := bezoutNat m.natAbs n.natAbs
  obtain ⟨u,h⟩ := signed m
  obtain ⟨v,h'⟩ := signed n
  change ∃ u v : Int, ((m.natAbs.gcd n.natAbs) : Int) = m * u + n * v
  rw [e, h, h']
  exact ⟨u*x,v*y,by grind⟩

theorem linear_congruence (N d w : Int) :
    (∃ z : Int, N ∣ w - d*z) ↔ (N.gcd d : Int) ∣ w := by
  constructor
  · rintro ⟨z,h⟩
    have h₁ := Int.dvd_trans (Int.gcd_dvd_left N d) h
    have h₂ := Int.dvd_mul_of_dvd_left (Int.gcd_dvd_right N d) (c := z)
    have h₃ := Int.dvd_add h₁ h₂
    rwa [Int.sub_add_cancel] at h₃
  · rintro ⟨q,h⟩
    obtain ⟨u,v,e⟩ := bezout N d
    refine ⟨v*q,u*q,?_⟩
    rw [h,e]
    grind

/-- The leaf order is the two endpoints followed by the candidate midpoint. -/
def Hit (N a b c u v w : Int) : Prop :=
  ∃ x y z : Int, N ∣ u - (x + a*z) ∧ N ∣ v - (y + c*z) ∧
    N ∣ w - (x + y + 2*b*z)

theorem hit_iff (N a b c u v w : Int) :
    Hit N a b c u v w ↔ (N.gcd (2*b-a-c) : Int) ∣ w-u-v := by
  rw [← linear_congruence]
  constructor
  · rintro ⟨x,y,z,hx,hy,hz⟩
    refine ⟨z,?_⟩
    have e : w-u-v - (2*b-a-c)*z =
        (w-(x+y+2*b*z)) - (u-(x+a*z)) - (v-(y+c*z)) := by grind
    rw [e]
    exact Int.dvd_sub (Int.dvd_sub hz hx) hy
  · rintro ⟨z,h⟩
    refine ⟨u-a*z,v-c*z,z,by simp,by simp,?_⟩
    rw [show w - (u-a*z + (v-c*z) + 2*b*z) =
        w-u-v - (2*b-a-c)*z by grind]
    exact h

/-- The strictest image is precisely the midpoint condition. -/
theorem midpoint_iff (N a b c : Int) :
    (∀ u v w, Hit N a b c u v w → N ∣ w-u-v) ↔ N ∣ 2*b-a-c := by
  constructor
  · intro h
    have hv : Hit N a b c a c (2*b) := ⟨0,0,1,by simp,by simp,by simp⟩
    exact h _ _ _ hv
  · intro h u v w hit
    obtain ⟨z,hz⟩ := (linear_congruence N _ _).mpr ((hit_iff ..).mp hit)
    have h' := Int.dvd_add hz (Int.dvd_mul_of_dvd_left h (c := z))
    rwa [Int.sub_add_cancel] at h'

#print axioms bezout
#print axioms linear_congruence
#print axioms hit_iff
#print axioms midpoint_iff

end MidpointImage
