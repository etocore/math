import Std

/-!
Algebraic part of the mixed-label obstruction. See MixedLabels.md.
The inequalities here use an abstract rank on joins and meets.
The source constructions and Gaussian integration are separate arguments.
-/
namespace MixedRank
open Lean.Grind

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
  [Std.LawfulOrderLT R] [OrderedRing R]

/-- A normalized modular valuation. We record only the order properties used. -/
structure Rank (L : Type) (R : Type) [LE L] [CommRing R] [LE R] where
  meet : L → L → L
  join : L → L → L
  d : L → R
  iso : ∀ {u v}, u ≤ v → d u ≤ d v
  nonneg : ∀ u, 0 ≤ d u
  cap : ∀ u, d u ≤ 1
  mod : ∀ u v, d (join u v) + d (meet u v) = d u + d v
  left : ∀ u v, meet u v ≤ u
  right : ∀ u v, meet u v ≤ v
  glb : ∀ {u v w}, w ≤ u → w ≤ v → w ≤ meet u v
  injL : ∀ u v, u ≤ join u v
  injR : ∀ u v, v ≤ join u v
  lub : ∀ {u v w}, u ≤ w → v ≤ w → join u v ≤ w

namespace Rank
variable {L : Type} [LE L] [Trans (α := L) (β := L) (γ := L) (· ≤ ·) (· ≤ ·) (· ≤ ·)]
  (r : Rank L R) (A B C : L)

def oneRow : R := r.d (r.join (r.join A B) C)
def twoRows : R := r.d A + r.d B + r.d C - r.d (r.meet (r.meet A B) C)
def pairs : R := r.d (r.join A B) + r.d (r.join A C) + r.d (r.join B C)
def gap : R := r.pairs A B C - r.oneRow A B C - r.twoRows A B C

omit [LT R] [Std.LawfulOrderLT R] [OrderedRing R] in
/-- The three-test gap is exactly the rank lost by distributing meet over join. -/
theorem identity :
    r.gap A B C = r.d (r.meet (r.join A B) C) -
      r.d (r.join (r.meet A C) (r.meet B C)) := by
  have meetEq : r.meet (r.meet A C) (r.meet B C) ≤ r.meet (r.meet A B) C :=
    r.glb (r.glb (Trans.trans (r.left _ _) (r.left _ _))
                  (Trans.trans (r.right _ _) (r.left _ _)))
          (Trans.trans (r.left _ _) (r.right _ _))
  have rev : r.meet (r.meet A B) C ≤ r.meet (r.meet A C) (r.meet B C) :=
    r.glb (r.glb (Trans.trans (r.left _ _) (r.left _ _)) (r.right _ _))
          (r.glb (Trans.trans (r.left _ _) (r.right _ _)) (r.right _ _))
  have h := r.iso meetEq
  have k := r.iso rev
  have a := r.mod A C
  have b := r.mod B C
  have c := r.mod (r.join A B) C
  have d := r.mod (r.meet A C) (r.meet B C)
  unfold gap pairs oneRow twoRows
  grind

theorem gap_nonneg : 0 ≤ r.gap A B C := by
  rw [identity]
  have h : r.join (r.meet A C) (r.meet B C) ≤ r.meet (r.join A B) C :=
    r.lub (r.glb (Trans.trans (r.left _ _) (r.injL _ _)) (r.right _ _))
          (r.glb (Trans.trans (r.left _ _) (r.injR _ _)) (r.right _ _))
  have := r.iso h
  grind

/-- D is the common two-bit threshold. q is the one-bit tail, z the normalized
two-bit tail. The hypotheses are exactly the rank inputs to the Gaussian step. -/
theorem bounds (D : L) (q z : R)
    (lo : r.meet A B ≤ D) (hi : D ≤ r.join A B)
    (ha : r.d A = q) (hb : r.d B = q) (hc : r.d C = q)
    (hab : r.d (r.meet A B) = q*q) (hd : r.d D = z)
    (hcd : 2 * r.d (r.meet D C) = z + q*q) :
    (2*r.oneRow A B C ≤ 6*q - 3*(q*q) - z ∧ r.oneRow A B C ≤ 1) ∧
    (2*r.twoRows A B C ≤ 6*q - 3*(q*q) + z ∧ r.twoRows A B C ≤ 3*q) := by
  have hm := r.iso (r.glb (Trans.trans (r.left D C) hi) (r.right D C))
  have hj := r.iso (r.lub (Trans.trans lo (r.injL D C)) (r.injR D C))
  have h₁ := r.mod A B
  have h₂ := r.mod (r.join A B) C
  have h₃ := r.mod D C
  have h₄ := r.mod (r.meet A B) C
  exact ⟨⟨by unfold oneRow; grind, r.cap _⟩, ⟨by unfold twoRows; grind,
    by have := r.nonneg (r.meet (r.meet A B) C); unfold twoRows; grind⟩⟩

end Rank

def bigger [DecidableLE R] (x y : R) := if x ≤ y then y else x

/-- A common vector of offsets forces equality for the rank-one and
rank-two uniform matroids on three columns. No probability assumption. -/
theorem scalar_identity [DecidableLE R] (x y z : R) :
    bigger (bigger x y) z + bigger (bigger (x+y) (x+z)) (y+z) =
      bigger x y + bigger x z + bigger y z := by
  unfold bigger
  grind

/-- Transfer of the strict inequality to a place with exact pair scores. -/
theorem transfer (P J₁ J₂ P' D₁ D₂ g : R)
    (h : J₁+J₂+g < P) (hp : P' = P) (h₁ : D₁ ≤ J₁) (h₂ : D₂ ≤ J₂) :
    D₁+D₂+g < P' := by grind

/-- Transfer when each pair loses at most one, as at duration 1500. -/
theorem transfer_bounded (P J₁ J₂ P' D₁ D₂ : R)
    (h : J₁+J₂+4 < P) (hp : P ≤ P' + 3) (h₁ : D₁ ≤ J₁) (h₂ : D₂ ≤ J₂) :
    D₁+D₂+1 < P' := by grind

#print axioms Rank.identity
#print axioms Rank.gap_nonneg
#print axioms Rank.bounds
#print axioms scalar_identity
#print axioms transfer
#print axioms transfer_bounded
end MixedRank
