import SquareBit
import FourSquares
import SquareRing

/-!
Compose the square graph formulas on the integer line. In particular,
an occurrence of Add or Mul below is always the relational decoder
from SquareRing and does not call integer addition or multiplication
on the hidden points. FourSquares proves Lagrange’s theorem in Std.
-/
namespace SquareDecode
open SquareWalk SquareOrder SquareRing PartitionGeometry

def sumRel := SquareRing.Add Step Lt
def prodRel := SquareRing.Mul Step Lt

theorem square_graph (a b c : Int) :
    (sumRel a b c ↔ c=a+b) ∧ (prodRel a b c ↔ c=a*b) := by
  have hD : Step = Jump := by
    funext x y
    exact propext (step_iff x y)
  have hL : Lt = (fun x y : Int => x < y) := by
    funext x y
    exact propext (FourSquares.order_iff x y)
  unfold sumRel prodRel
  rw [hD,hL]
  exact ⟨add_iff .., mul_iff ..⟩

/-- Repeated point names are recovered from the single bit alone. -/
theorem separate (x y : Int) : (∀ z, Edge x z ↔ Edge y z) ↔ x = y := by
  constructor
  · intro eq
    have m (a : Int) : ModFour x a ↔ ModFour y a := by
      unfold ModFour Two
      simp only [eq]
    have opp (a : Int) : Opposite x a ↔ Opposite y a := by
      unfold Opposite
      simp only [eq]
    have step (z : Int) : Step x z ↔ Step y z := by
      unfold Step
      simp only [m,opp,eq]
    have unit (z : Int) : Step z (z+1) := (step_iff ..).mpr ⟨0,by decide,by omega⟩
    have right := through_pos (n:=0) ((step _).mp (unit x))
    have left := through_pos (n:=0) ((step _).mpr (unit y))
    omega
  · rintro rfl
    exact fun _ => Iff.rfl

theorem aliases {I X : Type} (f : I → Level) (covers : ∀ l, ∃ i, f i = l)
    (name : X → Int) (onto : ∀ z, ∃ t, name t = z) (x y : X) :
    (∀ z, SquareBit.bit (SquareBit.pairs f) (onIDs name (saturation f)) x z ↔
          SquareBit.bit (SquareBit.pairs f) (onIDs name (saturation f)) y z) ↔ name x = name y := by
  simp only [SquareBit.bit_iff_edge_ids f covers]
  rw [← separate]
  constructor
  · intro h z
    obtain ⟨t,rfl⟩ := onto z
    exact h t
  · exact fun h z => h (name z)

/-- Each shift or reflection of the line preserves all the bits. -/
theorem shift_edge (a x y : Int) : Edge (x+a) (y+a) ↔ Edge x y := by
  unfold Edge
  rw [show y+a-(x+a) = y-x by omega]

theorem reverse_edge (a x y : Int) : Edge (a-x) (a-y) ↔ Edge x y := by
  unfold Edge
  rw [show a-y-(a-x) = -(y-x) by omega]
  exact exists_congr (fun _ => by omega)

/-- No ring multiplication on the named line can be invariant under
all bit-preserving symmetries that fix just the origin. -/
theorem reflection_obstruction :
    prodRel 1 1 1 ∧ ¬ prodRel (-1) (-1) (-1) := by
  rw [(square_graph ..).2,(square_graph ..).2]
  decide

/-- Numerical certificate for a signed value carried by an unoriented
pair. Only the absolute gap enters this coding. -/
def label (d : Nat) : Int :=
  if d % 2 = 0 then (d : Int)/2 else -(((d : Int)+1)/2)

def pairValue (x y : Int) : Int := label (x-y).natAbs

theorem invariant (a x y : Int) :
    pairValue (a+x) (a+y) = pairValue x y ∧
    pairValue (a-x) (a-y) = pairValue x y := by
  simp only [pairValue, show a+x-(a+y)=x-y by omega, show a-x-(a-y)= -(x-y) by omega,
             Int.natAbs_neg,and_self]

theorem all_codes (n : Int) : ∃ x y, pairValue x y = n := by
  by_cases h : 0 ≤ n
  · refine ⟨2*n,0,?_⟩
    unfold pairValue label
    split <;> omega
  · refine ⟨-2*n-1,0,?_⟩
    unfold pairValue label
    split <;> omega

#print axioms square_graph
#print axioms separate
#print axioms aliases
#print axioms shift_edge
#print axioms reverse_edge
#print axioms reflection_obstruction
#print axioms invariant
#print axioms all_codes
end SquareDecode
