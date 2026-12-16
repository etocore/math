import Std

/-!
Sign algebra for the two projections of an unordered pair of samples.
Integer coordinates model exact scaled data. The trigonometric and sampling
arguments in Orientation.md are separate from this certificate.
-/
namespace Orientation

abbrev V := Int × Int

def det (a b : V) : Int := a.1*b.2 - a.2*b.1
def flip (a : V) : V := (a.1, -a.2)
def score (p q m n : V) : Int := det p q * det m n
def vote (p q m n center candidate : V) : Int :=
  score p q m n * det center candidate

theorem unordered (p q m n c d : V) :
    vote q p n m c d = vote p q m n c d := by
  have swap (a b : V) : det a b = -det b a := by unfold det; grind
  unfold vote score
  rw [swap q p, swap n m, Int.neg_mul_neg]

theorem flip_det (p q : V) : det (flip p) (flip q) = -det p q := by
  simp only [det, flip]
  grind

theorem horizontal (p q m n c d : V) :
    vote (flip p) (flip q) m n (flip c) (flip d) = vote p q m n c d := by
  unfold vote score
  rw [flip_det, flip_det, Int.neg_mul, Int.neg_mul_neg]

theorem axial (p q m n c d : V) :
    vote p q (flip m) (flip n) c d = -vote p q m n c d := by
  unfold vote score
  rw [flip_det, Int.mul_neg, Int.neg_mul]

theorem unique_side (p q m n c l r : V)
    (opposite : det c r = -det c l) (nonzero : vote p q m n c l ≠ 0) :
    (0 < vote p q m n c l ↔ ¬ 0 < vote p q m n c r) := by
  have h : vote p q m n c r = -vote p q m n c l := by
    unfold vote
    rw [opposite, Int.mul_neg]
  omega

/-- A reflected observation that is unchanged cannot select a moving neighbor. -/
theorem no_selector {D X : Type} (mirror : D → D) (reflect : X → X)
    (select : D → X) (natural : ∀ d, select (mirror d) = reflect (select d))
    (d : D) (fixed : mirror d = d) (neighbor : X → Prop)
    (moves : ∀ x, neighbor x → reflect x ≠ x) : ¬ neighbor (select d) := by
  intro h
  have e := natural d
  rw [fixed] at e
  exact moves _ h e.symm

/-- Global reflection leaves the addition output unchanged after decoding. -/
theorem reversed_sum (x y : Int) : -((-x) + (-y)) = x+y := by omega

/-- Global reflection changes the decoded product to its negative. -/
theorem reversed_product (x y : Int) : -((-x) * (-y)) = -(x*y) := by
  rw [Int.neg_mul_neg]

#print axioms unordered
#print axioms flip_det
#print axioms horizontal
#print axioms axial
#print axioms unique_side
#print axioms no_selector
#print axioms reversed_sum
#print axioms reversed_product

end Orientation
