import SquareDecode

/-!
First-order formulas applied directly to an arbitrary binary predicate
on opaque identifiers. No order, numerical names or equality test on
identifiers are inputs. All natural-number indices in the definitions
unroll fixed finite repetitions.
-/
namespace SquareHidden

variable {X : Type} (E : X → X → Prop) (o u : X)

def Eqv (x y : X) := ∀ t, E x t ↔ E y t
def Two (x y : X) := ∃ t, E x t ∧ E t y
def Class (x y : X) := ∃ t, ¬ Two E x t ∧ ¬ Two E y t
def Opp (x y : X) := ¬ ∃ t, Class E t y ∧ E x t

def Step (x y : X) := E x y ∧
    ((Class E x o ∧ Class E y u) ∨ (Class E x u ∧ Opp E y o) ∨
     (Opp E x o ∧ Opp E y u) ∨ (Opp E x u ∧ Class E y o))

def Through : Nat → X → X → Prop
  | 0, x, y => Step E o u x y
  | n+1, x, y => Through n x y ∨ ∃ z, Through n x z ∧ Step E o u z y

def Lt := Through E o u 14
def Next (x y : X) := Lt E o u x y ∧ ¬ ∃ t, Lt E o u x t ∧ Lt E o u t y
def Shift : Nat → X → X → Prop
  | 0, x, y => Eqv E x y
  | n+1, x, y => ∃ t, Shift n x t ∧ Next E o u t y

def Before (x y s : X) :=
  Lt E o u x y ∧ Step E o u s x ∧ Step E o u s y ∧
  ¬ ∃ t, Lt E o u x t ∧ Lt E o u t y ∧ Step E o u s t

def After (x y s : X) :=
  Lt E o u x y ∧ Step E o u x s ∧ Step E o u y s ∧
  ¬ ∃ t, Lt E o u x t ∧ Lt E o u t y ∧ Step E o u t s

def Left (x y z : X) :=
  ∃ v w a b t, Shift E o u 8 y v ∧ Shift E o u 8 v w ∧
    Before E o u x v a ∧ Before E o u x w b ∧ Shift E o u 8 b t ∧ After E o u t a z

def Mirror8 (x y z : X) :=
  (Eqv E x y ∧ Eqv E z x) ∨ Left E o u x y z ∨ Left E o u x z y

def Adjust : Nat → X → X → X → Prop
  | 0, x, y, z => Mirror8 E o u x y z
  | n+1, x, y, z => Mirror8 E o u x y z ∨
      ∃ t w, Next E o u y t ∧ Next E o u w z ∧ Adjust n x t w

def Mirror := Adjust E o u 7

def Add (a b c : X) :=
  ∃ t v w, Mirror E o u b o t ∧ Mirror E o u o t v ∧
    Mirror E o u a v w ∧ Mirror E o u c o w

def Fourfold (x z : X) := ∃ y, Add E o u x x y ∧ Add E o u y y z

def Sq (x y : X) :=
  ∃ n t v r w s a b c, (Eqv E n x ∨ Mirror E o u o x n) ∧ ¬ Lt E o u n o ∧
    Next E o u n t ∧ Fourfold E o u t v ∧ Add E o u v v r ∧ Before E o u o r s ∧
    Fourfold E o u y w ∧ Fourfold E o u n a ∧ Add E o u w a b ∧ Next E o u b c ∧
    Add E o u s c o

def Mul (a b c : X) :=
  ∃ x y z t v w, Sq E o u a x ∧ Sq E o u b y ∧ Add E o u a b t ∧
    Sq E o u t z ∧ Add E o u x y v ∧ Add E o u c c w ∧ Add E o u v w z

section Correct
variable (f : X → Int) (onto : ∀ z, ∃ t, f t = z)
    (data : ∀ x y, E x y ↔ SquareWalk.Edge (f x) (f y))
    (ho : f o = 0) (hu : f u % 4 = 1)

include onto in
private theorem ex (P : Int → Prop) : (∃ z, P z) ↔ ∃ t, P (f t) := by
  constructor
  · rintro ⟨z,h⟩
    obtain ⟨t,rfl⟩ := onto z
    exact ⟨t,h⟩
  · rintro ⟨t,h⟩
    exact ⟨f t,h⟩

include onto data in
theorem eqv_iff (x y : X) : Eqv E x y ↔ f x = f y := by
  rw [← SquareDecode.separate]
  unfold Eqv
  simp only [data]
  constructor
  · intro h z
    obtain ⟨t,rfl⟩ := onto z
    exact h t
  · exact fun h t => h (f t)

include onto data ho hu in
theorem oriented (a b c : X) :
    (Lt E o u a b ↔ f a < f b) ∧
    (Mirror E o u a b c ↔ f c = 2*f a - f b) ∧
    (Add E o u a b c ↔ f c = f a + f b) ∧
    (Mul E o u a b c ↔ f c = f a * f b) := by
  have eqv := eqv_iff E f onto data
  have cls (x y : X) : Class E x y ↔ SquareWalk.ModFour (f x) (f y) := by
    simp only [Class,Two,SquareWalk.ModFour,SquareWalk.Two,ex f onto,data]
  have op (x y : X) : Opp E x y ↔ SquareOrder.Opposite (f x) (f y) := by
    simp only [Opp,SquareOrder.Opposite,ex f onto,data,cls]
  have st (x y : X) : Step E o u x y ↔ SquareOrder.Step (f x) (f y) := by
    have class1 (a : Int) : SquareWalk.ModFour a (f u) ↔ SquareWalk.ModFour a 1 := by
      rw [SquareWalk.modFour_iff,SquareWalk.modFour_iff]; omega
    have opp1 (a : Int) : SquareOrder.Opposite a (f u) ↔ SquareOrder.Opposite a 1 := by
      rw [SquareOrder.opposite_iff,SquareOrder.opposite_iff]; omega
    simp only [Step,SquareOrder.Step,data,cls,op,ho,class1,opp1]
  have th (n : Nat) (x y : X) : Through E o u n x y ↔ SquareOrder.Through n (f x) (f y) := by
    induction n generalizing x y with
    | zero => exact st x y
    | succ n ih => simp only [Through,SquareOrder.Through,ex f onto,ih,st]
  have lt (x y : X) : Lt E o u x y ↔ f x < f y :=
    (th 14 x y).trans (FourSquares.order_iff ..)
  have jump (x y : X) : Step E o u x y ↔ SquareRing.Jump (f x) (f y) :=
    (st x y).trans (SquareOrder.step_iff ..)
  have nx (x y : X) : Next E o u x y ↔ SquareRing.Next (· < ·) (f x) (f y) := by
    simp only [Next,SquareRing.Next,lt,ex f onto]
  have sh (n : Nat) (x y : X) :
      Shift E o u n x y ↔ SquareRing.Shift (· < ·) n (f x) (f y) := by
    induction n generalizing x y with
    | zero => exact eqv x y
    | succ n ih => simp only [Shift,SquareRing.Shift,ex f onto,ih,nx]
  have pre (x y z : X) :
      Before E o u x y z ↔ SquareRing.Before SquareRing.Jump (· < ·) (f x) (f y) (f z) := by
    simp only [Before,SquareRing.Before,jump,lt,ex f onto]
  have post (x y z : X) :
      After E o u x y z ↔ SquareRing.After SquareRing.Jump (· < ·) (f x) (f y) (f z) := by
    simp only [After,SquareRing.After,jump,lt,ex f onto]
  have side (x y z : X) :
      Left E o u x y z ↔ SquareRing.Left SquareRing.Jump (· < ·) (f x) (f y) (f z) := by
    simp only [Left,SquareRing.Left,sh,pre,post,ex f onto]
  have m8 (x y z : X) :
      Mirror8 E o u x y z ↔ SquareRing.Mirror8 SquareRing.Jump (· < ·) (f x) (f y) (f z) := by
    simp only [Mirror8,SquareRing.Mirror8,eqv,side]
  have adj (n : Nat) (x y z : X) :
      Adjust E o u n x y z ↔ SquareRing.Adjust SquareRing.Jump (· < ·) n (f x) (f y) (f z) := by
    induction n generalizing x y z with
    | zero => exact m8 x y z
    | succ n ih => simp only [Adjust,SquareRing.Adjust,m8,ih,nx,ex f onto]
  have mr (x y z : X) :
      Mirror E o u x y z ↔ SquareRing.Mirror SquareRing.Jump (· < ·) (f x) (f y) (f z) :=
    adj 7 x y z
  have ad (x y z : X) :
      Add E o u x y z ↔ SquareRing.Add SquareRing.Jump (· < ·) (f x) (f y) (f z) := by
    simp only [Add,SquareRing.Add,mr,ho,ex f onto]
  have ff (x y : X) :
      Fourfold E o u x y ↔ SquareRing.Fourfold SquareRing.Jump (· < ·) (f x) (f y) := by
    simp only [Fourfold,SquareRing.Fourfold,ad,ex f onto]
  have sq (x y : X) :
      Sq E o u x y ↔ SquareRing.Sq SquareRing.Jump (· < ·) (f x) (f y) := by
    simp only [Sq,SquareRing.Sq,eqv,mr,lt,nx,ff,ad,pre,ho,ex f onto]
  have mu : Mul E o u a b c ↔ SquareRing.Mul SquareRing.Jump (· < ·) (f a) (f b) (f c) := by
    simp only [Mul,SquareRing.Mul,ad,sq,ex f onto]
  exact ⟨lt a b,(mr a b c).trans (SquareRing.mirror_iff ..),
    (ad a b c).trans (SquareRing.add_iff ..),mu.trans (SquareRing.mul_iff ..)⟩
include onto data ho in
theorem recover (unit : f u = 1) (a b c : X) :
    (Lt E o u a b ↔ f a < f b) ∧
    (Mirror E o u a b c ↔ f c = 2*f a - f b) ∧
    (Add E o u a b c ↔ f c = f a + f b) ∧
    (Mul E o u a b c ↔ f c = f a * f b) :=
  oriented E o u f onto data ho (by omega) a b c
end Correct

open PartitionGeometry
theorem from_saturation {I : Type} (g : I → Level) (covers : ∀ l, ∃ i, g i = l)
    (f : X → Int) (onto : ∀ z, ∃ t, f t = z) (ho : f o = 0) (hu : f u = 1) (a b c : X) :
    let R := SquareBit.bit (SquareBit.pairs g) (onIDs f (saturation g))
    (Add R o u a b c ↔ f c = f a + f b) ∧ (Mul R o u a b c ↔ f c = f a * f b) :=
  (recover _ o u f onto (SquareBit.bit_iff_edge_ids g covers f) ho hu a b c).2.2

#print axioms eqv_iff
#print axioms oriented
#print axioms recover
#print axioms from_saturation
end SquareHidden
