import SquareHidden

/-!
No point is named. A point pair carries a signed integer. All formulas
choose an auxiliary origin and orientation internally. Every permitted
choice gives the same test on codes. No injectivity of f is required.
-/
namespace Unmarked
open SquareHidden SquareDecode

variable {X : Type} (E : X → X → Prop)

def Frame (o u : X) := ¬ Class E o u ∧ ¬ Opp E o u

/-- Read the gap in a frame. Even gaps d represent d/2, odd gaps
represent -(d+1)/2. -/
def Val (o u : X) (P : X × X) (w : X) : Prop :=
  ∃ d, (Add E o u P.1 d P.2 ∨ Add E o u P.2 d P.1) ∧ ¬ Lt E o u d o ∧
    (Add E o u w w d ∨ ∃ a b, Next E o u d a ∧ Add E o u w w b ∧ Add E o u b a o)

def Test (op : X → X → X → X → X → Prop) (P Q R : X × X) : Prop :=
  ∃ o u a b c, Frame E o u ∧ Val E o u P a ∧ Val E o u Q b ∧ Val E o u R c ∧ op o u a b c

def Same (P Q : X × X) := Test E (fun _ _ a b _ => Eqv E a b) P Q P
def Plus := Test E (Add E)
def Times := Test E (Mul E)

variable (f : X → Int) (onto : ∀ z, ∃ t, f t = z)
    (data : ∀ x y, E x y ↔ SquareWalk.Edge (f x) (f y))

def read (P : X × X) := pairValue (f P.1) (f P.2)

include onto data in
theorem frame_iff (o u : X) :
    Frame E o u ↔ (f u - f o)%4=1 ∨ (f o - f u)%4=1 := by
  have ex (P : Int → Prop) : (∃ z, P z) ↔ ∃ t, P (f t) := by
    constructor
    · rintro ⟨z,h⟩
      obtain ⟨t,rfl⟩ := onto z
      exact ⟨t,h⟩
    · rintro ⟨t,h⟩
      exact ⟨f t,h⟩
  have cls (x y : X) : Class E x y ↔ SquareWalk.ModFour (f x) (f y) := by
    simp only [Class,Two,SquareWalk.ModFour,SquareWalk.Two,ex,data]
  have op (x y : X) : Opp E x y ↔ SquareOrder.Opposite (f x) (f y) := by
    simp only [Opp,SquareOrder.Opposite,ex,data,cls]
  rw [Frame,cls,op,SquareWalk.modFour_iff,SquareOrder.opposite_iff]
  omega

include onto data in
theorem coordinates {o u : X} (h : Frame E o u) :
    ∃ g : X → Int, (∀ z, ∃ t, g t = z) ∧
      (∀ x y, E x y ↔ SquareWalk.Edge (g x) (g y)) ∧ g o = 0 ∧ g u % 4 = 1 ∧
      ∀ P, read g P = read f P := by
  rcases (frame_iff E f onto data o u).mp h with pos|neg
  · refine ⟨fun x => -f o + f x,?_,?_,by dsimp only; omega,by dsimp only; omega,?_⟩
    · intro z
      obtain ⟨x,hx⟩ := onto (z+f o)
      exact ⟨x,by dsimp only; omega⟩
    · intro x y
      rw [data]
      unfold SquareWalk.Edge
      rw [show -f o+f y-(-f o+f x) = f y-f x by omega]
    · intro P
      exact (invariant (-f o) (f P.1) (f P.2)).1
  · refine ⟨fun x => f o - f x,?_,?_,by dsimp only; omega,neg,?_⟩
    · intro z
      obtain ⟨x,hx⟩ := onto (f o-z)
      exact ⟨x,by dsimp only; omega⟩
    · intro x y
      rw [data,reverse_edge]
    · intro P
      exact (invariant (f o) (f P.1) (f P.2)).2

include onto data in
theorem val_iff {o u : X} (ho : f o = 0) (hu : f u % 4 = 1) (P : X × X) (w : X) :
    Val E o u P w ↔ f w = read f P := by
  have k := oriented E o u f onto data ho hu
  have lt (x y : X) := (k x y o).1
  have ad (x y z : X) := (k x y z).2.2.1
  have nx (x y : X) : Next E o u x y ↔ f y = f x+1 := by
    unfold Next
    simp only [lt]
    constructor
    · rintro ⟨l,h⟩
      obtain ⟨t,ht⟩ := onto (f x+1)
      by_cases e : f y = f x + 1
      · exact e
      · exact False.elim (h ⟨t,by omega,by omega⟩)
    · intro h
      exact ⟨by omega,by rintro ⟨t,h₁,h₂⟩; omega⟩
  simp only [Val,read,pairValue,label,ad,lt,nx,ho]
  constructor
  · rintro ⟨d,hd,hn,h|⟨a,b,ha,hb,h⟩⟩ <;> split <;> omega
  · intro hw
    obtain ⟨d,hd⟩ := onto ((f P.1 - f P.2).natAbs : Int)
    refine ⟨d,by omega,by omega,?_⟩
    split at hw
    · exact .inl (by omega)
    · obtain ⟨a,ha⟩ := onto (f d+1)
      obtain ⟨b,hb⟩ := onto (f w+f w)
      exact .inr ⟨a,b,by omega,by omega,by omega⟩

include onto data in
private theorem test_iff (op : X → X → X → X → X → Prop) (r : Int → Int → Int → Prop)
    (correct : ∀ g : X → Int, (∀ z, ∃ t, g t = z) →
      (∀ x y, E x y ↔ SquareWalk.Edge (g x) (g y)) →
      ∀ o u, g o = 0 → g u%4 = 1 → ∀ a b c, op o u a b c ↔ r (g a) (g b) (g c))
    (P Q R : X × X) :
    Test E op P Q R ↔ r (read f P) (read f Q) (read f R) := by
  constructor
  · rintro ⟨o,u,a,b,c,h,ha,hb,hc,t⟩
    obtain ⟨g,s,e,h₀,h₁,v⟩ := coordinates E f onto data h
    have eq := val_iff E g s e h₀ h₁
    rw [eq,v] at ha hb hc
    have res := (correct g s e o u h₀ h₁ a b c).mp t
    rwa [ha,hb,hc] at res
  · intro t
    obtain ⟨o,h₀⟩ := onto 0
    obtain ⟨u,h₁⟩ := onto 1
    obtain ⟨a,ha⟩ := onto (read f P)
    obtain ⟨b,hb⟩ := onto (read f Q)
    obtain ⟨c,hc⟩ := onto (read f R)
    have unit : f u % 4 = 1 := by omega
    have eq := val_iff E f onto data h₀ unit
    refine ⟨o,u,a,b,c,(frame_iff E f onto data ..).mpr (by omega),
      (eq ..).mpr ha,(eq ..).mpr hb,(eq ..).mpr hc,?_⟩
    rwa [correct f onto data o u h₀ unit,ha,hb,hc]

include onto in
theorem onto_codes (n : Int) : ∃ P, read f P = n := by
  obtain ⟨a,b,e⟩ := all_codes n
  obtain ⟨x,rfl⟩ := onto a
  obtain ⟨y,rfl⟩ := onto b
  exact ⟨(x,y),e⟩

include onto data in
theorem arithmetic (P Q R : X × X) :
    (Same E P Q ↔ read f P = read f Q) ∧
    (Plus E P Q R ↔ read f R = read f P + read f Q) ∧
    (Times E P Q R ↔ read f R = read f P * read f Q) := by
  refine ⟨test_iff E f onto data _ (fun a b _ => a=b) ?_ P Q P,
    test_iff E f onto data _ (fun a b c => c=a+b) ?_ P Q R,
    test_iff E f onto data _ (fun a b c => c=a*b) ?_ P Q R⟩
  · exact fun g s e _ _ _ _ x y _ => eqv_iff E g s e x y
  · exact fun g s e o u ho hu a b c => (oriented E o u g s e ho hu a b c).2.2.1
  · exact fun g s e o u ho hu a b c => (oriented E o u g s e ho hu a b c).2.2.2

#print axioms frame_iff
#print axioms coordinates
#print axioms val_iff
#print axioms onto_codes
#print axioms arithmetic
end Unmarked
