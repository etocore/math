import Std

/-!
A finite meet/join expression can use a common frame if the requested
residues agree on every shared active block. The arithmetic locality hypothesis
is derived separately in CommonFrame.md. The Lean statements are abstract.
-/
namespace CommonShear

variable {I B L R : Type}

/-- A request at block b is either unconstrained or one specified residue. -/
structure Request (I B : Type) where
  active : I → B → Prop
  z : I → B → Int
  modulus : B → Int

namespace Request
variable (r : Request I B)

def agrees : Prop := ∀ i j b, r.active i b → r.active j b →
    r.z i b % r.modulus b = r.z j b % r.modulus b

def fits (u : B → Int) (i : I) : Prop := ∀ b, r.active i b →
    r.z i b % r.modulus b = u b % r.modulus b

theorem glue : r.agrees ↔ ∃ u, ∀ i, r.fits u i := by
  constructor
  · intro h
    classical
    let u : B → Int := fun b =>
      if e : ∃ i, r.active i b then r.z (Classical.choose e) b else 0
    refine ⟨u, ?_⟩
    intro i b hi
    have e : ∃ j, r.active j b := ⟨i,hi⟩
    unfold u
    rw [dif_pos e]
    exact h i _ b hi (Classical.choose_spec e)
  · rintro ⟨u,h⟩ i j b hi hj
    exact (h i b hi).trans (h j b hj).symm

end Request

inductive Expr (I : Type) where
  | leaf (i : I)
  | meet (a b : Expr I)
  | join (a b : Expr I)

def eval (inf sup : L → L → L) (atom : I → L) : Expr I → L
  | .leaf i => atom i
  | .meet a b => inf (eval inf sup atom a) (eval inf sup atom b)
  | .join a b => sup (eval inf sup atom a) (eval inf sup atom b)

theorem commute (inf sup : L → L → L) (atom atom' : I → L) (g : L → L)
    (hi : ∀ a b, g (inf a b) = inf (g a) (g b))
    (hs : ∀ a b, g (sup a b) = sup (g a) (g b))
    (ha : ∀ i, g (atom i) = atom' i) (e : Expr I) :
    g (eval inf sup atom e) = eval inf sup atom' e := by
  induction e with
  | leaf i => exact ha i
  | meet _ _ a b => simp only [eval, hi, a, b]
  | join _ _ a b => simp only [eval, hs, a, b]

/-- The same rank-preserving map works for all expressions built from the
family. No distributivity of the target lattice is assumed. -/
theorem common_frame (r : Request I B) (h : r.agrees) (inf sup : L → L → L)
    (rank : L → R) (base actual : I → L) (shift : (B → Int) → I → L)
    (loc : ∀ u i, r.fits u i → shift u i = actual i)
    (move : ∀ u, ∃ g : L → L, (∀ a, rank (g a) = rank a) ∧
      (∀ a b, g (inf a b) = inf (g a) (g b)) ∧
      (∀ a b, g (sup a b) = sup (g a) (g b)) ∧ (∀ i, g (base i) = shift u i)) :
    ∀ e : Expr I, rank (eval inf sup actual e) = rank (eval inf sup base e) := by
  obtain ⟨u,hu⟩ := r.glue.mp h
  obtain ⟨g,hg,hi,hs,ha⟩ := move u
  intro e
  have all : ∀ i, g (base i) = actual i := fun i => (ha i).trans (loc u i (hu i))
  rw [← commute inf sup base actual g hi hs all e, hg]

#print axioms Request.glue
#print axioms commute
#print axioms common_frame
end CommonShear
