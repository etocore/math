import Std

/-!
The incidence map for a bipartite graph of two partitions.
The application to Artin formalism and the analytic hypotheses are in Analytic.md.
-/
namespace CosetGraph
variable {X V : Type} {R S : X → X → Prop}

def OnBlocks (R : X → X → Prop) (f : X → V) : Prop :=
  ∀ x y, R x y → f x = f y

inductive Linked (R S : X → X → Prop) : X → X → Prop
  | refl (x : X) : Linked R S x x
  | left {x y} : R x y → Linked R S x y
  | right {x y} : S x y → Linked R S x y
  | rev {x y} : Linked R S x y → Linked R S y x
  | trans {x y z} : Linked R S x y → Linked R S y z → Linked R S x z

theorem on_join {f : X → V} :
    OnBlocks (Linked R S) f ↔ OnBlocks R f ∧ OnBlocks S f := by
  constructor
  · exact fun h => ⟨fun x y r => h x y (.left r), fun x y s => h x y (.right s)⟩
  rintro ⟨hr,hs⟩ x y h
  induction h with
  | refl => rfl
  | left r => exact hr _ _ r
  | right s => exact hs _ _ s
  | rev _ ih => exact ih.symm
  | trans _ _ ih jh => exact ih.trans jh

def edge (diff : V → V → V) (f g : X → V) (x : X) := diff (f x) (g x)

theorem descends {f g : X → V} (hf : OnBlocks R f) (hg : OnBlocks S g)
    (diff : V → V → V) :
    OnBlocks (fun x y => R x y ∧ S x y) (edge diff f g) := by
  rintro x y ⟨r,s⟩
  unfold edge
  rw [hf _ _ r, hg _ _ s]

theorem kernel {f g : X → V} (hf : OnBlocks R f) (hg : OnBlocks S g)
    (diff : V → V → V) (zero : V) (sep : ∀ a b, diff a b = zero ↔ a = b) :
    (∀ x, edge diff f g x = zero) ↔
      ∃ h, OnBlocks (Linked R S) h ∧ f = h ∧ g = h := by
  constructor
  · intro hz
    have eq : f = g := funext fun x => (sep _ _).mp (hz x)
    exact ⟨f, on_join.mpr ⟨hf, eq.symm ▸ hg⟩, rfl, eq.symm⟩
  · rintro ⟨h, _, rfl, rfl⟩ x
    exact (sep _ _).mpr rfl

theorem equivariant (diff : V → V → V) (f g : X → V) (shift : X → X) :
    edge diff (f ∘ shift) (g ∘ shift) = edge diff f g ∘ shift := rfl

#print axioms on_join
#print axioms descends
#print axioms kernel
#print axioms equivariant

end CosetGraph
