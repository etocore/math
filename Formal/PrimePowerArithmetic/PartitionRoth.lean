import Arithmetic
import QuadraticRoth

/-!
What the hidden integer ring contributes to the quadratic Roth calculation.
The input predicate uses only incidence and two distinguished points.
The independent estimate lives in QuadraticRoth.lean.
-/
namespace PartitionRoth
open PartitionGeometry QuadraticRoth

variable {I X : Type}

/-- An incidence witness that the quadratic discriminant is a square.
The last two additions before the square test double ac twice. -/
def squareDiscriminant (E : I → X → X → Prop) (o u a b c : X) : Prop :=
  ∃ bb ac d q z zz,
    Times E o u b b bb ∧ Times E o u a c ac ∧
    Plus E o ac ac d ∧ Plus E o d d q ∧
    Times E o u z z zz ∧ Plus E o zz q bb

variable (name : X → Int) (onto : ∀ z, ∃ x, name x = z)
  (f : I → Level) (covers : ∀ l, ∃ i, f i = l)
  (o u : X) (ho : name o = 0) (hu : name u = 1)

include onto covers ho hu in
theorem discriminant_iff (a b c : X) :
    squareDiscriminant (restored (onIDs name (saturation f))) o u a b c ↔
      ∃ z : Int, z*z = name b * name b - 4 * name a * name c := by
  let E := restored (onIDs name (saturation f))
  have plus (x y w : X) : Plus E o x y w ↔ name w = name x + name y :=
    (hidden_ring name onto f covers o u ho hu x y w).1
  have times (x y w : X) : Times E o u x y w ↔ name w = name x * name y :=
    (hidden_ring name onto f covers o u ho hu x y w).2
  change squareDiscriminant E o u a b c ↔ _
  unfold squareDiscriminant
  simp only [plus,times]
  constructor
  · rintro ⟨bb,ac,d,q,z,zz,hb,hac,hd,hq,hzz,h⟩
    refine ⟨name z, ?_⟩
    rw [hb,hzz,hq,hd,hac] at h
    rw [h]
    grind
  · rintro ⟨r,hr⟩
    obtain ⟨bb,hbb⟩ := onto (name b * name b)
    obtain ⟨ac,hac⟩ := onto (name a * name c)
    obtain ⟨d,hd⟩ := onto (name ac + name ac)
    obtain ⟨q,hq⟩ := onto (name d + name d)
    obtain ⟨z,hz⟩ := onto r
    obtain ⟨zz,hzz⟩ := onto (name z * name z)
    refine ⟨bb,ac,d,q,z,zz,hbb,hac,hd,hq,hzz,?_⟩
    rw [hbb,hzz,hz,hr,hq,hd,hac]
    grind

include onto covers ho hu in
/-- The incidence premise suffices for the integer nonvanishing used
in the norm argument, with no real root or size hypotheses yet. -/
theorem noRoot_from_incidence (a b c : X)
    (h : ¬ squareDiscriminant (restored (onIDs name (saturation f))) o u a b c) :
    noRationalRoot (name a) (name b) (name c) := by
  apply noRoot_of_discriminant
  intro z hz
  exact h ((discriminant_iff name onto f covers o u ho hu a b c).mpr ⟨z,hz⟩)

open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
  [Std.LawfulOrderLT R] [OrderedRing R] [DecidableLT R]

include onto covers ho hu in
/-- The analytic conclusion also needs a root in an ordered ring,
a positive denominator and its numerical cutoff. -/
theorem roth_from_incidence (a b c x y : X) (t : R) (n : Nat)
    (ha : name a ≠ 0)
    (h : ¬ squareDiscriminant (restored (onIDs name (saturation f))) o u a b c)
    (root : (name a:R)*t*t + (name b:R)*t + (name c:R) = 0)
    (hy : 0 < name y)
    (large : cutoffBase (name a) (name b) (name c) ^ (n+1) < (name y).natAbs) :
    1 < (name y:R) * ((name y:R) * mag ((name x:R) - t*(name y:R))) ^ (n+1) :=
  effectiveQuadraticRoth _ _ _ _ _ t n ha
    (noRoot_from_incidence name onto f covers o u ho hu a b c h) root hy large

#print axioms discriminant_iff
#print axioms noRoot_from_incidence
#print axioms roth_from_incidence
end PartitionRoth
