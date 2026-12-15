import Std

/-!
# Separation of flag paths on a truncated Witt quotient

Interpret `W` as Wₙ(K), `U` as the allowed Teichmüller multipliers and
`t` as p^(n−1), for n ≥ 1. The arithmetic property `reach` and the
geometric separation of t from zero are explicit inputs.
-/

namespace WittKernel

variable {W U T : Type} [Add W]

/-- The sum of k copies of x. -/
def copies [Zero W] (x : W) : Nat → W
  | 0 => 0
  | k + 1 => x + copies x k

structure Arithmetic [Zero W] [Neg W] (scale : U → W → W) (t : W) : Prop where
  zero_add : ∀ x : W, 0 + x = x
  difference : ∀ x y : W, x + -y = 0 ↔ x = y
  scale_zero : ∀ u, scale u 0 = 0
  reach : ∀ d : W, d ≠ 0 → ∃ u k, copies (scale u d) k = t

/-- Only the forward implications for translation and scaling are needed. -/
structure Compatible (scale : U → W → W) (R : W → W → Prop) : Prop where
  equiv : Equivalence R
  translate : ∀ {x y}, R x y → ∀ z, R (x + z) (y + z)
  rescale : ∀ {x y}, R x y → ∀ u, R (scale u x) (scale u y)

variable {scale : U → W → W} {t : W} {R : W → W → Prop}

/-- Separation already guarantees that the distinguished element is nonzero. -/
theorem Compatible.top_ne_zero [Zero W] (h : Compatible scale R)
    (separate : ¬ R t 0) : t ≠ 0 := by
  rintro rfl
  exact separate (h.equiv.refl 0)

theorem Compatible.copies_zero [Zero W] (h : Compatible scale R)
    (zero_add : ∀ z : W, 0 + z = z) {x : W} (hx : R x 0) (k : Nat) :
    R (copies x k) 0 := by
  induction k with
  | zero => exact h.equiv.refl 0
  | succ k ih =>
    have step := h.translate hx (copies x k)
    rw [zero_add] at step
    exact h.equiv.trans step ih

/-- A nonzero difference in the zero class would put t in that class. -/
theorem Compatible.iff_eq [Zero W] [Neg W] (h : Compatible scale R) (a : Arithmetic scale t)
    (separate : ¬ R t 0) (x y : W) : R x y ↔ x = y := by
  constructor
  · intro hxy
    apply Classical.byContradiction
    intro ne
    have hd := h.translate hxy (-y)
    rw [(a.difference y y).mpr rfl] at hd
    obtain ⟨u, k, hk⟩ := a.reach (x + -y) (fun e => ne ((a.difference x y).mp e))
    have hu := h.rescale hd u
    rw [a.scale_zero] at hu
    apply separate
    rw [← hk]
    exact h.copies_zero a.zero_add hu k
  · rintro rfl
    exact h.equiv.refl x

/-! ## Passing from terms to the quotient -/

/-- Terms may have many representatives for one value. The fibre condition
identifies them before the kernel argument is applied. -/
structure Presentation (scale : U → W → W) (E : T → T → Prop) where
  eval : T → W
  rep : W → T
  eval_rep : ∀ x, eval (rep x) = x
  equiv : Equivalence E
  fibre : ∀ {x y}, eval x = eval y → E x y
  shift : W → T → T
  shift_eval : ∀ z x, eval (shift z x) = eval x + z
  shift_rel : ∀ z {x y}, E x y → E (shift z x) (shift z y)
  dilate : U → T → T
  dilate_eval : ∀ u x, eval (dilate u x) = scale u (eval x)
  dilate_rel : ∀ u {x y}, E x y → E (dilate u x) (dilate u y)

namespace Presentation

variable {E : T → T → Prop} (p : Presentation scale E)

def induced (x y : W) : Prop := E (p.rep x) (p.rep y)

theorem factor (x y : T) : E x y ↔ p.induced (p.eval x) (p.eval y) := by
  have hx := p.fibre (p.eval_rep (p.eval x))
  have hy := p.fibre (p.eval_rep (p.eval y))
  exact ⟨fun h => p.equiv.trans (p.equiv.trans hx h) (p.equiv.symm hy),
         fun h => p.equiv.trans (p.equiv.trans (p.equiv.symm hx) h) hy⟩

theorem compatible : Compatible scale p.induced where
  equiv := ⟨fun _ => p.equiv.refl _, fun h => p.equiv.symm h, fun h g => p.equiv.trans h g⟩
  translate := by
    intro x y h z
    have hw := (p.factor _ _).mp (p.shift_rel z h)
    rw [p.shift_eval, p.shift_eval, p.eval_rep, p.eval_rep] at hw
    exact hw
  rescale := by
    intro x y h u
    have hw := (p.factor _ _).mp (p.dilate_rel u h)
    rw [p.dilate_eval, p.dilate_eval, p.eval_rep, p.eval_rep] at hw
    exact hw

theorem iff_eval_eq [Zero W] [Neg W] (a : Arithmetic scale t) (separate : ¬ E (p.rep t) (p.rep 0))
    (x y : T) : E x y ↔ p.eval x = p.eval y :=
  (p.factor x y).trans (p.compatible.iff_eq a separate _ _)

end Presentation

#print axioms Compatible.top_ne_zero
#print axioms Compatible.copies_zero
#print axioms Compatible.iff_eq
#print axioms Presentation.factor
#print axioms Presentation.compatible
#print axioms Presentation.iff_eval_eq

end WittKernel
