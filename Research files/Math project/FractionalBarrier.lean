import Std

/-!
# When a fractional three-coloring is supplied

This file constructs a linear-size reduction from ordinary graph 3-colorability.
For every input, it supplies six independent sets in the output graph. Each
vertex belongs to exactly two of those sets. Giving each set weight one half
therefore yields a feasible fractional coloring of total weight three.

An input with n vertices and m edges becomes a graph with n + 8m vertices and
16m edge records. The original vertices all get the same two fractional labels.
The output admits an ordinary three-coloring exactly when the input does.

An edge record specifies two endpoints. Their order has no effect on coloring.
All finite checks below use the Lean kernel. Run: lean FractionalBarrier.lean
Tested with Lean 4.13.0. No project dependencies are required.
-/

namespace FractionalBarrier
abbrev Color := Fin 3
abbrev Label := Fin 6
abbrev Pair := Label × Label

inductive Inner where | a | b | c | d | e | f | g | h
inductive Port where | left | right | mid (i : Inner)
open Inner Port

/- The eight inner vertices are private to an edge. Both terminals are shared
   with the input vertices. -/
def edges : List (Port × Port) := [
  (left, mid d), (left, mid e), (mid a, mid d), (mid a, mid e),
  (mid a, mid f), (mid a, mid g), (mid b, mid e), (mid b, mid g),
  (mid b, mid h), (mid c, mid f), (mid c, mid g), (mid d, mid g),
  (mid d, mid h), (mid e, mid f), (mid f, mid h), (mid c, right)]

def edge : Fin 16 → Port × Port := edges.get
abbrev Good (q : Port → Color) := ∀ j : Fin 16, q (edge j).1 ≠ q (edge j).2

private theorem impossible :
    ∀ a : Color,
    ∀ d : Color,
    a ≠ d →
    ∀ g : Color,
    a ≠ g →
    d ≠ g →
    ∀ e : Color,
    a ≠ e →
    ∀ f : Color,
    a ≠ f →
    e ≠ f →
    ∀ l : Color,
    l ≠ d →
    l ≠ e →
    ∀ c : Color,
    c ≠ f →
    c ≠ g →
    c ≠ l →
    ∀ b : Color,
    b ≠ e →
    b ≠ g →
    ∀ h : Color,
    b ≠ h →
    d ≠ h →
    f ≠ h → False := by decide

theorem distinct_terminals (q : Port → Color) (hq : Good q) : q left ≠ q right := by
  intro eq
  have last : q (mid c) ≠ q left := fun he => hq 15 (he.trans eq)
  exact impossible
    (q (mid a)) (q (mid d)) (hq 2) (q (mid g)) (hq 5) (hq 11)
    (q (mid e)) (hq 3) (q (mid f)) (hq 4) (hq 13) (q left)
    (hq 0) (hq 1) (q (mid c)) (hq 9) (hq 10) last
    (q (mid b)) (hq 6) (hq 7) (q (mid h)) (hq 8) (hq 12)
    (hq 14)

def base : Inner → Color
  | a | b | c => 0
  | d | f => 1
  | e | g | h => 2

def inside (l : Color) (i : Inner) : Color :=
  ⟨(l.val + (base i).val) % 3, Nat.mod_lt _ (by decide)⟩

def extend (l r : Color) : Port → Color
  | left => l | right => r | mid i => inside l i

theorem admits_distinct : ∀ l r : Color, l ≠ r → Good (extend l r) := by decide

/- Adjacent ports carry disjoint pairs of labels. -/
def labels : Port → Pair
  | left | right => (0,2)
  | mid a => (0,3) | mid b => (0,4) | mid c => (1,3) | mid d => (1,4)
  | mid e => (1,5) | mid f => (2,4) | mid g => (2,5) | mid h => (3,5)

abbrev Apart (p q : Pair) := p.1 ≠ q.1 ∧ p.1 ≠ q.2 ∧ p.2 ≠ q.1 ∧ p.2 ≠ q.2
theorem local_apart : ∀ j : Fin 16, Apart (labels (edge j).1) (labels (edge j).2) := by decide

structure Graph (V E : Type) where
  ends : E → V × V

def Colorable (G : Graph V E) : Prop :=
  ∃ q : V → Color, ∀ i, q (G.ends i).1 ≠ q (G.ends i).2

def vertex (G : Graph V E) (i : E) : Port → V ⊕ (E × Inner)
  | left => .inl (G.ends i).1
  | right => .inl (G.ends i).2
  | mid t => .inr (i,t)

def reduce (G : Graph V E) : Graph (V ⊕ (E × Inner)) (E × Fin 16) where
  ends := fun (i,j) => (vertex G i (edge j).1, vertex G i (edge j).2)

theorem preserves_colorability (G : Graph V E) : Colorable (reduce G) ↔ Colorable G := by
  constructor
  · rintro ⟨q, hq⟩
    refine ⟨fun v => q (.inl v), fun i => ?_⟩
    exact distinct_terminals (fun t => q (vertex G i t)) (fun j => hq (i,j))
  · rintro ⟨q, hq⟩
    let lifted : V ⊕ (E × Inner) → Color := fun x =>
      match x with
      | .inl v => q v
      | .inr (i,t) => inside (q (G.ends i).1) t
    refine ⟨lifted, ?_⟩
    rintro ⟨i,j⟩
    have localEq (p : Port) : lifted (vertex G i p) =
        extend (q (G.ends i).1) (q (G.ends i).2) p := by cases p <;> rfl
    change lifted (vertex G i (edge j).1) ≠ lifted (vertex G i (edge j).2)
    simpa only [localEq] using admits_distinct _ _ (hq i) j

def supplied : V ⊕ (E × Inner) → Pair
  | .inl _ => (0,2)
  | .inr (_,t) => labels (mid t)

theorem two_distinct (x : V ⊕ (E × Inner)) : (supplied x).1 ≠ (supplied x).2 := by
  cases x with
  | inl v => simp only [supplied]; decide
  | inr z => obtain ⟨i,t⟩ := z; cases t <;> simp only [supplied, labels] <;> decide

theorem independent (G : Graph V E) (z : E × Fin 16) :
    Apart (supplied ((reduce G).ends z).1) (supplied ((reduce G).ends z).2) := by
  obtain ⟨i,j⟩ := z
  have tag (p : Port) : supplied (vertex G i p) = labels p := by cases p <;> rfl
  change Apart (supplied (vertex G i (edge j).1)) (supplied (vertex G i (edge j).2))
  rw [tag, tag]
  exact local_apart j

/- Each clause (x or y or z) splits into two not-all-equal triples, with one
   fresh Boolean t. The palette triangle names colors 0, 1 and a base color.
   Connect each literal and its negation to one another and to the base. For
   each triple, make three fresh mutually adjacent vertices and connect them
   respectively to the three literals. The finite truth tables below check
   the two local equivalences used in this standard graph construction. -/
abbrev NAE (x y z : Bool) := x ≠ y ∨ y ≠ z

theorem clause_split : ∀ x y z : Bool, (x || y || z) = true ↔
    ∃ t : Bool, NAE x y t ∧ NAE (!t) z false := by decide

def shade (b : Bool) : Color := if b then 1 else 0

private theorem palette_exists (p : Color → Prop) :
    (∃ i, p i) ↔ p 0 ∨ p 1 ∨ p 2 := by
  constructor
  · rintro ⟨⟨i,hi⟩,hp⟩
    match i with
    | 0 => exact Or.inl hp
    | 1 => exact Or.inr (Or.inl hp)
    | 2 => exact Or.inr (Or.inr hp)
    | _+3 => omega
  · intro h
    rcases h with h | h | h
    · exact ⟨0,h⟩
    · exact ⟨1,h⟩
    · exact ⟨2,h⟩

local instance (p : Color → Prop) [DecidablePred p] : Decidable (∃ i, p i) :=
  decidable_of_iff _ (palette_exists p).symm
theorem triangle_iff : ∀ x y z : Bool, NAE x y z ↔
    ∃ a b c : Color, a ≠ b ∧ b ≠ c ∧ c ≠ a ∧
      a ≠ shade x ∧ b ≠ shade y ∧ c ≠ shade z := by decide

/- Complexity consequence (the size arithmetic and complexity classes are
   explained here outside the formal theorem statements).
   For n Boolean variables and m three-literal clauses, the initial graph
   has 3 + 2n + 8m vertices and 3 + 3n + 15m edge records: one fresh Boolean
   and two fresh triangles per clause. Repetition pads one- and two-literal
   clauses. A formula with an empty clause can be decided immediately.
   A satisfying assignment extends independently across these triangles.
   Conversely any coloring names the two Boolean colors relative to the
   palette triangle, and clause_split and triangle_iff recover satisfiability.

   After reduce there are 27 + 26n + 128m vertices. Short fractional
   advice, consisting of one pair of distinct labels per vertex, is computed
   unconditionally by supplied. An ordinary coloring itself is a polynomial
   certificate. Deciding ordinary three-colorability with this advice
   supplied is therefore NP-complete. On sparse 3-SAT, the output has O(n)
   vertices and edges. A deterministic 2^o(N) poly(input-size) algorithm on
   every promised N-vertex graph would therefore refute ETH via sparsification.

   References:
   M. Garey, D. Johnson, L. Stockmeyer, Some simplified NP-complete graph
   problems, doi:10.1016/0304-3975(76)90059-1 (ordinary 3-colorability).
   R. Impagliazzo, R. Paturi, F. Zane, Which Problems Have Strongly
   Exponential Complexity?, doi:10.1006/jcss.2001.1774 (sparsification). -/

end FractionalBarrier
#print axioms FractionalBarrier.preserves_colorability
#print axioms FractionalBarrier.two_distinct
#print axioms FractionalBarrier.independent

#print axioms FractionalBarrier.clause_split
#print axioms FractionalBarrier.triangle_iff
