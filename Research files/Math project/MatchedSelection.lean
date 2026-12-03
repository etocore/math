import PrimeSelection
namespace PrimeSelection

/- One signed literal per covered clause can be fixed permanently when its
   variable does not occur in the residual formula. Repeated compatible
   choices are allowed. All certificate checks below are executable. -/
abbrev Fixed (n : Nat) := List (Fin n × Bool)

def overlay (p : Fixed n) (v : Fin n → Bool) (i : Fin n) : Bool :=
  (p.lookup i).getD (v i)

def guaranteed (p : Fixed n) (l : Lit (Fin n)) : Bool :=
  p.lookup l.var == some l.positive

def covered (p : Fixed n) (c : Clause (Fin n)) : Bool :=
  guaranteed p c.a || guaranteed p c.b || guaranteed p c.c

def untouched (p : Fixed n) (c : Clause (Fin n)) : Bool :=
  (p.lookup c.a.var).isNone && (p.lookup c.b.var).isNone && (p.lookup c.c.var).isNone

theorem literal_fixed (p : Fixed n) (v : Fin n → Bool) (l : Lit (Fin n))
    (h : guaranteed p l = true) : l.eval (overlay p v) = true := by
  have e : p.lookup l.var = some l.positive := by simpa [guaranteed] using h
  cases b : l.positive <;> simp [Lit.eval, overlay, e, b]

theorem clause_fixed (p : Fixed n) (v : Fin n → Bool) (c : Clause (Fin n))
    (h : covered p c = true) : c.eval (overlay p v) = true := by
  simp [covered] at h
  rcases h with (ha | hb) | hc
  · simp [Clause.eval, literal_fixed p v _ ha]
  · simp [Clause.eval, literal_fixed p v _ hb]
  · simp [Clause.eval, literal_fixed p v _ hc]

theorem clause_free (p : Fixed n) (v : Fin n → Bool) (c : Clause (Fin n))
    (h : untouched p c = true) : c.eval (overlay p v) = c.eval v := by
  cases a : p.lookup c.a.var <;> cases b : p.lookup c.b.var <;> cases d : p.lookup c.c.var <;> simp [untouched, a, b, d] at h <;> simp [Clause.eval, Lit.eval, overlay, a, b, d]

def residual (p : Fixed n) (f : CNF (Fin n)) := f.filter (fun c => !(covered p c))

def valid (p : Fixed n) (f : CNF (Fin n)) := (residual p f).all (untouched p)

theorem lift_residual (p : Fixed n) (f : CNF (Fin n)) (v : Fin n → Bool)
    (hc : valid p f = true) (h : Holds v (residual p f)) : Holds (overlay p v) f := by
  intro c cf
  cases e : covered p c with
  | true => exact clause_fixed p v c e
  | false =>
    have hr : c ∈ residual p f := by simp [residual, cf, e]
    rw [clause_free p v c (List.all_eq_true.mp hc c hr)]
    exact h c hr

theorem residual_exact (p : Fixed n) (f : CNF (Fin n)) (hc : valid p f = true) :
    Sat f ↔ Sat (residual p f) := by
  constructor
  · rintro ⟨v,h⟩
    exact ⟨v,fun c m => h c (List.mem_filter.mp m).1⟩
  · rintro ⟨v,h⟩
    exact ⟨_, lift_residual p f v hc h⟩

/- inv can be implemented by row reduction on a supplied spanning matrix.
   Its right-inverse property is an explicit input to this theorem. -/
theorem select_from_residual (A : Matrix n) (k : Nat)
    (inv : (Fin n → Bool) → Nat → Bool)
    (rightInv : ∀ v i, decode A (inv v) i k = v i)
    (p : Fixed n) (f : CNF (Fin n)) (v : Fin n → Bool)
    (hc : valid p f = true) (h : Holds v (residual p f)) :
    Holds (fun i => decode A (inv (overlay p v)) i k) f := by
  simpa only [rightInv] using lift_residual p f v hc h

/- An unsatisfiable formula for which every strict subformula is satisfiable
   cannot shrink under a valid assignment of this kind. -/
theorem minimal_unsat_stalls (p : Fixed n) (f : CNF (Fin n))
    (hc : valid p f = true) (hu : ¬ Sat f)
    (hmin : ∀ g : CNF (Fin n), g.Sublist f → g.length < f.length → Sat g) :
    (residual p f).length = f.length := by
  have sub : (residual p f).Sublist f := List.filter_sublist ..
  have le := sub.length_le
  by_cases lt : (residual p f).length < f.length
  · exact False.elim (hu ((residual_exact p f hc).2 (hmin _ sub lt)))
  · omega

end PrimeSelection
#print axioms PrimeSelection.minimal_unsat_stalls
#print axioms PrimeSelection.select_from_residual
#print axioms PrimeSelection.residual_exact
