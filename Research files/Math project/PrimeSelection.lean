/- Checked with Lean 4.13.0. Run: lean PrimeSelection.lean
   A row of A records the quadratic nonresidue bits of the generators at
   one variable's modulus. The proof applies to every Boolean matrix A.
   Only selection coordinates 0 through k-1 are read. -/
import Std

namespace PrimeSelection

structure Lit (V : Type) where
  var : V
  positive : Bool

structure Clause (V : Type) where
  a : Lit V
  b : Lit V
  c : Lit V

abbrev CNF (V : Type) := List (Clause V)

def Lit.eval (v : V → Bool) (l : Lit V) : Bool :=
  if l.positive then v l.var else !(v l.var)

def Clause.eval (v : V → Bool) (c : Clause V) : Bool :=
  c.a.eval v || c.b.eval v || c.c.eval v

def Holds (v : V → Bool) (f : CNF V) : Prop :=
  ∀ c ∈ f, c.eval v = true

theorem holds_append (v : V → Bool) (f g : CNF V) :
    Holds v (f ++ g) ↔ Holds v f ∧ Holds v g := by
  simp [Holds, List.mem_append, or_imp, forall_and]

def Clause.rename (t : V → W) (c : Clause V) : Clause W :=
  ⟨⟨t c.a.var, c.a.positive⟩, ⟨t c.b.var, c.b.positive⟩,
   ⟨t c.c.var, c.c.positive⟩⟩

theorem holds_rename (v : W → Bool) (t : V → W) (f : CNF V) :
    Holds v (f.map (Clause.rename t)) ↔ Holds (fun i => v (t i)) f := by
  simp [Holds, Clause.eval, Clause.rename, Lit.eval]

inductive Wire (n : Nat) where
  | select (j : Nat)
  | acc (i : Fin n) (j : Nat)

abbrev Matrix (n : Nat) := Fin n → Nat → Bool

def decode (A : Matrix n) (s : Nat → Bool) (i : Fin n) : Nat → Bool
  | 0 => false
  | j+1 => Bool.xor (decode A s i j) (A i j && s j)

def Selectable (A : Matrix n) (k : Nat) (f : CNF (Fin n)) : Prop :=
  ∃ s, Holds (fun i => decode A s i k) f

def Sat (f : CNF V) : Prop := ∃ v, Holds v f

/- Given a spanning decoder, selection and SAT have exactly the same yes
   instances. The hypothesis concerns the representation, independently of f. -/
theorem selection_iff_sat (A : Matrix n) (k : Nat)
    (spans : ∀ v : Fin n → Bool, ∃ s, ∀ i, decode A s i k = v i)
    (f : CNF (Fin n)) : Selectable A k f ↔ Sat f := by
  constructor
  · rintro ⟨s, hs⟩
    exact ⟨_, hs⟩
  · rintro ⟨v, hv⟩
    obtain ⟨s, h⟩ := spans v
    exact ⟨s, by simpa only [h] using hv⟩

private def pos (x : V) : Lit V := ⟨x, true⟩
private def neg (x : V) : Lit V := ⟨x, false⟩

/- Four clauses for z = x XOR y, two for z = x. Repeating a literal pads
   a shorter clause to three positions. -/
def gate (enabled : Bool) (x y z : V) : CNF V :=
  if enabled then
    [⟨pos x, pos y, neg z⟩, ⟨pos x, neg y, pos z⟩,
     ⟨neg x, pos y, pos z⟩, ⟨neg x, neg y, neg z⟩]
  else [⟨neg x, pos z, pos z⟩, ⟨pos x, neg z, neg z⟩]

theorem gate_correct (v : V → Bool) (e : Bool) (x y z : V) :
    Holds v (gate e x y z) ↔ v z = Bool.xor (v x) (e && v y) := by
  cases e <;> cases hx : v x <;> cases hy : v y <;> cases hz : v z <;>
    simp [Holds, gate, Clause.eval, Lit.eval, neg, pos, hx, hy, hz]

def row (A : Matrix n) (i : Fin n) : Nat → CNF (Wire n)
  | 0 => let l := neg (Wire.acc i 0); [⟨l,l,l⟩]
  | j+1 => row A i j ++ gate (A i j) (.acc i j) (.select j) (.acc i (j+1))

theorem row_output (v : Wire n → Bool) (A : Matrix n) (i : Fin n) (k : Nat)
    (h : Holds v (row A i k)) :
    v (.acc i k) = decode A (fun j => v (.select j)) i k := by
  induction k with
  | zero => simpa [row, Holds, Clause.eval, Lit.eval, neg, decode] using h
  | succ j ih =>
    obtain ⟨prev, step⟩ := (holds_append ..).1 h
    rw [gate_correct] at step
    exact step.trans (by rw [ih prev]; rfl)

def extend (A : Matrix n) (s : Nat → Bool) : Wire n → Bool
  | .select j => s j
  | .acc i j => decode A s i j

theorem row_extend (A : Matrix n) (s : Nat → Bool) (i : Fin n) (k : Nat) :
    Holds (extend A s) (row A i k) := by
  induction k with
  | zero => simp [row, Holds, Clause.eval, Lit.eval, neg, extend, decode]
  | succ j ih => exact (holds_append ..).2 ⟨ih, (gate_correct ..).2 rfl⟩

def rows (A : Matrix n) (k : Nat) : List (Fin n) → CNF (Wire n)
  | [] => []
  | i :: is => row A i k ++ rows A k is

theorem rows_correct (v : Wire n → Bool) (A : Matrix n) (k : Nat) (is : List (Fin n)) :
    Holds v (rows A k is) ↔ ∀ i ∈ is, Holds v (row A i k) := by
  induction is with
  | nil => simp [rows, Holds]
  | cons i is ih => simp [rows, holds_append, ih]

def indices : (n : Nat) → List (Fin n)
  | 0 => []
  | n+1 => 0 :: (indices n).map Fin.succ

@[simp] theorem mem_indices {n : Nat} (i : Fin n) : i ∈ indices n := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih => exact Fin.cases (by simp [indices]) (fun j => by
      simp [indices, List.mem_map, ih j]) i

@[simp] theorem length_indices (n : Nat) : (indices n).length = n := by
  induction n <;> simp_all [indices]

def compile (A : Matrix n) (k : Nat) (f : CNF (Fin n)) : CNF (Wire n) :=
  rows A k (indices n) ++ f.map (Clause.rename (fun i => .acc i k))

/- A constructive reduction back to genuine three-literal CNF, for arbitrary
   generator matrices (including matrices that do not span). -/
theorem compile_correct (A : Matrix n) (k : Nat) (f : CNF (Fin n)) :
    Sat (compile A k f) ↔ Selectable A k f := by
  constructor
  · rintro ⟨v, hv⟩
    obtain ⟨hr, hf⟩ := (holds_append ..).1 hv
    have h (i : Fin n) := row_output v A i k
      ((rows_correct ..).1 hr i (by simp))
    exact ⟨fun j => v (.select j), by simpa only [h] using (holds_rename ..).1 hf⟩
  · rintro ⟨s, hs⟩
    exact ⟨extend A s, (holds_append ..).2
      ⟨(rows_correct ..).2 (fun i _ => row_extend A s i k), (holds_rename ..).2 hs⟩⟩

theorem row_size (A : Matrix n) (i : Fin n) (k : Nat) :
    (row A i k).length ≤ 4*k + 1 := by
  induction k with
  | zero => simp [row]
  | succ j ih =>
    cases h : A i j <;> simp [row, gate, h, Nat.mul_succ] <;> omega

theorem rows_size (A : Matrix n) (k : Nat) (is : List (Fin n)) :
    (rows A k is).length ≤ is.length * (4*k+1) := by
  induction is with
  | nil => simp [rows]
  | cons i is ih =>
    simp only [rows, List.length_append, List.length_cons]
    rw [Nat.succ_mul, Nat.add_comm (row A i k).length]
    exact Nat.add_le_add ih (row_size ..)

theorem compile_size (A : Matrix n) (k : Nat) (f : CNF (Fin n)) :
    (compile A k f).length ≤ n * (4*k+1) + f.length := by
  have h := rows_size A k (indices n)
  simpa [compile] using Nat.add_le_add_right h f.length

/- A concrete matrix with a proved inverse on its first n coordinates. -/
def identity (n : Nat) : Matrix n := fun i j => decide (i.val = j)

theorem decode_identity (s : Nat → Bool) (i : Fin n) (k : Nat) :
    decode (identity n) s i k = (if i.val < k then s i.val else false) := by
  induction k with
  | zero => simp [decode]
  | succ k ih =>
    by_cases he : i.val = k
    · simp [decode, ih, identity, he]
    · by_cases hl : i.val < k
      · have h : i.val < k+1 := by omega
        simp [decode, ih, identity, he, hl, h]
      · have h : ¬ i.val < k+1 := by omega
        simp [decode, ih, identity, he, hl, h]

theorem identity_selection (f : CNF (Fin n)) : Selectable (identity n) n f ↔ Sat f := by
  apply selection_iff_sat
  intro v
  refine ⟨fun j => if h : j < n then v ⟨j,h⟩ else false, ?_⟩
  intro i
  simp [decode_identity, i.isLt]

/- Executable exact selection. Each level doubles the candidate list. -/
def setBit (s : Nat → Bool) (j : Nat) (b : Bool) : Nat → Bool :=
  fun i => if i = j then b else s i

def candidates : Nat → List (Nat → Bool)
  | 0 => [fun _ => false]
  | k+1 => let prev := candidates k
           prev.map (fun s => setBit s k false) ++ prev.map (fun s => setBit s k true)

theorem candidates_count (k : Nat) : (candidates k).length = 2^k := by
  induction k with
  | zero => rfl
  | succ k ih => simp [candidates, ih, Nat.pow_succ, Nat.mul_two]

theorem candidates_cover (s : Nat → Bool) (k : Nat) :
    ∃ t ∈ candidates k, ∀ j, j < k → t j = s j := by
  induction k with
  | zero => exact ⟨_, List.Mem.head _, by intro j h; omega⟩
  | succ k ih =>
    obtain ⟨t, ht, agree⟩ := ih
    refine ⟨setBit t k (s k), ?_, ?_⟩
    · cases s k <;> simp only [candidates, List.mem_append, List.mem_map]
      · exact Or.inl ⟨t, ht, rfl⟩
      · exact Or.inr ⟨t, ht, rfl⟩
    · intro j hj
      by_cases e : j = k
      · simp [setBit, e]
      · simp [setBit, e, agree j (by omega)]

theorem decode_agree (A : Matrix n) (s t : Nat → Bool) (i : Fin n) (k : Nat)
    (h : ∀ j, j < k → s j = t j) : decode A s i k = decode A t i k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [decode, ih (fun j hj => h j (by omega)), h k (by omega)]

def accepts (A : Matrix n) (k : Nat) (f : CNF (Fin n)) (s : Nat → Bool) : Bool :=
  f.all (Clause.eval (fun i => decode A s i k))

def selectProduct (A : Matrix n) (k : Nat) (f : CNF (Fin n)) : Option (Nat → Bool) :=
  (candidates k).find? (accepts A k f)

theorem select_sound (A : Matrix n) (k : Nat) (f : CNF (Fin n)) (s : Nat → Bool)
    (h : selectProduct A k f = some s) : Holds (fun i => decode A s i k) f :=
  List.all_eq_true.mp (List.find?_eq_some.mp h).1

theorem select_none_iff (A : Matrix n) (k : Nat) (f : CNF (Fin n)) :
    selectProduct A k f = none ↔ ¬ Selectable A k f := by
  rw [selectProduct, List.find?_eq_none]
  constructor
  · intro miss witness
    obtain ⟨s, hs⟩ := witness
    obtain ⟨t, ht, ha⟩ := candidates_cover s k
    apply miss t ht
    apply List.all_eq_true.mpr
    have h (i : Fin n) := decode_agree A t s i k ha
    simpa only [h] using hs
  · intro no t _ ht
    exact no ⟨t, List.all_eq_true.mp ht⟩

/- Actual integer products. Square search is finite. Only nonzero residues
   are used for the quadratic character, and the certificate preserves that
   invariant for every multiplication. Prime distribution is not required here. -/
def nonresidue (q r : Nat) : Bool :=
  !((List.range q).any (fun x => decide (x*x % q = r)))

def signMatrix (q : Fin n → Nat) (g : Nat → Nat) : Matrix n :=
  fun i j => nonresidue (q i) (g j % q i)

def genProduct (g : Nat → Nat) (s : Nat → Bool) : Nat → Nat
  | 0 => 1
  | j+1 => if s j then genProduct g s j * g j else genProduct g s j

structure ResidueCertificate (q : Fin n → Nat) (g : Nat → Nat) (k : Nat) : Prop where
  start : ∀ i, 1 % q i ≠ 0 ∧ nonresidue (q i) (1 % q i) = false
  step : ∀ i (j : Fin k) (r : Fin (q i)), r.val ≠ 0 →
    let next := (r.val * (g j.val % q i)) % q i
    next ≠ 0 ∧ nonresidue (q i) next =
      Bool.xor (nonresidue (q i) r.val) (signMatrix q g i j.val)

theorem product_decode (q : Fin n → Nat) (g : Nat → Nat) (k : Nat)
    (cert : ResidueCertificate q g k) (s : Nat → Bool) (i : Fin n) :
    ∀ d ≤ k, genProduct g s d % q i ≠ 0 ∧
      nonresidue (q i) (genProduct g s d % q i) = decode (signMatrix q g) s i d := by
  have hq : 0 < q i := by
    have step0 := (cert.start i).2
    cases eq : q i with
    | zero => simp [eq, nonresidue] at step0
    | succ j => omega
  intro d
  induction d with
  | zero => intro _; exact cert.start i
  | succ d ih =>
    intro hd
    obtain ⟨hnz, hval⟩ := ih (by omega)
    cases h : s d with
    | false => simpa [genProduct, decode, h] using And.intro hnz hval
    | true =>
      have step := cert.step i ⟨d, by omega⟩
        ⟨_, Nat.mod_lt (genProduct g s d) hq⟩ hnz
      simp only at step
      rw [← Nat.mul_mod] at step
      simpa [genProduct, decode, h, hval] using step

theorem selected_product_satisfies (q : Fin n → Nat) (g : Nat → Nat)
    (k : Nat) (cert : ResidueCertificate q g k) (f : CNF (Fin n)) (s : Nat → Bool)
    (h : selectProduct (signMatrix q g) k f = some s) :
    Holds (fun i => nonresidue (q i) (genProduct g s k % q i)) f := by
  have heq (i : Fin n) := (product_decode q g k cert s i k (Nat.le_refl k)).2
  simpa only [heq] using select_sound _ _ _ _ h

namespace Example
def moduli (i : Fin 3) := [3,5,7].getD i.val 1
def primes (j : Nat) := [2,11,13].getD j 1

theorem certificate : ResidueCertificate moduli primes 3 := by
  constructor <;> decide

private def unitClause (l : Lit V) : Clause V := ⟨l,l,l⟩
def yes : CNF (Fin 3) := [unitClause (pos 0), unitClause (neg 1), unitClause (pos 2)]
def no : CNF (Fin 3) := unitClause (neg 0) :: yes

example : (selectProduct (signMatrix moduli primes) 3 yes).map
    (fun s => genProduct primes s 3) = some 26 := by decide
example : (selectProduct (signMatrix moduli primes) 3 no).isNone = true := by decide
end Example
end PrimeSelection

#print axioms PrimeSelection.selection_iff_sat
#print axioms PrimeSelection.identity_selection
#print axioms PrimeSelection.compile_correct
#print axioms PrimeSelection.compile_size
#print axioms PrimeSelection.select_sound
#print axioms PrimeSelection.select_none_iff
#print axioms PrimeSelection.candidates_count
#print axioms PrimeSelection.selected_product_satisfies
#print axioms PrimeSelection.Example.certificate
