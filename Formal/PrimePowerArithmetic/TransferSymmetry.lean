import Std

/-!
One selected place per stage of the arithmetic transfer. A grid join is
seeded by a grid entry that also appears in the exhaustive list. Transport
need not fix this entry. The inputs model the atoms after threshold changes.
-/
namespace TransferSymmetry

variable {I J L R : Type} {s : Nat}

/-- Only the rules for upper bounds of binary joins are needed here. -/
structure Ops (L : Type) where
  le : L → L → Prop
  refl : ∀ a, le a a
  antisymm : ∀ a b, le a b → le b a → a = b
  meet : L → L → L
  join : L → L → L
  join_le : ∀ a b c, le (join a b) c ↔ le a c ∧ le b c

structure Enumeration (I : Type) where
  seed : I
  entries : List I
  complete : ∀ i, i ∈ entries

variable (op : Ops L)

def gather (f : I → L) (seed : I) (xs : List I) : L :=
  xs.foldr (fun i a => op.join (f i) a) (f seed)

def grid (e : Enumeration I) (f : I → L) : L :=
  gather op f e.seed e.entries

private theorem gather_le (f : I → L) (seed : I) (xs : List I) (u : L) :
    op.le (gather op f seed xs) u ↔
      op.le (f seed) u ∧ ∀ i ∈ xs, op.le (f i) u := by
  induction xs with
  | nil => simp [gather]
  | cons k ks ih =>
    change op.le (op.join (f k) (gather op f seed ks)) u ↔ _
    rw [op.join_le, ih]
    simp only [List.mem_cons, forall_eq_or_imp]
    exact and_left_comm

theorem grid_le (e : Enumeration I) (f : I → L) (u : L) :
    op.le (grid op e f) u ↔ ∀ i, op.le (f i) u := by
  rw [grid, gather_le]
  exact ⟨fun h i => h.2 i (e.complete i), fun h => ⟨h _, fun i _ => h i⟩⟩

private theorem map_gather (g : L → L)
    (hj : ∀ x y, g (op.join x y) = op.join (g x) (g y))
    (f : I → L) (seed : I) (xs : List I) :
    g (gather op f seed xs) = gather op (g ∘ f) seed xs := by
  induction xs with
  | nil => rfl
  | cons k ks ih =>
    change g (op.join (f k) (gather op f seed ks)) =
      op.join (g (f k)) (gather op (g ∘ f) seed ks)
    rw [hj, ih]

/-- The enumeration order and the extra seed may change independently. -/
theorem grid_transport (g : L → L)
    (hj : ∀ x y, g (op.join x y) = op.join (g x) (g y))
    (e : Enumeration I) (e' : Enumeration J) (f : I → L) (f' : J → L)
    (σ : I → J) (onto : ∀ j, ∃ i, σ i = j) (atom : ∀ i, g (f i) = f' (σ i)) :
    g (grid op e f) = grid op e' f' := by
  have move : g (grid op e f) = grid op e (g ∘ f) := map_gather op g hj f e.seed e.entries
  rw [move]
  apply op.antisymm
  · apply (grid_le op e _ _).mpr
    intro i
    rw [Function.comp_apply, atom]
    exact (grid_le op e' f' _).mp (op.refl _) (σ i)
  · apply (grid_le op e' _ _).mpr
    intro j
    obtain ⟨i,rfl⟩ := onto j
    rw [← atom]
    exact (grid_le op e (g ∘ f) _).mp (op.refl _) i

/-- Reflect the selected coordinates of the grid {0,...,B}^I. -/
def reflect {B : Nat} (mask : I → Bool) (x : I → Fin (B+1)) (i : I) : Fin (B+1) :=
  if mask i then ⟨B - (x i).val, by omega⟩ else x i

theorem reflect_onto {B : Nat} (mask : I → Bool) (y : I → Fin (B+1)) :
    ∃ x, reflect mask x = y := by
  refine ⟨reflect mask y, ?_⟩
  funext i
  apply Fin.ext
  by_cases h : mask i = true
  · simp [reflect, h]
    have := (y i).isLt
    omega
  · simp [reflect, h]

structure Inputs (I L : Type) (s : Nat) where
  enumeration : Enumeration I
  base : L
  point : Fin s → I → L
  S : Fin s → L
  C : Fin s → L
  A : Fin s → L
  D : Fin s → L

namespace Inputs

def P (a : Inputs I L s) (i : Fin s) (prev : L) : L :=
  op.meet (op.meet prev (grid op a.enumeration (a.point i))) a.base

def K (a : Inputs I L s) (i : Fin s) (prev : L) : L :=
  op.join (a.C i) (op.meet (a.P op i prev) (a.A i))

def pre (a : Inputs I L s) : Nat → L
  | 0 => a.base
  | j + 1 =>
    if hj : j < s then op.meet (pre a j) (a.K op ⟨j,hj⟩ (pre a j))
    else pre a j

inductive Slot where
  | test | rule | prior | place

def read (a : Inputs I L s) (i : Fin s) : Slot → L
  | .test => a.S i
  | .rule => op.meet (a.S i) (a.K op i (a.pre op i.val))
  | .prior => op.meet (a.S i) (a.P op i (a.pre op i.val))
  | .place => op.meet (a.S i) (a.D i)

end Inputs

/-- Transport of individual atoms. Only the grid may be reindexed. -/
structure Transport (g : L → L) (a : Inputs I L s) (b : Inputs J L s) : Prop where
  meet : ∀ x y, g (op.meet x y) = op.meet (g x) (g y)
  join : ∀ x y, g (op.join x y) = op.join (g x) (g y)
  base : g a.base = b.base
  point : ∀ i, ∃ σ : I → J, (∀ y, ∃ x, σ x = y) ∧
    ∀ x, g (a.point i x) = b.point i (σ x)
  S : ∀ i, g (a.S i) = b.S i
  C : ∀ i, g (a.C i) = b.C i
  A : ∀ i, g (a.A i) = b.A i
  D : ∀ i, g (a.D i) = b.D i

namespace Transport

variable {op : Ops L} {g : L → L} {a : Inputs I L s} {b : Inputs J L s}
  (h : Transport op g a b)
include h

theorem P (i : Fin s) (prev : L) : g (a.P op i prev) = b.P op i (g prev) := by
  obtain ⟨σ, onto, move⟩ := h.point i
  unfold Inputs.P
  rw [h.meet, h.meet, h.base, grid_transport op g h.join _ _ _ _ σ onto move]

theorem K (i : Fin s) (prev : L) : g (a.K op i prev) = b.K op i (g prev) := by
  unfold Inputs.K
  rw [h.join, h.C, h.meet, h.P, h.A]

theorem pre (j : Nat) : g (a.pre op j) = b.pre op j := by
  induction j with
  | zero => exact h.base
  | succ j ih =>
    rw [Inputs.pre, Inputs.pre]
    by_cases hj : j < s
    · rw [dif_pos hj, dif_pos hj, h.meet, h.K, ih]
    · rw [dif_neg hj, dif_neg hj, ih]

theorem read (i : Fin s) (slot : Inputs.Slot) :
    g (a.read op i slot) = b.read op i slot := by
  cases slot <;> simp only [Inputs.read, h.meet, h.S, h.K, h.P, h.pre, h.D]

theorem rank_read (rank : L → R) (preserves : ∀ x, rank (g x) = rank x)
    (i : Fin s) (slot : Inputs.Slot) :
    rank (a.read op i slot) = rank (b.read op i slot) := by
  rw [← preserves, h.read]

/-- Equal rank transcripts rule out any decoder with unequal targets. -/
theorem no_decoder (rank : L → R) (preserves : ∀ x, rank (g x) = rank x)
    {T : Type} {u v : T} (different : u ≠ v)
    (decode : (Fin s → Inputs.Slot → R) → T) :
    ¬ (decode (fun i k => rank (a.read op i k)) = u ∧
       decode (fun i k => rank (b.read op i k)) = v) := by
  have eq : (fun i k => rank (a.read op i k)) = (fun i k => rank (b.read op i k)) := by
    funext i k
    exact h.rank_read rank preserves i k
  rintro ⟨hu, hv⟩
  exact different (hu.symm.trans ((congrArg decode eq).trans hv))

end Transport

/-! A reflected pair of roots with different midpoint data. -/

def polynomial (B x : Int) : Int := (x - 1) * (x - (B - 1))

theorem polynomial_reflect (B x : Int) :
    polynomial B (B - x) = polynomial B x := by
  unfold polynomial
  rw [show B - x - 1 = -(x - (B - 1)) by omega,
      show B - x - (B - 1) = -(x - 1) by omega, Int.neg_mul_neg, Int.mul_comm]

theorem polynomial_roots (B x : Int) :
    polynomial B x = 0 ↔ x = 1 ∨ x = B - 1 := by
  rw [polynomial, Int.mul_eq_zero]
  omega

theorem distinct_mod {B p x : Int} (hB : 5 ≤ B) (hp : 2 * B < p)
    (hx : x = 1 ∨ x = B - 1) :
    0 % p ≠ x % p ∧ 0 % p ≠ 2 % p ∧ x % p ≠ 2 % p := by
  rw [Int.emod_eq_of_lt (a := 0) (by omega) (by omega),
      Int.emod_eq_of_lt (a := x) (by omega) (by omega),
      Int.emod_eq_of_lt (a := 2) (by omega) (by omega)]
  omega

theorem midpoint_iff {B p x : Int} {n : Nat} (hB : 5 ≤ B) (hp : 2 * B < p)
    (hx : x = 1 ∨ x = B - 1) (hn : 0 < n) :
    (2 * x) % (p ^ n) = 2 % (p ^ n) ↔ x = 1 := by
  have hpow : p ≤ p ^ n := by
    cases n with
    | zero => omega
    | succ k =>
      have hpos : 0 < p ^ k := Int.pow_pos (by omega)
      rw [Int.pow_succ]
      have := Int.mul_le_mul_of_nonneg_right (show 1 ≤ p ^ k by omega) (show 0 ≤ p by omega)
      simpa using this
  rw [Int.emod_eq_of_lt (a := 2 * x) (by omega) (by omega),
      Int.emod_eq_of_lt (a := 2) (by omega) (by omega)]
  omega

/-- Two equal-weight cross terms cancel. A unit difference between the
scalar products forces the common norm to vanish at the lifted precision. -/
theorem norm_zero {N C A B norm : Int}
    (first : N ∣ C + A * norm) (second : N ∣ C + B * norm)
    (unit : ∃ u v : Int, (A - B) * u + N * v = 1) :
    N ∣ norm := by
  obtain ⟨u,v,inv⟩ := unit
  obtain ⟨x,hx⟩ := first
  obtain ⟨y,hy⟩ := second
  refine ⟨(x - y) * u + v * norm, ?_⟩
  calc
    norm = ((A - B) * u + N * v) * norm := by rw [inv, Int.one_mul]
    _ = ((C + A * norm) - (C + B * norm)) * u + N * v * norm := by grind
    _ = _ := by rw [hx, hy]; grind

/-- With a unit determinant, the paired outputs cover both residue slots.
The inputs are shared between the two rows (x,2) and (y,2). -/
theorem joint_full {m x y : Int} (unit : ∃ u v : Int, 2 * (x - y) * u + m * v = 1)
    (a b : Int) :
    ∃ t s : Int, m ∣ a - (x*t + 2*s) ∧ m ∣ b - (y*t + 2*s) := by
  obtain ⟨u,v,inv⟩ := unit
  refine ⟨2 * (a - b) * u, (x*b - y*a) * u, ⟨v*a, ?_⟩, ⟨v*b, ?_⟩⟩
  · have e : a = (2 * (x - y) * u + m * v) * a := by rw [inv, Int.one_mul]
    grind
  · have e : b = (2 * (x - y) * u + m * v) * b := by rw [inv, Int.one_mul]
    grind

#print axioms Transport.no_decoder
#print axioms norm_zero
#print axioms joint_full

#print axioms grid_le
#print axioms grid_transport
#print axioms reflect_onto
#print axioms Transport.P
#print axioms Transport.K
#print axioms Transport.pre
#print axioms Transport.read
#print axioms Transport.rank_read
#print axioms polynomial_reflect
#print axioms polynomial_roots
#print axioms distinct_mod
#print axioms midpoint_iff

end TransferSymmetry
