import Std

/-!
Digit omission for x + y = z modulo a power of p.
Columns are in increasing order of significance. The initial carry can also
come from an already fixed common prefix. Each hint records which leaf was
omitted and the two visible digits, in x, y, z order. No primality is needed.
-/
namespace MidpointDigits

variable {p : Nat}

structure Column (p : Nat) where
  x : Fin p
  y : Fin p
  z : Fin p

inductive Omit where
  | x | y | z

abbrev Hint (p : Nat) := Omit × Fin p × Fin p

def keep (o : Omit) (d : Column p) : Hint p :=
  match o with
  | .x => (.x, d.y, d.z)
  | .y => (.y, d.x, d.z)
  | .z => (.z, d.x, d.y)

def total (c : Fin 2) (d : Column p) : Nat := d.x.val + d.y.val + c.val

def carry (c : Fin 2) (d : Column p) : Fin 2 :=
  ⟨total c d / p, by
    have hx := d.x.isLt
    have hy := d.y.isLt
    rw [Nat.div_lt_iff_lt_mul (by omega : 0 < p)]
    unfold total
    omega⟩

def missing (c : Fin 2) (b z : Fin p) : Fin p :=
  if h : b.val + c.val ≤ z.val then
    ⟨z.val - (b.val + c.val), by omega⟩
  else
    ⟨z.val + p - (b.val + c.val), by omega⟩

def fill (c : Fin 2) : Hint p → Column p
  | (.x, b, z) => ⟨missing c b z, b, z⟩
  | (.y, a, z) => ⟨a, missing c a z, z⟩
  | (.z, a, b) => ⟨a, b, ⟨(a.val + b.val + c.val) % p, Nat.mod_lt _ (by have := a.isLt; omega)⟩⟩

theorem missing_iff (c : Fin 2) (a b z : Fin p) :
    (a.val + b.val + c.val) % p = z.val ↔ a = missing c b z := by
  rw [Fin.ext_iff]
  unfold missing
  by_cases lt : a.val + b.val + c.val < p
  · rw [Nat.mod_eq_of_lt lt]
    split <;> simp only <;> omega
  · rw [Nat.mod_eq_sub_mod (Nat.le_of_not_lt lt), Nat.mod_eq_of_lt (by omega)]
    split <;> simp only <;> omega

/-- The two visible digits have a unique completion, given by fill. -/
theorem fill_iff (c : Fin 2) (h : Hint p) (d : Column p) :
    (keep h.1 d = h ∧ total c d % p = d.z.val) ↔ d = fill c h := by
  rcases h with ⟨o, a, b⟩
  rcases d with ⟨x,y,z⟩
  cases o <;> simp [total, keep, fill]
  · constructor
    · rintro ⟨⟨rfl,rfl⟩, hx⟩
      exact ⟨(missing_iff _ _ _ _).mp hx,rfl,rfl⟩
    · rintro ⟨rfl,rfl,rfl⟩
      exact ⟨⟨rfl,rfl⟩, (missing_iff _ _ _ _).mpr rfl⟩
  · rw [Nat.add_comm x.val y.val]
    constructor
    · rintro ⟨⟨rfl,rfl⟩, hy⟩
      exact ⟨rfl,(missing_iff _ _ _ _).mp hy,rfl⟩
    · rintro ⟨rfl,rfl,rfl⟩
      exact ⟨⟨rfl,rfl⟩, (missing_iff _ _ _ _).mpr rfl⟩
  · constructor
    · rintro ⟨⟨rfl,rfl⟩, hz⟩
      exact ⟨rfl,rfl,Fin.ext hz.symm⟩
    · rintro ⟨rfl,rfl,rfl⟩
      exact ⟨⟨rfl,rfl⟩,rfl⟩

def value (f : Column p → Fin p) : List (Column p) → Nat
  | [] => 0
  | d :: ds => (f d).val + p * value f ds

def Valid (c : Fin 2) (ds : List (Column p)) : Prop :=
  (value Column.x ds + value Column.y ds + c.val) % p ^ ds.length =
    value Column.z ds % p ^ ds.length

private theorem mod_split (x y n : Nat) :
    x % (p * n) = y % (p * n) ↔ x % p = y % p ∧ x / p % n = y / p % n := by
  constructor
  · intro h
    have lo := congrArg (fun a => a % p) h
    have hi := congrArg (fun a => a / p) h
    simp only [Nat.mod_mul_right_mod] at lo
    simp only [Nat.mod_mul_right_div_self] at hi
    exact ⟨lo,hi⟩
  · rintro ⟨lo,hi⟩
    rw [Nat.mod_mul, Nat.mod_mul (x := y), lo, hi]

theorem valid_cons (c : Fin 2) (d : Column p) (ds : List (Column p)) :
    Valid c (d :: ds) ↔ total c d % p = d.z.val ∧ Valid (carry c d) ds := by
  have hz := d.z.isLt
  have hp : 0 < p := by omega
  unfold Valid
  simp only [value, List.length_cons, Nat.pow_succ']
  have sum : d.x.val + p * value Column.x ds + (d.y.val + p * value Column.y ds) + c.val =
      total c d + p * (value Column.x ds + value Column.y ds) := by
    rw [Nat.mul_add]
    unfold total
    omega
  rw [sum, mod_split, Nat.add_mul_mod_self_left, Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt hz, Nat.add_mul_div_left _ _ hp, Nat.add_mul_div_left _ _ hp,
      Nat.div_eq_of_lt hz, Nat.zero_add, Nat.add_comm (total c d / p)]
  rfl

def Matches : List (Hint p) → List (Column p) → Prop
  | [], [] => True
  | h :: hs, d :: ds => keep h.1 d = h ∧ Matches hs ds
  | _, _ => False

def decode (c : Fin 2) : List (Hint p) → List (Column p)
  | [] => []
  | h :: hs => fill c h :: decode (carry c (fill c h)) hs

/-- The decoded word is exactly the unique solution to the full congruence
with these retained digits, for an arbitrary sequence of omitted leaves. -/
theorem decode_iff (c : Fin 2) (hs : List (Hint p)) (ds : List (Column p)) :
    (Matches hs ds ∧ Valid c ds) ↔ ds = decode c hs := by
  induction hs generalizing c ds with
  | nil => cases ds <;> simp [Matches, decode, Valid, value, Nat.mod_one]
  | cons h hs ih =>
    cases ds with
    | nil => simp [Matches, decode]
    | cons d ds =>
      rw [Matches, valid_cons, decode, List.cons.injEq]
      constructor
      · rintro ⟨⟨hk, hm⟩, ht, hv⟩
        have he := (fill_iff c h d).mp ⟨hk,ht⟩
        subst d
        exact ⟨rfl, (ih _ _).mp ⟨hm,hv⟩⟩
      · rintro ⟨rfl,rfl⟩
        obtain ⟨hk,ht⟩ := (fill_iff c h (fill c h)).mpr rfl
        obtain ⟨hm,hv⟩ := (ih (carry c (fill c h)) _).mpr rfl
        exact ⟨⟨hk,hm⟩,ht,hv⟩

#print axioms missing_iff
#print axioms fill_iff
#print axioms valid_cons
#print axioms decode_iff

end MidpointDigits
