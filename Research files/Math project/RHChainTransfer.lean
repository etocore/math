import Std

/- A graph-side test motivated by the iterated theta lifts in Levent Alpöge's
   RH announcement. The archived edge gadget has six colorings for each
   ordered pair of distinct endpoint colors and zero for equal endpoints.
   Remove that known scalar. Appending one gadget in series then sums over
   the two possible preceding colors. All counts below are over the integers.
   This models ordinary series composition of the undeformed gadget. -/
namespace RHChainTransfer

inductive Color | red | green | blue deriving DecidableEq
open Color

def total (v : Color → Int) := v red + v green + v blue

def step (v : Color → Int) : Color → Int
  | red => v green + v blue
  | green => v red + v blue
  | blue => v red + v green

def iterate (v : Color → Int) : Nat → Color → Int
  | 0 => v
  | k + 1 => step (iterate v k)

theorem step_at (v : Color → Int) (a : Color) : step v a = total v - v a := by
  cases a <;> simp [step, total] <;> omega

/-- With a fixed starting distribution, the total doubles at each step. -/
theorem row_total (v : Color → Int) (m : Nat) :
    total (iterate v m) = 2 ^ m * total v := by
  induction m with
  | zero => simp [iterate]
  | succ m ih =>
    have h (w : Color → Int) : total (step w) = 2 * total w := by
      unfold total
      simp only [step]
      omega
    rw [iterate, h, ih, Int.pow_succ]
    simp [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

/-- Any difference between two end colors changes only by a sign. -/
theorem contrast (v : Color → Int) (m : Nat) (a b : Color) :
    iterate v m a - iterate v m b = (-1 : Int) ^ m * (v a - v b) := by
  induction m with
  | zero => simp [iterate]
  | succ m ih =>
    have h (w : Color → Int) : step w a - step w b = -(w a - w b) := by
      rw [step_at, step_at]
      omega
    change step (iterate v m) a - step (iterate v m) b = _
    rw [h, ih, Int.pow_succ]
    simp

def start (a : Color) (b : Color) : Int := if a = b then 1 else 0

theorem equal_minus_distinct (m : Nat) (a b : Color) (hab : a ≠ b) :
    iterate (start a) m a - iterate (start a) m b = (-1 : Int) ^ m := by
  simpa [start, hab] using contrast (start a) m a b

theorem fixed_start_total (m : Nat) (a : Color) :
    total (iterate (start a) m) = 2 ^ m := by
  rw [row_total]
  cases a <;> simp [start, total]

/-- Model a permutation of the three color names at any join. -/
structure Relabel where
  apply : Color → Color
  onto : ∀ y, ∃ x, apply x = y
  injective : ∀ x y, apply x = apply y → x = y

def relabeled (v : Color → Int) : List Relabel → Color → Int
  | [] => v
  | h :: t => fun a => step (relabeled v t) (h.apply a)

def follow : List Relabel → Color → Color
  | [] => id
  | h :: t => fun a => follow t (h.apply a)

theorem follow_onto (labels : List Relabel) (y : Color) : ∃ x, follow labels x = y := by
  induction labels generalizing y with
  | nil => exact ⟨y, rfl⟩
  | cons h t ih =>
    obtain ⟨j, hj⟩ := ih y
    obtain ⟨x, hx⟩ := h.onto j
    exact ⟨x, by simp [follow, hx, hj]⟩

theorem relabeled_contrast (v : Color → Int) (labels : List Relabel) (a b : Color) :
    relabeled v labels a - relabeled v labels b =
      (-1 : Int) ^ labels.length * (v (follow labels a) - v (follow labels b)) := by
  induction labels generalizing a b with
  | nil => simp [relabeled, follow]
  | cons h t ih =>
    have negdiff (w : Color → Int) (x y : Color) : step w x - step w y = -(w x - w y) := by
      rw [step_at, step_at]
      omega
    simp only [relabeled, follow, List.length_cons, negdiff, ih, Int.pow_succ]
    simp

theorem unit_contrast_survives (labels : List Relabel) :
    ∃ a b, relabeled (start red) labels a - relabeled (start red) labels b =
      (-1 : Int) ^ labels.length := by
  obtain ⟨a, ha⟩ := follow_onto labels red
  obtain ⟨b, hb⟩ := follow_onto labels green
  exact ⟨a, b, by simp [relabeled_contrast, ha, hb, start]⟩

#print axioms unit_contrast_survives
#print axioms equal_minus_distinct
#print axioms fixed_start_total
end RHChainTransfer
