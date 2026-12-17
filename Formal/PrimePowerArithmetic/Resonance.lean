import Std

/-! Discrete, stroboscopic part of the coupled-ring model. -/
namespace Resonance

-- The two reflections compose to a modular correction after reduction.
theorem reflections (x d : Int) : -(-x) - d = x - d := by omega

theorem window_unique (x a b : Int)
    (near : -7000 ≤ x-a ∧ x-a ≤ 7000)
    (other : -7000 ≤ x-b ∧ x-b ≤ 7000)
    (apart : a = b ∨ a+15015 ≤ b ∨ b+15015 ≤ a) : a = b := by omega

theorem safe_phase (n err : Int)
    (hn : 0 ≤ n ∧ n ≤ 10920) (he : -1540 ≤ err ∧ err ≤ 1540) :
    -7000 ≤ n+err-5460 ∧ n+err-5460 ≤ 7000 := by omega

variable {X F : Type}

def openPair [DecidableEq F] (home key flag : F) : F :=
  if flag = home then key else if flag = key then home else flag

theorem pair_twice [DecidableEq F] (home key flag : F) :
    openPair home key (openPair home key flag) = flag := by
  unfold openPair
  grind

def pulse [DecidableEq F] (home : F) (select : X → F) (shift : F → X → X)
    (z : X × F) : X × F :=
  let f := openPair home (select z.1) z.2
  (shift f z.1, f)

def undo [DecidableEq F] (home : F) (select : X → F) (restore : F → X → X)
    (z : X × F) : X × F :=
  let y := restore z.2 z.1
  (y, openPair home (select y) z.2)

-- Does not require a valid codeword, a single error or a blank flag.
theorem round_trip [DecidableEq F] (home : F) (select : X → F)
    (shift restore : F → X → X) (h : ∀ f x, restore f (shift f x) = x)
    (z : X × F) :
    undo home select restore (pulse home select shift z) = z := by
  obtain ⟨x,f⟩ := z
  simp [undo, pulse, h, pair_twice]

theorem clean_start [DecidableEq F] (home : F) (select : X → F)
    (shift : F → X → X) (x : X) :
    pulse home select shift (x,home) = (shift (select x) x, select x) := by
  simp [pulse, openPair]

-- Different received words with the same corrected output need different flags.
theorem record_separates (go back : X × F → X × F)
    (inv : ∀ z, back (go z) = z) (home : F) (x y : X)
    (different : x ≠ y) (agree : (go (x,home)).1 = (go (y,home)).1) :
    (go (x,home)).2 ≠ (go (y,home)).2 := by
  intro h
  have e : go (x,home) = go (y,home) := Prod.ext agree h
  have u := congrArg back e
  rw [inv, inv] at u
  exact different (congrArg Prod.fst u)

-- Each single-block change must leave a correct linear output unchanged.
-- In an affine readout, its effect is independent of the other blocks.
theorem affine_obstruction (base : Int) (effect : Nat → Int)
    (fixed : ∀ j, base + effect j = base) (changes : List Nat) :
    base + (changes.map effect).sum = base := by
  have zero : ∀ j, effect j = 0 := by
    intro j
    have h := fixed j
    omega
  induction changes with
  | nil => simp
  | cons j rest ih => simp [zero, ih]

#print axioms reflections
#print axioms window_unique
#print axioms safe_phase
#print axioms pair_twice
#print axioms round_trip
#print axioms clean_start
#print axioms record_separates
#print axioms affine_obstruction
end Resonance
