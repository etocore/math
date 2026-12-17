import Std

/-!
Pairwise information does not determine a maximum of three observations.

Each law is represented by its sum over four equiprobable sign triples.
Divide totals by four to get expectations. The two parity laws give the
same total for every function of any pair of coordinates.
-/
namespace ParityMax

structure Box where
  a0 : Int
  a1 : Int
  b0 : Int
  b1 : Int
  c0 : Int
  c1 : Int

abbrev Observable := Int → Int → Int → Int

/-- Signs (+++), (+−−), (−+−), (−−+). -/
def pos (s : Box) (f : Observable) : Int :=
  f s.a1 s.b1 s.c1 + f s.a1 s.b0 s.c0 + f s.a0 s.b1 s.c0 + f s.a0 s.b0 s.c1

/-- Signs (−−−), (−++), (+−+), (++−). -/
def neg (s : Box) (f : Observable) : Int :=
  f s.a0 s.b0 s.c0 + f s.a0 s.b1 s.c1 + f s.a1 s.b0 s.c1 + f s.a1 s.b1 s.c0

def top (a b c : Int) : Int := max a (max b c)

theorem same_pairs (s : Box) (f : Int → Int → Int) :
    pos s (fun a b _ => f a b) = neg s (fun a b _ => f a b) ∧
    pos s (fun a _ c => f a c) = neg s (fun a _ c => f a c) ∧
    pos s (fun _ b c => f b c) = neg s (fun _ b c => f b c) := by
  simp only [pos,neg]
  omega

theorem same_differences (s : Box) (g : Int → Int) :
    pos s (fun a b _ => g (a-b)) = neg s (fun a b _ => g (a-b)) ∧
    pos s (fun a _ c => g (a-c)) = neg s (fun a _ c => g (a-c)) ∧
    pos s (fun _ b c => g (b-c)) = neg s (fun _ b c => g (b-c)) :=
  same_pairs s (fun u v => g (u-v))

def ordered (s : Box) : Prop := s.a0 ≤ s.a1 ∧ s.b0 ≤ s.b1 ∧ s.c0 ≤ s.c1

def overlap (s : Box) : Int :=
  max 0 (min (min s.a1 s.b1) s.c1 - max (max s.a0 s.b0) s.c0)

private theorem inc (l h t : Int) (hl : l ≤ h) :
    max h t - max l t = max 0 (h - max l t) := by
  omega

private theorem trim (l h u v : Int) (hu : u ≤ v) :
    max 0 (h - max l u) - max 0 (h - max l v) =
    max 0 (min h v - max l u) := by
  omega

private theorem face (a b c d t : Int) (ha : a ≤ b) (hc : c ≤ d) :
    (top b c t - top a c t) - (top b d t - top a d t) =
    max 0 (min b d - max (max a c) t) := by
  unfold top
  rw [inc a b _ ha, inc a b _ ha]
  rw [show max a (max c t) = max (max a t) c by omega,
      show max a (max d t) = max (max a t) d by omega,
      trim _ _ c d hc]
  congr 2
  omega

/-- Difference of the sums is exactly the width of the common interval. -/
theorem max_gap (s : Box) (h : ordered s) :
    pos s top - neg s top = overlap s := by
  obtain ⟨ha,hb,hc⟩ := h
  have f0 := face _ _ _ _ s.c0 ha hb
  have f1 := face _ _ _ _ s.c1 ha hb
  unfold pos neg overlap
  rw [← trim _ _ _ _ hc, ← f0, ← f1]
  omega


def centered (x y z : Int) : Box := ⟨-x,x,-y,y,-z,z⟩

def zeroMeans (L : Observable → Int) : Prop :=
  L (fun x _ _ => x) = 0 ∧ L (fun _ y _ => y) = 0 ∧ L (fun _ _ z => z) = 0

theorem centered_means (x y z : Int) :
    zeroMeans (pos (centered x y z)) ∧ zeroMeans (neg (centered x y z)) := by
  simp only [zeroMeans,pos,neg,centered]
  omega

theorem centered_gap (x y z : Int) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    pos (centered x y z) top - neg (centered x y z) top = 2 * min (min x y) z := by
  rw [max_gap _ (by simp only [ordered,centered]; omega)]
  simp only [overlap,centered]
  omega

/-- The canonical unit-radius sign example, with exact totals 4 versus 2. -/
theorem counterexample :
    ∃ s : Box, zeroMeans (pos s) ∧ zeroMeans (neg s) ∧
    (∀ f : Int → Int → Int,
      pos s (fun a b _ => f a b) = neg s (fun a b _ => f a b) ∧
      pos s (fun a _ c => f a c) = neg s (fun a _ c => f a c) ∧
      pos s (fun _ b c => f b c) = neg s (fun _ b c => f b c)) ∧
    pos s top = 4 ∧ neg s top = 2 := by
  exact ⟨centered 1 1 1, (centered_means 1 1 1).1, (centered_means 1 1 1).2,
    same_pairs _, by decide, by decide⟩

/-- An arbitrary deterministic shift of each coordinate leaves a tent-shaped gap. -/
def shifted (a b c r : Int) : Box := ⟨a-r,a+r,b-r,b+r,c-r,c+r⟩

theorem shifted_gap (a b c r : Int) (hr : 0 ≤ r) :
    pos (shifted a b c r) top - neg (shifted a b c r) top =
      max 0 (2*r - (max (max a b) c - min (min a b) c)) := by
  rw [max_gap _ (by simp only [ordered,shifted]; omega)]
  simp only [overlap,shifted]
  omega

/- A signed table of differences of two joint laws, after clearing denominators.
Its coordinates record mass differences at the eight possible bit triples. -/
structure Change where
  m000 : Int
  m001 : Int
  m010 : Int
  m011 : Int
  m100 : Int
  m101 : Int
  m110 : Int
  m111 : Int

def pairSumsZero (w : Change) : Prop :=
  w.m000 + w.m001 = 0 ∧ w.m010 + w.m011 = 0 ∧
  w.m100 + w.m101 = 0 ∧ w.m110 + w.m111 = 0 ∧
  w.m000 + w.m010 = 0 ∧ w.m001 + w.m011 = 0 ∧
  w.m100 + w.m110 = 0 ∧ w.m101 + w.m111 = 0 ∧
  w.m000 + w.m100 = 0 ∧ w.m001 + w.m101 = 0 ∧
  w.m010 + w.m110 = 0 ∧ w.m011 + w.m111 = 0

def weighted (w : Change) (s : Box) (f : Observable) : Int :=
  w.m000 * f s.a0 s.b0 s.c0 + w.m001 * f s.a0 s.b0 s.c1 +
  w.m010 * f s.a0 s.b1 s.c0 + w.m011 * f s.a0 s.b1 s.c1 +
  w.m100 * f s.a1 s.b0 s.c0 + w.m101 * f s.a1 s.b0 s.c1 +
  w.m110 * f s.a1 s.b1 s.c0 + w.m111 * f s.a1 s.b1 s.c1

def parity (t : Int) : Change := ⟨-t,t,t,-t,t,-t,-t,t⟩

theorem classification (w : Change) :
    pairSumsZero w ↔ w = parity w.m111 := by
  cases w
  simp only [pairSumsZero,parity,Change.mk.injEq]
  grind

theorem weighted_gap (w : Change) (s : Box) (h : pairSumsZero w)
    (f : Observable) : weighted w s f = w.m111 * (pos s f - neg s f) := by
  conv => lhs; rw [(classification w).mp h]
  simp only [weighted,pos,neg,parity]
  grind

theorem weighted_max (w : Change) (s : Box) (h : pairSumsZero w) (hs : ordered s) :
    weighted w s top = w.m111 * overlap s := by
  rw [weighted_gap w s h, max_gap s hs]

#print axioms same_pairs
#print axioms same_differences
#print axioms max_gap
#print axioms centered_means
#print axioms centered_gap
#print axioms counterexample
#print axioms shifted_gap
#print axioms classification
#print axioms weighted_gap
#print axioms weighted_max

end ParityMax

