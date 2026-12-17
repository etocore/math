import Std

/-!
A stationary sector and a moving trajectory can be compared at a tick.
The observer only receives simultaneous-hit bits, never a tick or a number.
The second part treats the weaker passive observation separately.
-/
namespace TrajectoryRing

def Hit (q start stride target tick : Int) : Prop :=
  q ∣ target - (start + stride * tick)

/-- A unit clock from zero hits b at the same tick as a second clock hits c. -/
def Event (q b start stride c : Int) : Prop :=
  ∃ t : Int, Hit q 0 1 b t ∧ Hit q start stride c t

theorem event_iff (q b s v c : Int) :
    Event q b s v c ↔ q ∣ c - (s + v*b) := by
  unfold Event Hit
  constructor
  · rintro ⟨t, ⟨k,hk⟩, ⟨l,hl⟩⟩
    refine ⟨l - v*k, ?_⟩
    calc
      c - (s + v*b) = (c - (s + v*t)) - v*(b - (0 + 1*t)) := by grind
      _ = _ := by rw [hk, hl]; grind
  · intro h
    exact ⟨b, by simp, h⟩

/-- Combining divisible differences with an explicit coprimality witness. -/
theorem join_iff {m n : Int} (cop : ∃ u v : Int, m*u + n*v = 1) (d : Int) :
    m*n ∣ d ↔ m ∣ d ∧ n ∣ d := by
  constructor
  · rintro ⟨k,h⟩
    exact ⟨⟨n*k, by rw [h]; grind⟩, ⟨m*k, by rw [h]; grind⟩⟩
  · rintro ⟨⟨i,hi⟩, ⟨j,hj⟩⟩
    obtain ⟨u,v,huv⟩ := cop
    refine ⟨u*j + v*i, ?_⟩
    calc
      d = (m*u+n*v)*d := by rw [huv,Int.one_mul]
      _ = m*u*d + n*v*d := by grind
      _ = m*u*(n*j) + n*v*(m*i) := by rw [← hj, ← hi]
      _ = _ := by grind

/-- A certificate for any finite list of pairwise coprime channels. -/
inductive Channels : List Int → Int → Prop where
  | one (q : Int) : Channels [q] q
  | add {ms : List Int} {m q : Int} (prev : Channels ms m)
      (cop : ∃ u v : Int, q*u + m*v = 1) : Channels (q :: ms) (q*m)

theorem Channels.all_iff {ms : List Int} {m : Int} (h : Channels ms m) (d : Int) :
    (∀ q ∈ ms, q ∣ d) ↔ m ∣ d := by
  induction h with
  | one => simp
  | add _ cop ih =>
    rw [join_iff cop, ← ih]
    simp

/-- This interface uses only two marks and the simultaneous-hit relation. -/
def Plus {X : Type} (E : X → X → X → X → Prop) (one a b c : X) : Prop :=
  E b a one c

def Times {X : Type} (E : X → X → X → X → Prop) (zero a b c : X) : Prop :=
  E b zero a c

def observe {X : Type} (name : X → Int) (ms : List Int) (b s v c : X) : Prop :=
  ∀ q ∈ ms, Event q (name b) (name s) (name v) (name c)

theorem recover {X : Type} (name : X → Int) {ms : List Int} {m : Int}
    (h : Channels ms m) (o u : X) (ho : name o = 0) (hu : name u = 1) (a b c : X) :
    (Plus (observe name ms) u a b c ↔ m ∣ name c - (name a + name b)) ∧
    (Times (observe name ms) o a b c ↔ m ∣ name c - name a * name b) := by
  simp [Plus, Times, observe, event_iff, ho, hu, h.all_iff]

/-- One fixed launch delivers the graph of the directed unit step. -/
theorem successor_iff {X : Type} (name : X → Int) {ms : List Int} {m : Int}
    (h : Channels ms m) (u : X) (hu : name u = 1) (b c : X) :
    observe name ms b u u c ↔ m ∣ name c - (name b + 1) := by
  simp [observe, event_iff, hu, h.all_iff, Int.add_comm]

theorem channels105 : Channels [3,5,7] 105 := by
  have small : Channels [5,7] (5*7) :=
    Channels.add (Channels.one 7) ⟨3,-2,by decide⟩
  exact Channels.add (q := 3) small ⟨12,-1,by decide⟩

/- Passive data. In a prime power channel, fine means equality modulo q.
Coarse means equality modulo q/p. Both tests are available from periods. -/
theorem separate {X : Type} (coarse : X → X → Prop) (marked : X → Prop)
    (link : ∀ x y z, coarse x z → coarse y z → coarse x y)
    (covered : ∀ x, ∃ z, marked z ∧ coarse x z)
    (missing : ∀ x y, coarse x y → ¬ marked x → ¬ marked y → x = y)
    (x y : X)
    (same : ∀ z, marked z → ((x = z ↔ y = z) ∧ (coarse x z ↔ coarse y z))) :
    x = y := by
  by_cases mx : marked x
  · exact ((same x mx).1.mp rfl).symm
  by_cases my : marked y
  · exact (same y my).1.mpr rfl
  obtain ⟨z,mz,xz⟩ := covered x
  exact missing x y (link x y z xz ((same z mz).2.mp xz)) mx my

#print axioms event_iff
#print axioms join_iff
#print axioms Channels.all_iff
#print axioms recover
#print axioms successor_iff
#print axioms channels105
#print axioms separate
end TrajectoryRing
