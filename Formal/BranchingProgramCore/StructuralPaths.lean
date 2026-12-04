import BranchingProgramCore

open scoped BigOperators

/-!
Actual signed computations, with free transitions, and the order-free anchor
argument. A structural walk is independent of an input. In particular, the
syntactic quota is required even on inconsistent accepting walks.
-/
namespace BranchingProgramCore.StructuralPaths

set_option autoImplicit false

variable {V S : Type*}

/-- A free transition is none; some (v,b) tests the signed literal v=b. -/
abbrev Label (V : Type*) := Option (V × Bool)

/-- The relation permits nondeterminism and arbitrary query order.
No length or layering assumption is built into the model. -/
structure Program (V S : Type*) where
  edge : S → Label V → S → Prop
  start : S
  accepting : S → Prop

/-- A finite structural walk, retaining its complete sequence of labels. -/
def Walk (P : Program V S) : S → List (Label V) → S → Prop
  | a, [], b => a = b
  | a, l :: ls, b => ∃ c, P.edge a l c ∧ Walk P c ls b

theorem walk_append_iff (P : Program V S) (a b : S)
    (p q : List (Label V)) :
    Walk P a (p ++ q) b ↔ ∃ c, Walk P a p c ∧ Walk P c q b := by
  induction p generalizing a with
  | nil => simp [Walk]
  | cons l ls ih =>
    simp only [List.cons_append, Walk, ih]
    constructor
    · rintro ⟨m, hm, c, hmc, hcb⟩
      exact ⟨c, ⟨m, hm, hmc⟩, hcb⟩
    · rintro ⟨c, ⟨m, hm, hmc⟩, hcb⟩
      exact ⟨m, hm, c, hmc, hcb⟩

/-- The same literal can be tested repeatedly; a free arc imposes no test. -/
def Consistent (x : V → Bool) (p : List (Label V)) : Prop :=
  ∀ v b, some (v, b) ∈ p → x v = b

theorem consistent_append (x : V → Bool) (p q : List (Label V)) :
    Consistent x (p ++ q) ↔ Consistent x p ∧ Consistent x q := by
  constructor
  · intro h
    constructor
    · intro v b hv
      exact h v b (List.mem_append.mpr (Or.inl hv))
    · intro v b hv
      exact h v b (List.mem_append.mpr (Or.inr hv))
  · rintro ⟨hp, hq⟩ v b hv
    rcases List.mem_append.mp hv with h | h
    · exact hp v b h
    · exact hq v b h

def Accepts (P : Program V S) (x : V → Bool) : Prop :=
  ∃ q p, P.accepting q ∧ Walk P P.start p q ∧ Consistent x p

def Computes (P : Program V S) (f : (V → Bool) → Bool) : Prop :=
  ∀ x, Accepts P x ↔ f x = true

variable [DecidableEq V]

def readCount (v : V) : List (Label V) → ℕ
  | [] => 0
  | none :: ls => readCount v ls
  | some (u, _) :: ls => (if v = u then 1 else 0) + readCount v ls

def footprint : List (Label V) → Finset V
  | [] => ∅
  | none :: ls => footprint ls
  | some (u, _) :: ls => insert u (footprint ls)

theorem readCount_append (v : V) (p q : List (Label V)) :
    readCount v (p ++ q) = readCount v p + readCount v q := by
  induction p with
  | nil => simp [readCount]
  | cons l ls ih =>
    cases l with
    | none => simpa [readCount] using ih
    | some ub =>
      obtain ⟨u, b⟩ := ub
      simp [readCount, ih, Nat.add_assoc]

theorem mem_footprint_iff (v : V) (p : List (Label V)) :
    v ∈ footprint p ↔ ∃ b : Bool, some (v,b) ∈ p := by
  induction p with
  | nil => simp [footprint]
  | cons l ls ih =>
    cases l with
    | none => simp [footprint, ih]
    | some ub =>
      obtain ⟨u,b⟩ := ub
      change v ∈ insert u (footprint ls) ↔ ∃ c : Bool, some (v,c) ∈ some (u,b) :: ls
      rw [Finset.mem_insert, ih]
      constructor
      · rintro (heq | ⟨c,hc⟩)
        · subst u
          exact ⟨b, by simp⟩
        · exact ⟨c, List.mem_cons.mpr (Or.inr hc)⟩
      · rintro ⟨c,hc⟩
        rcases List.mem_cons.mp hc with heq | heq
        · exact Or.inl (congrArg Prod.fst (Option.some.inj heq))
        · exact Or.inr ⟨c,heq⟩

theorem footprint_read_positive (v : V) (p : List (Label V)) :
    v ∈ footprint p ↔ 0 < readCount v p := by
  induction p with
  | nil => simp [footprint, readCount]
  | cons l ls ih =>
    cases l with
    | none => simpa [footprint, readCount] using ih
    | some ub =>
      obtain ⟨u,b⟩ := ub
      by_cases h : v = u
      · simp [footprint, readCount, h]
      · simpa [footprint, readCount, h] using ih

theorem footprint_append (p q : List (Label V)) :
    footprint (p ++ q) = footprint p ∪ footprint q := by
  ext v
  simp only [Finset.mem_union, mem_footprint_iff, List.mem_append]
  constructor
  · rintro ⟨b, hb | hb⟩
    · exact Or.inl ⟨b,hb⟩
    · exact Or.inr ⟨b,hb⟩
  · rintro (⟨b,hb⟩ | ⟨b,hb⟩)
    · exact ⟨b,Or.inl hb⟩
    · exact ⟨b,Or.inr hb⟩

/-- The quota applies to all structural accepting walks. For acyclic programs
these are exactly structural accepting paths. -/
def SyntacticQuota [Fintype V] (P : Program V S) (k h : ℕ) : Prop :=
  ∀ q p, P.accepting q → Walk P P.start p q →
    (Finset.univ.filter (fun v => k < readCount v p)).card ≤ h

/-- Flip one input bit. -/
def flip (x : V → Bool) (v : V) (u : V) : Bool :=
  if u = v then !(x u) else x u

/-- Every accepted vertex of the Boolean cube has no accepted neighbor. -/
def Isolated (f : (V → Bool) → Bool) : Prop :=
  ∀ x v, f x = true → f (flip x v) = false

def bit (b : Bool) : ℕ := if b then 1 else 0

def weight [Fintype V] (x : V → Bool) : ℕ := ∑ v : V, bit (x v)

/-- An ordinary parity guard, independent of the underlying predicate. -/
def parityGuard [Fintype V] (f : (V → Bool) → Bool) (b : ℕ)
    (x : V → Bool) : Bool :=
  f x && decide (weight x % 2 = b)

theorem weight_flip [Fintype V] (x : V → Bool) (v : V) :
    weight (flip x v) + bit (x v) = weight x + bit (!(x v)) := by
  have hs :
      (∑ u ∈ (Finset.univ : Finset V).erase v, bit (flip x v u)) =
        ∑ u ∈ (Finset.univ : Finset V).erase v, bit (x u) := by
    apply Finset.sum_congr rfl
    intro u hu
    have hne := (Finset.mem_erase.mp hu).1
    simp [flip, hne]
  have h1 := Finset.sum_erase_add (Finset.univ : Finset V)
    (fun u => bit (flip x v u)) (Finset.mem_univ v)
  have h2 := Finset.sum_erase_add (Finset.univ : Finset V)
    (fun u => bit (x u)) (Finset.mem_univ v)
  simp only [weight]
  rw [← h1, ← h2, hs]
  have hv : flip x v v = !(x v) := by simp [flip]
  rw [hv]
  exact Nat.add_right_comm _ _ _

theorem parityGuard_isolated [Fintype V] (f : (V → Bool) → Bool) (b : ℕ) :
    Isolated (parityGuard f b) := by
  intro x v hx
  have hx' : f x = true ∧ weight x % 2 = b := by
    simpa [parityGuard] using hx
  cases he : parityGuard f b (flip x v) with
  | false => rfl
  | true =>
    have he' : f (flip x v) = true ∧ weight (flip x v) % 2 = b := by
      simpa [parityGuard] using he
    have hw := weight_flip x v
    cases hv : x v <;> simp [bit, hv] at hw <;> omega

/-- Soundness and sensitivity imply full coverage on every consistent
accepting walk; no coverage of inconsistent walks is assumed. -/
theorem accepted_walk_coverage [Fintype V] (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (x : V → Bool) (q : S) (p : List (Label V))
    (hstop : P.accepting q) (hw : Walk P P.start p q) (hc : Consistent x p) :
    footprint p = Finset.univ := by
  have hx : f x = true := (hcomp x).1 ⟨q,p,hstop,hw,hc⟩
  ext v
  constructor
  · intro _
    exact Finset.mem_univ v
  · intro _
    by_contra hmiss
    have hc' : Consistent (flip x v) p := by
      intro u b hu
      have hne : u ≠ v := by
        intro heq
        subst u
        exact hmiss ((mem_footprint_iff v p).2 ⟨b,hu⟩)
      simpa [flip,hne] using hc u b hu
    have hbad : f (flip x v) = true := (hcomp (flip x v)).1 ⟨q,p,hstop,hw,hc'⟩
    rw [hiso x v hx] at hbad
    contradiction

private theorem footprint_snoc_le (p : List (Label V)) (l : Label V) :
    (footprint (p ++ [l])).card ≤ (footprint p).card + 1 := by
  rw [footprint_append]
  have h : (footprint [l]).card ≤ 1 := by
    cases l with
    | none => simp [footprint]
    | some ub =>
      obtain ⟨u,b⟩ := ub
      simp [footprint]
  exact le_trans (Finset.card_union_le _ _) (Nat.add_le_add_left h _)

private theorem split_footprint_aux (pre rest : List (Label V)) (m : ℕ)
    (hlo : (footprint pre).card ≤ m)
    (hhi : m ≤ (footprint (pre ++ rest)).card) :
    ∃ p q, pre ++ rest = p ++ q ∧ (footprint p).card = m := by
  induction rest generalizing pre with
  | nil =>
    simp only [List.append_nil] at hhi
    exact ⟨pre, [], rfl, Nat.le_antisymm hlo hhi⟩
  | cons l ls ih =>
    by_cases heq : (footprint pre).card = m
    · exact ⟨pre,l::ls,rfl,heq⟩
    · have hinc := footprint_snoc_le pre l
      have hlo' : (footprint (pre ++ [l])).card ≤ m := by omega
      have hhi' : m ≤ (footprint ((pre ++ [l]) ++ ls)).card := by
        simpa [List.append_assoc] using hhi
      simpa [List.append_assoc] using ih (pre ++ [l]) hlo' hhi'

/-- A walk covering at least m distinct variables has a prefix covering
exactly m. This does not prescribe any variable order. -/
theorem split_footprint (p : List (Label V)) (m : ℕ)
    (hm : m ≤ (footprint p).card) :
    ∃ pre post, p = pre ++ post ∧ (footprint pre).card = m := by
  simpa using split_footprint_aux ([] : List (Label V)) p m (by simp [footprint]) (by simpa using hm)

structure CutWitness (P : Program V S) (x : V → Bool) (m : ℕ) where
  cut : S
  stop : S
  pre : List (Label V)
  post : List (Label V)
  front : Walk P P.start pre cut
  back : Walk P cut post stop
  final : P.accepting stop
  preOk : Consistent x pre
  postOk : Consistent x post
  balanced : (footprint pre).card = m

theorem exists_cutWitness [Fintype V] (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (x : V → Bool) (hx : f x = true) (m : ℕ) (hm : m ≤ Fintype.card V) :
    Nonempty (CutWitness P x m) := by
  obtain ⟨q,labels,hstop,hw,hc⟩ := (hcomp x).2 hx
  have hcover := accepted_walk_coverage P f hcomp hiso x q labels hstop hw hc
  have hbound : m ≤ (footprint labels).card := by simpa [hcover] using hm
  obtain ⟨pre,post,hlabels,hsize⟩ := split_footprint labels m hbound
  rw [hlabels] at hw hc
  obtain ⟨c,hpre,hpost⟩ := (walk_append_iff P P.start q pre post).1 hw
  obtain ⟨hp,hq⟩ := (consistent_append x pre post).1 hc
  exact ⟨⟨c,q,pre,post,hpre,hpost,hstop,hp,hq,hsize⟩⟩

theorem cut_coverage [Fintype V] (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (x : V → Bool) (m : ℕ) (w : CutWitness P x m) :
    footprint w.pre ∪ footprint w.post = Finset.univ := by
  rw [← footprint_append]
  exact accepted_walk_coverage P f hcomp hiso x w.stop (w.pre ++ w.post) w.final
    ((walk_append_iff P P.start w.stop w.pre w.post).2 ⟨w.cut,w.front,w.back⟩)
    ((consistent_append x w.pre w.post).2 ⟨w.preOk,w.postOk⟩)

/-- An arbitrary structural splice inherits the global syntactic quota. -/
theorem splice_overlap_bound [Fintype V] (P : Program V S) (h : ℕ)
    (hq : SyntacticQuota P 1 h) (c q : S) (pre post : List (Label V))
    (hp : Walk P P.start pre c) (hs : Walk P c post q) (hf : P.accepting q) :
    (footprint pre ∩ footprint post).card ≤ h := by
  have hw : Walk P P.start (pre ++ post) q :=
    (walk_append_iff P P.start q pre post).2 ⟨c,hp,hs⟩
  have hheavy := hq q (pre ++ post) hf hw
  simp only [readCount_append] at hheavy
  apply le_trans ?_ hheavy
  exact BranchingProgramCore.splice_inter_le_heavy (footprint pre) (footprint post)
    (fun v => readCount v pre) (fun v => readCount v post)
    (fun v hv => (footprint_read_positive v pre).1 hv)
    (fun v hv => (footprint_read_positive v post).1 hv)

/-- For every path through an anchor's state, both signed cross-probe sets
have cardinality at most h. No consistency of the two structural splices
is required. -/
theorem cut_anchor_masks [Fintype V] (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (h : ℕ) (hq : SyntacticQuota P 1 h)
    (x z : V → Bool) (m : ℕ) (a : CutWitness P x m) (w : CutWitness P z m)
    (hsame : w.cut = a.cut) :
    (footprint w.pre \ footprint a.pre).card ≤ h ∧
      (footprint a.pre ∩ footprint w.post).card ≤ h := by
  have hwp : Walk P P.start w.pre a.cut := by simpa only [hsame] using w.front
  have hws : Walk P a.cut w.post w.stop := by simpa only [hsame] using w.back
  have h1 := splice_overlap_bound P h hq a.cut a.stop w.pre a.post hwp a.back a.final
  have h2 := splice_overlap_bound P h hq a.cut w.stop a.pre w.post a.front hws w.final
  have hc := cut_coverage P f hcomp hiso x m a
  constructor
  · apply le_trans (Finset.card_le_card ?_) h1
    intro v hv
    obtain ⟨hpre, hnot⟩ := Finset.mem_sdiff.mp hv
    have hu : v ∈ footprint a.pre ∪ footprint a.post := by rw [hc]; exact Finset.mem_univ v
    exact Finset.mem_inter.mpr ⟨hpre, (Finset.mem_union.mp hu).resolve_left hnot⟩
  · exact h2

/-- The hybrid takes the left block from z and the remaining block from x. -/
def hybrid (L : Finset V) (z x : V → Bool) (v : V) : Bool :=
  if v ∈ L then z v else x v

theorem hybrid_prefix_consistent (L : Finset V) (z x : V → Bool)
    (p : List (Label V)) (hz : Consistent z p)
    (hagree : ∀ v ∈ footprint p \ L, x v = z v) :
    Consistent (hybrid L z x) p := by
  intro v b hv
  by_cases hL : v ∈ L
  · simpa [hybrid,hL] using hz v b hv
  · have hq := (mem_footprint_iff v p).2 ⟨b,hv⟩
    have he := hagree v (Finset.mem_sdiff.mpr ⟨hq,hL⟩)
    simpa [hybrid,hL,he] using hz v b hv

theorem hybrid_suffix_consistent (L : Finset V) (z x : V → Bool)
    (p : List (Label V)) (hx : Consistent x p)
    (hagree : ∀ v ∈ L ∩ footprint p, z v = x v) :
    Consistent (hybrid L z x) p := by
  intro v b hv
  by_cases hL : v ∈ L
  · have hq := (mem_footprint_iff v p).2 ⟨b,hv⟩
    have he := hagree v (Finset.mem_inter.mpr ⟨hL,hq⟩)
    simpa [hybrid,hL,he] using hx v b hv
  · simpa [hybrid,hL] using hx v b hv

/-- This is the signed hybrid soundness step, on actual walks of the program.
Matching labels on cross probes makes the structural splice consistent. -/
theorem cut_hybrid_sound (P : Program V S) (f : (V → Bool) → Bool)
    (hcomp : Computes P f) (L : Finset V)
    (z x : V → Bool) (m : ℕ) (w : CutWitness P z m) (u : CutWitness P x m)
    (hsame : w.cut = u.cut)
    (hpre : ∀ v ∈ footprint w.pre \ L, x v = z v)
    (hpost : ∀ v ∈ L ∩ footprint u.post, z v = x v) :
    f (hybrid L z x) = true := by
  have hp : Walk P P.start w.pre u.cut := by simpa only [hsame] using w.front
  have hw := (walk_append_iff P P.start u.stop w.pre u.post).2 ⟨u.cut,hp,u.back⟩
  have hc := (consistent_append (hybrid L z x) w.pre u.post).2
    ⟨hybrid_prefix_consistent L z x w.pre w.preOk hpre,
      hybrid_suffix_consistent L z x u.post u.postOk hpost⟩
  exact (hcomp (hybrid L z x)).1 ⟨u.stop,w.pre ++ u.post,u.final,hw,hc⟩

/-- At zero exceptions every state class is contained in a single accepting
rectangle across its anchor partition, even in free variable order. -/
theorem zero_quota_hybrid [Fintype V] (P : Program V S)
    (f : (V → Bool) → Bool) (hcomp : Computes P f) (hiso : Isolated f)
    (hq : SyntacticQuota P 1 0) (a z x : V → Bool) (m : ℕ)
    (anchor : CutWitness P a m) (w : CutWitness P z m) (u : CutWitness P x m)
    (hz : w.cut = anchor.cut) (hx : u.cut = anchor.cut) :
    f (hybrid (footprint anchor.pre) z x) = true := by
  have h1 := (cut_anchor_masks P f hcomp hiso 0 hq a z m anchor w hz).1
  have h2 := (cut_anchor_masks P f hcomp hiso 0 hq a x m anchor u hx).2
  have he1 : footprint w.pre \ footprint anchor.pre = ∅ :=
    Finset.card_eq_zero.mp (Nat.eq_zero_of_le_zero h1)
  have he2 : footprint anchor.pre ∩ footprint u.post = ∅ :=
    Finset.card_eq_zero.mp (Nat.eq_zero_of_le_zero h2)
  apply cut_hybrid_sound P f hcomp (footprint anchor.pre) z x m w u (hz.trans hx.symm)
  · intro v hv
    rw [he1] at hv
    exact (Finset.notMem_empty v hv).elim
  · intro v hv
    rw [he2] at hv
    exact (Finset.notMem_empty v hv).elim

end BranchingProgramCore.StructuralPaths
