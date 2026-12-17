import Std

/-! Algebraic components of the local Hamiltonian model. -/
namespace LocalChain

-- Times in half units. Stage j acts on [5j+2,5j+4].
theorem isolated (i j t : Nat) (a : 5*i+2 ≤ t) (b : t ≤ 5*i+4)
    (c : 5*j+2 ≤ t) (d : t ≤ 5*j+4) : i = j := by omega

theorem before_successor (t i : Nat) (h : t ≤ 5*i+6) :
    t < 5*(i+1)+2 := by omega

-- On a false window the center distance is at least 15015 m.
theorem window_margin (m dist err : Int) (hm : 0 < m)
    (hd : 15015*m ≤ dist) (he : err ≤ 7000*m) :
    15015*m < 2*(dist-err) := by omega

-- Reversing the load at a site clears its contribution before repairing it.
theorem unload (q a x d : Int) :
    (q+a-a, x-d+d) = (q,x) := by
  apply Prod.ext <;> simp

-- No assumption of linearity, homogeneity or translation symmetry.
-- u and v include the local work registers. Layers may differ at each step.
theorem prefix_cone {X : Type} (u v : Nat → Nat → X) (width : Nat)
    (initial : ∀ i, i < width → u 0 i = v 0 i)
    (locality : ∀ k i, (∀ j, j ≤ i+1 → u k j = v k j) → u (k+1) i = v (k+1) i)
    (k i : Nat) (h : k+i < width) : u k i = v k i := by
  induction k generalizing i with
  | zero => exact initial i (by omega)
  | succ k ih =>
    apply locality
    intro j hj
    exact ih j (by omega)

theorem depth {X : Type} (u v : Nat → Nat → X) (width k : Nat)
    (initial : ∀ i, i < width → u 0 i = v 0 i)
    (locality : ∀ t i, (∀ j, j ≤ i+1 → u t j = v t j) → u (t+1) i = v (t+1) i)
    (different : u k 0 ≠ v k 0) : width ≤ k := by
  by_cases h : k < width
  · exact False.elim (different (prefix_cone u v width initial locality k 0 (by omega)))
  · omega

-- With faults on the first two of the five differing sectors for word 0,
-- or the next two for word 5005, the only observed difference is on ring 29.
theorem witness :
    [5005%3,5005%5,5005%7,5005%11,5005%13,5005%17,5005%19,5005%23,5005%29] =
      ([1,0,0,0,0,7,8,14,17] : List Nat) := by decide

#print axioms isolated
#print axioms before_successor
#print axioms window_margin
#print axioms unload
#print axioms prefix_cone
#print axioms depth
#print axioms witness
end LocalChain
