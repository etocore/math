# OpenAI/math: unfiltered review and transfer experiments

Repository revision: `4eaee87548250b2682affda7d05d947c05554bae`.

This pass deliberately included every catalogue family and every tracked file type. It found a useful connection in the spin-chain computations: exact reduction by symmetry, with multiplicity weights. A new CNF implementation checks a concrete symmetry certificate before merging assignments. It works on connected symmetric examples, and fails to retain a small state space after one tested equivalent 3-CNF encoding. No general polynomial-time SAT algorithm, P=NP proof, or BTC mining improvement has been established.

The review is not a claim that every proof has been understood or verified. Full source-level proof review and a fresh build of the upstream Lean library remain incomplete. The repository itself describes the collection as research data at differing verification stages.

## Coverage with exact meanings

| Material | Completed in this pass | What this does not establish |
|---|---|---|
| 174,524 tracked files; 2,508,734,666 bytes | Full checkout; every file read and SHA-256 hashed; none missing | Semantic understanding of every file |
| 373 catalogue families | Every family summary read in catalogue order | Every constituent proof checked |
| 721 catalogue manuscripts | Every complete catalogue abstract read, without topical filtering | Every manuscript read in full |
| 789 PDFs, 37,063 pages | Text extracted successfully from all; 136,016,471 characters | Full visual or mathematical review of all pages |
| 30 additional manuscript/notice PDFs outside the catalogue | Openings/abstracts and directory notices inspected | Their complete proofs reviewed |
| Other PDFs outside the catalogue | 27 figure PDFs, 10 reasoning summaries, one overview identified; reasoning-summary openings sampled | Complete reasoning-summary or figure review |
| 163,097 Lean files | Whole bodies scanned lexically; imports and 3,731,232 declaration occurrences indexed | Lean elaboration, type checking, or complete axiom-closure analysis |
| 8,035 TeX files | 23,946 theorem-like environment blocks extracted | Complete parsing of custom TeX macros, or proof validation |
| 152 other program/header/script files | All indexed; per-file interface/opening summaries reviewed; selected spin-chain routines read in full and tested | Execution or line-by-line review of all programs |
| Three PNG figures | All visually inspected | Independent validation of the analytic arguments depicted |
| 418 Comparator configurations | All parsed; every named solution module exists in the checkout | Fresh Comparator verification |

All counts concern tracked files at the pinned revision. Names and declaration counts are lexical, not necessarily distinct fully qualified mathematical objects. The import graph includes external dependencies that are not tracked in this repository. The word `all` in three newer Lean import statements was removed as syntax rather than treated as a module.

The 68 PDFs outside the 721-entry catalogue were retained in the inventory. Three are withdrawal notices, concerning the stabilization-trace sign error and its dependent K3 claims. These are not used as established mathematical premises.

The lexical scan found 548 `sorry` tokens, all in Comparator challenge specifications, and one `unsafe` token in `lakefile.lean`. It found none of the scanned `sorry`, `admit`, `axiom`, or `native_decide` markers in the OAI solution bodies. Comparator challenge placeholders are intentional specifications. This lexical result does **not** certify the solution modules or their complete imported axiom dependencies. The 418 configurations list 545 theorem-name entries and one definition-name entry.

## A working connection from mathematical physics

Family 268, *The periodic spin-one Haldane gap*, contains concrete code that groups spin words using rotations, reflection, and spin reversal, and restores the contribution of each group with a multiplicity. A second implementation packs several exact integer computations into larger integers.

Selected source files were read directly, rather than selected by SAT terminology:

- [Symmetry representatives and thermal computation](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/verification/computations/source1/thermal-definitions.py).
- [Independent symmetry checks](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/verification/computations/source1/check_symmetry.py).
- [Packed integer implementation](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/verification/computations/source2/thermal.py).
- [Independent packed arithmetic checks](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/verification/computations/source2/packed_lanes_independent_check.py).

Fresh runs passed 108 sparse-matrix and symmetry checks. The packed-arithmetic checker passed 71,668 floor-identity cases and matched every recorded scalar coordinate and total for the three four-site twists. These are small verifier runs, not a reproduction of the full Haldane theorem or its production tables.

This suggests an exact SAT representation based on equivalence under a certified group action. For a formula invariant under all permutations within variable blocks of sizes n₁,…,n_q, a state needs only the numbers k₁,…,k_q of true variables in the blocks. The state count is

\[
N_{\mathrm{states}}=\prod_{i=1}^q(n_i+1).
\]

For each state, evaluate the formula on one representative. If that representative satisfies it, add the multiplicity

\[
\prod_{i=1}^q {n_i\choose k_i}.
\]

The new `experiments/orbit_cnf.py` implements this for explicitly supplied CNFs. It checks that selected variable transpositions preserve the normalized clause set. Within each reported block, the accepted transpositions form a star and generate the full symmetric group; invariance under their products follows. This proves that every assignment in a reported orbit has the representative's truth value. Distinct weight tuples partition all assignments, giving the counting formula.

Normalization only removes repeated literals, duplicate clauses, and tautological clauses. It preserves the satisfying assignments over the declared variables. An empty clause is retained. The compiler records the actual transpositions so that a separate check can verify the whole renamed formula.

When q is fixed, the count of orbit states is polynomial in n. In the worst case there are n singleton blocks and 2ⁿ states. Certification uses polynomial work in the explicit input size; enumeration remains conditional on the resulting number of states. The program returns a state-limit result rather than a SAT answer when enumeration would exceed its configured limit.

For predicates known to be invariant on these blocks, conjunction, disjunction, and negation preserve that invariant. Assigning one variable shrinks its block and offsets its count; permutations of the remaining variables still fix the restricted predicate. This gives the kind of closure under restriction that our earlier exact-summary approach needs, on this restricted class.

## Results and the encoding failure

The dense connected test family has two sets A and B of s Boolean variables. It contains every implication Aᵢ → Bⱼ, requires some A variable to be true, and requires some B variable to be false. The complete family is unsatisfiable. Deleting the implication A₁ → B₁ leaves exactly one satisfying assignment: A₁ true, all other A variables false, B₁ false, all other B variables true. These elementary independent answers make the instances useful controls. They are deliberately structured examples, not hard benchmark instances.

| Variables | Formula | Detected block sizes | States evaluated | Exact count |
|---:|---|---|---:|---:|
| 8 | Complete implication family | 4, 4 | 25 | 0 |
| 8 | One implication removed | 1, 3, 1, 3 | 64 | 1 |
| 32 | Complete implication family | 16, 16 | 289 | 0 |
| 32 | One implication removed | 1, 15, 1, 15 | 1,024 | 1 |
| 128 | Complete implication family | 64, 64 | 4,225 | 0 |
| 128 | One implication removed | 1, 63, 1, 63 | 16,384 | 1 |

There were also 160 arbitrary small-CNF comparisons with exhaustive enumeration, including empty clauses and tautologies; 29 were satisfiable and 131 unsatisfiable. A separate 240-case orbit-table suite checked 49,104 assignments, 147,312 Boolean-operation comparisons, and 480 cofactor counts. A 256-variable symmetric cardinality example was counted using 16,641 orbit states and checked against an independent binomial identity. None of these numbers measures an advantage over an established SAT solver.

The important failure appeared when the long clauses in the one-deletion family were replaced by definitional OR gates, yielding 3-CNF. Each original satisfying assignment has a unique extension to the new variables, so the exact count is unchanged. However, the chain encoding hides the symmetry from this particular transposition detector:

- The eight-original-variable example becomes 14 variables and 12,288 states; the count still checks as one.
- The 128-original-variable example becomes 254 variables in 253 detected blocks. The compiler estimates 3·2²⁵² states and declines enumeration.

This is a limitation of the implemented representation/detector, not a proof that the equivalent formula is hard or that its original symmetry cannot be recovered. Recovering definitional structure before symmetry detection is a concrete improvement to investigate. It does not, by itself, supply symmetry for arbitrary formulas.

The spin-chain source also illustrates why merely finding symmetry is insufficient. Rotations, reflection and spin reversal act through a group of at most 4n elements on 3ⁿ spin words, leaving at least 3ⁿ/(4n) orbits. The source itself enumerates the full word basis. Packed arithmetic reduces overhead but operates on integers whose bit lengths must be charged; it does not make an arbitrary exponential number of lanes a constant-cost computation.

The connection is an adaptation of known ideas, with no novelty claim. See Crawford, Ginsberg, Luks and Roy, [*Symmetry-Breaking Predicates for Search Problems*](https://www.cs.uoregon.edu/frames/reports.php?report=TR-1996-012), and Van den Broeck, [*First-Order Model Counting in a Nutshell*](https://ijcai.org/proceedings/2016/607). The latter also treats counting by exchangeability and shows why connected constraints can still admit efficient counts. A targeted novelty comparison would be needed before claiming any new algorithmic contribution.

## Other transfers investigated

| Source family | Mechanism considered | Specific result of the transfer check |
|---|---|---|
| 149, chemical reaction networks | Compact trapping regions and permanence | A reversible two-species system can have half-life proportional to 2ᵇ when its rates have O(b)-bit descriptions. Permanence alone supplies no uniform polynomial transient bound. |
| 175, graph decomposition | Split a difficult object into boundedly many pieces | The manuscript permits independent embeddings that disagree on shared vertices. All 504 labelled parity-cycle tests had locally feasible pieces, but 252 were globally unsatisfiable. Parity checks repair this affine special case; unrestricted local projections do not. |
| 207, group-ring idempotents | Use algebraic rigidity to compress Boolean states | The idempotent structure gives an obstruction to a generic faithful compression, detailed below. |
| 208, tensor-category fiber functors | Exact faithful representation and finite graph descent | Read the introduction and descent argument. The terminal category level depends on the input category; the descent graph is sized by its number of simple objects. No polynomial relation to a succinct SAT input is supplied. |
| 245, normalization | Turn existence of normal forms into termination of every reduction | The simply typed doubling term has a linear description and an exponentially large expanded normal form. Shared representations may avoid that expansion, but termination alone does not bound their computation. |
| 256, group equations | Convert equations to a nonsingular system and solve | Solutions are allowed in an overgroup. The equation x²=g has no solution for a generator of C₂, but has one after embedding C₂ in C₄. The witness domain must be preserved for a SAT reduction. |
| 268, spin chains | Exact symmetry and packed arithmetic | Working CNF transfer with explicit hypotheses and the 3-CNF encoding failure described above. |

Additional directions remain open in the ledger rather than being discarded for lacking complexity keywords: geometric splitting (052), bounded star height (134), symmetric powers (210), fixed-point existence (328), boundary-preserving compression (302), uniform geometric width (336), inverse boundary recovery (365), and fluid computation (376). Their abstracts were all read. They require further source-level work before a new transfer claim. In particular, a geometric existence or uniqueness statement is not automatically a computable inverse with a polynomial precision bound.

Selected formalization documents also narrow what is already formalized. Family 149's document covers the earlier boundedness/persistence result, not the full newer classwise permanence statement. Family 175's document covers expectation thresholds and discrete convexity, not every claim in the later graph-decomposition manuscript. Family 256's document covers a unimodular single-relator result, not the entire newer nonsingular-system assertion. No family document exists at this revision for 208 or 268. These observations describe the selected catalogue documentation, not a proof that no related lemma appears elsewhere.

## An algebraic constraint on our earlier approach

Let K be any field and let Bₙ be the algebra of all K-valued functions on {0,1}ⁿ, with pointwise multiplication. For each assignment a, its indicator δₐ is a nonzero idempotent. Distinct indicators multiply to zero.

Suppose an injective representation of this algebra into d×d matrices preserves multiplication and zero. Put Eₐ = image(δₐ). Each Eₐ is nonzero, Eₐ²=Eₐ, and EₐE_b=0 for a≠b. Choose a nonzero vector vₐ in the image of Eₐ. If Σₐ cₐvₐ=0, multiply by E_b to obtain c_bv_b=0. Thus all c_b vanish and the 2ⁿ vectors are linearly independent. Consequently,

\[
d\ge 2^n.
\]

This elementary argument applies to faithful matrix representations of the entire function algebra, not to arbitrary SAT algorithms, formula-specific summaries, implicit operators, or nonlinear encodings. It does not prove P≠NP. The symmetry construction avoids its premise by representing only the smaller algebra of invariant functions; its dimension is the number of orbits.

The dual-number proposal has a related check. In K[z]/(z²), an idempotent a+bz satisfies a²=a and (2a−1)b=0. Over a field this gives a∈{0,1}, b=0, including characteristic two. Thus the ring has only the two trivial idempotents. It cannot faithfully represent the full pointwise Boolean function algebra while preserving the algebra operations and zero/one. Equally, an element that is both idempotent and square-zero is zero.

This does not refute every use of nilpotents as auxiliary bookkeeping. It identifies what a valid SAT construction must explain: why discarding those terms leaves the intended decision or coefficient observable unchanged. Calling the discarded terms “noise” is not such a proof.

The matrix illustration checked 340 exact projector products for n=1,…,4. Dual-number idempotents were exhaustively checked for p=2,3,5,7,11. These tests accompany the elementary general derivations above; they are not substitutes for them.

## Lean and reproducibility

`experiments/TransferChecks.lean` compiled with Lean 4.19.0 and `Std`. Its 11 theorems cover closure of factored predicates under AND/OR/NOT, equivalence of SAT on a surjective quotient, injectivity required by a summary that represents every Boolean predicate, preservation of a nontrivial idempotent, dual numbers over F₂, and a doubling recurrence.

Every printed axiom list contains only the usual logical axioms where needed; none contains `sorryAx`, a custom axiom, or a native-decision axiom. This is an independent small formal development. The repository's own toolchain is Lean 4.34.1. We did **not** rebuild its 163,097 modules, formalize the matrix-dimension proof, or prove the Python compiler's complete implementation and runtime in Lean.

From the extracted package directory, run:

```sh
python experiments/cross_domain_tests.py
python experiments/orbit_cnf.py
python experiments/orbit_growth.py
lean experiments/TransferChecks.lean
python upstream_selected/source1/check_symmetry.py
python upstream_selected/source2/packed_lanes_independent_check.py
```

The Python environment used SymPy 1.14.0, NumPy 2.3.5 and SciPy 1.17.0. Only the upstream matrix checker needs NumPy/SciPy; `orbit_cnf.py` uses the Python standard library. Full version strings and actual outputs are retained under `results/`. Machine timings are descriptive single runs, not comparative benchmarks.

To regenerate the complete content audit from the same Git checkout:

```sh
OPENAI_MATH_REPO=/absolute/path/to/math python audit_repository.py
OPENAI_MATH_REPO=/absolute/path/to/math python extract_pdfs.py
```

The PDF command requires `pdftotext`. The main archive retains all-file hashes, the entire lexical import graph, Comparator metadata, manuscript/family ledgers, extracted TeX statements, source interfaces, experiments and logs. The large Lean declaration stream is provided separately as `openai_math_lean_declarations_stage21.jsonl.gz`. The complete PDF text cache is reproducible from the pinned repository and is not duplicated in the archive.

The most concrete next research target is a representation that recognizes useful equivalences through auxiliary definitions and remains compact under restriction and composition. The tested symmetry class provides one exact example of that behavior. Extending it to arbitrary SAT, or finding a different mechanism among the still-unreviewed proof bodies, remains unresolved.
