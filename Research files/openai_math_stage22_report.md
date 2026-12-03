# Stage 22: recovering structure and an exact route beyond symmetry

Date: 18 November 2026. OpenAI/math revision used: `4eaee87548250b2682affda7d05d947c05554bae`.

This continuation repaired the concrete encoding failure from stage 21 and implemented a second exact counting method that does not require permutation symmetry. Both improvements apply to identifiable structural classes. Neither establishes a general polynomial-time SAT algorithm, P=NP, or a Bitcoin mining advantage.

This is an incremental report. The previous [complete catalogue review](https://chatgpt.com/library?file_id=libfile_9d36085907288191876a15501c9ece3a&account_id=personal) distinguishes all-file inventory and lexical scans from mathematical proof review. This pass does not turn those scans into a line-by-line review or a rebuild of the repository's 163,097 Lean modules. The new source-level work focuses on the actual requirement-compression lemma in family 175, alongside the implementation gap exposed by the earlier spin-chain symmetry connection.

## 1. The encoding failure is repaired on the tested family

The previous counter used variable-permutation symmetries of the supplied CNF. A deliberately symmetric 128-variable example needed 16,384 orbit states. Replacing its two long clauses by unique-extension OR chains produced 254 variables. The detector then estimated **3·2²⁵²** states and declined enumeration, even though the encoded formula still had exactly one satisfying assignment.

The new preprocessor receives only the CNF and its declared variable count. It is not given the original variables, an auxiliary-variable list, gate provenance, or an encoding map. It discovers local clause triples expressing a Boolean definition, removes their output variables through complete Davis–Putnam resolution, and checks the resulting transformation certificate separately.

For the signed OR gate q = a ∨ b, the necessary clauses are

\[
(\neg a\lor q),\quad(\neg b\lor q),\quad(a\lor b\lor\neg q).
\]

All three must occur in the current normalized formula, and the three underlying variables must be distinct. A unit clause can also certify a unique value. No pure-literal rule is used for counting: removing a variable merely because it can be satisfied would generally change the number of solutions.

The counting invariant is a **bijection on models**. For any assignment to the retained variables, an eliminated gate output has exactly one possible value. Full resolution computes the existential projection; the uniqueness certificate then makes that projection count preserving. Arbitrary other constraints involving the gate output are included in the resolution, rather than discarded with the gate clauses. The implementation keeps declared but unused variables active, retaining their factors of two.

| Original variables | Encoded variables | Auxiliaries recovered | Restored orbit states, complete family | Restored orbit states, one implication removed |
|---:|---:|---:|---:|---:|
| 8 | 14 | 6 | 25, count 0 | 64, count 1 |
| 32 | 62 | 30 | 289, count 0 | 1,024, count 1 |
| 128 | 254 | 126 | 4,225, count 0 | 16,384, count 1 |

For all six cases, the residual clause set exactly equals the original source CNF. Unit elimination was disabled in these structural tests: the OR definitions themselves were recovered. Variable renaming and shuffling clause/literal order did not prevent recovery in the tested cases.

The complete family contains all implications Aᵢ → Bⱼ, requires at least one true A variable, and at least one false B variable. It is unsatisfiable. Removing just A₁ → B₁ leaves exactly one solution. These transparent independent answers make useful controls; they do not make the formulas hard benchmarks.

### What remains limited

Recovery recognizes explicit OR triples and units. It does not recover every implicit definition or every equivalent encoding. A proposed resolution step is declined intact if it exceeds a configured bound; the code never silently drops required resolvents. Default limits are 4,096 resolution pairs per step, width 256 for a new non-tautological resolvent, at most 64 net added clauses, and at most 1,024 net added literal occurrences.

There are at most n successful elimination steps. With these fixed additive limits, intermediate clause and literal totals are bounded by m₀ + 64n and L₀ + 1,024n respectively. Discovery, planning, and replay therefore use polynomial work in n and the explicit input length. **This bound is for preprocessing, not the final SAT/counting computation.** The remaining orbit table still has ∏ᵢ(sᵢ+1) states and can be exponential.

There is also a smaller, observed detector limitation. Random sign flips preserve the recovered formula's meaning under the corresponding change of coordinates, but the current unsigned permutation detector splits blocks by polarity. The three 128-original-variable controls then have 4,176,000–4,426,800 states, above the configured one-million-state budget. These runs return no count. This is a resource-limit result, not an exponential lower bound or evidence that the formulas are hard.

The method is an implementation of established ideas. Eén and Biere's [SAT 2005 paper](https://fmv.jku.at/papers/EenBiere-SAT05.pdf) combines bounded elimination and gate extraction. Lagniez, Lonca and Marquis's [IJCAI 2016 paper](https://ijcai.org/proceedings/2016/112) specifically exploits definability while preserving model counts. No novelty claim is made for recovering gates or applying this invariant.

## 2. A positive route without permutation symmetry

We read family 175's [requirement-compression lemma and its proof](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Graph-Decompositions-at-the-Integral-Expectation-Threshold-October-5-2026/build/main.tex). It selects at most ⌈2r⁻ˢ⌉ requirements and guarantees detection probability at least one half **after a random extension**. It does not preserve the exact answer for each original assignment.

A minimal distinction is R = {{a},{b}}, Q = {{a}}, S = {b}, with r = 1/2. The set S contains a requirement from R and none from Q. After a random extension, it contains a requirement from Q with probability one half. Thus the lemma can hold while pointwise replacement fails. Exact probability tests covered 140 small requirement families and 4,338 qualifying subsets.

The exact adaptation instead retains a structural condition on the entire constraint family. A clause's **support** is the set of variables it mentions, ignoring signs. Supports are laminar when each pair is disjoint or one contains the other. Their inclusion tree gives an exact counting recurrence:

1. Multiply the counts of the maximal proper child supports and the factor for variables outside those children.
2. Each distinct clause on the current whole support forbids one full assignment on that support.
3. Subtract that assignment only if it satisfies all constraints on proper descendant supports; otherwise it was already excluded.

Distinct normalized clauses with the same support forbid distinct assignments, so this subtraction does not double count. Disjoint children can be multiplied because they use disjoint variables. Variables outside every root support contribute another power of two.

Assigning variables deletes satisfied clauses and removes fixed variables from other supports. Removing the same set of variables preserves disjointness and containment. The class is consequently closed under every restriction, which is a useful exact invariant for recursive computation.

For a laminar base plus q arbitrary additional clauses, inclusion–exclusion gives an exact extension. Violating a selected clause fixes all of its literals to false. A subset of additional clauses therefore gives either contradictory fixed values or a restriction query to the laminar counter. There are at most 2^q subsets. Runtime is polynomial in n plus the explicit CNF size, multiplied by 2^q; intermediate count arithmetic has polynomial bit length in n + q. This is polynomial when q = O(log(n + L)), but no small-q guarantee is known for arbitrary inputs. The caller supplies the split, and the implementation checks the proposed base's structure.

### Concrete results beyond symmetry

- A 128-variable formula with 128 distinct full-support forbidden assignments has count **2¹²⁸ − 128** using one support node. Its forbidden-set coordinate frequencies are all distinct. Therefore every ordinary variable-permutation automorphism fixes every variable: this example has no nontrivial symmetry of the kind used by the earlier counter.
- A connected 128-variable hierarchy with 224 clauses is counted using **33 support nodes**, giving **13³² − 128**. The independent calculation multiplies 32 four-variable block counts and subtracts the 128 permitted root patterns that the root clauses exclude.
- Adding four genuinely crossing clauses uses 16 inclusion–exclusion subsets, only nine distinct restriction queries, and six inconsistent subsets. The answer agrees with a separate enumeration of the four boundary bits and direct block products.

These are deliberately structured examples, not performance records. Laminar support is also a special case of the broader β-acyclic class: the edges incident to any vertex form a containment chain, and deletion preserves that property. Polynomial model counting for β-acyclic CNFs was already proved by Brault-Baron, Capelli and Mengel in [STACS 2015](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2015.143). The new work here is a tested addition to our prototype and a precise transfer analysis, not a newly discovered tractable class.

## 3. Verification and practical comparison

| Check | Completed | Scope |
|---|---:|---|
| Recovery implementation suite | 10,021 controls | Includes 9,996 small inputs with exhaustive per-assignment extension checks, six structured cases, 18 renaming/polarity cases, one bound-decline control |
| Independent recovery review | 4,516 checks | 4,509 semantic inputs plus seven corrupted-certificate rejections |
| Laminar implementation suite | 264 base counts, 792 restrictions, 264 added-clause counts, five edge cases | Compared with brute force; large examples checked separately by independent formulas |
| Independent laminar review | 7,709 checks | Includes 928 correct structural rejections; not all cases are accepted counts |
| Independent Lean development | 11 theorems compiled | Gate uniqueness, projection/lift inverse maps, existential elimination and resolution semantics |

The suites overlap in subject matter; their totals are not a count of distinct formulas or evidence of worst-case efficiency. The independent review found and prompted a fix to certificate metadata validation. Its seven corruption controls now reject altered metadata, dense formulas, and signed gate witnesses.

`experiments/FunctionalElimination.lean` compiles with Lean 4.19.0 and `Std`. Ten printed theorem dependency lists are axiom-free. The general Davis–Putnam semantics lemma uses only the standard logical axioms `propext`, `Classical.choice`, and `Quot.sound`. None uses `sorryAx`, a custom axiom, or native decision. The inverse maps establish a model bijection; we did not formalize the entire Python implementations, their runtime, or upstream repository proofs. The upstream repository uses a different Lean version.

CaDiCaL 2.1.3 decided the four 128-variable/254-variable SAT and UNSAT controls in approximately **1.6–3.2 milliseconds each** on this machine. The SAT witnesses were checked against the submitted CNFs. This is a decision baseline, not a comparison against an exact model counter. It shows why the reduction in our prototype's enumerated states must not be advertised as a practical SAT-solving advantage.

## 4. Direct check on our existing SHA-256d encoding

To check whether the new laminar method immediately helps the mining direction, we regenerated the existing full-round SHA-256d CNF for synthetic header seed 15, all 32 nonce bits variable, and an experimental target requiring four leading zero bits in Bitcoin's numeric digest order. This is a synthetic test target, not current Bitcoin difficulty or a live block template.

The normalized CNF has **196,678 variables, 717,242 clauses, and 2,013,042 literal occurrences**. We certified **69,340 clause-disjoint crossing pairs**: each pair consists of actual clauses whose supports intersect without either containing the other, and no clause belongs to two certified pairs.

Any laminar subset of these original clauses must omit at least one clause from every pair. Consequently, every partition of this **fixed raw clause set** into a laminar base plus q additional clauses satisfies

\[
q\ge 69{,}340.
\]

The current inclusion–exclusion implementation enumerates all 2^q subsets, so it cannot use a small-q bound on this raw encoding. This is a restriction on one method and one representation, **not a lower bound on SHA inversion, SAT, other representations, or preprocessing**. Removing certified functional definitions can change the clause set and invalidate this particular bound; indeed, the first part of this report demonstrates exactly why encoding-sensitive conclusions need that qualification.

Sixteen sample circuit evaluations were checked against the complete 256-bit `hashlib` SHA-256d digest and every CNF clause, including one explicitly selected accepted nonce (35). These checks validate sampled computations, not all 2³² nonce assignments. The detailed fixture, sample outcomes, crossing-pair certificate, and replay procedure are under `sha_structure/`. No hashes were submitted to a mining pool or Bitcoin network.

## 5. What this gives the project

We now have two distinct, testable ways an exact representation can remain small: certified exchangeability after removing explicit definitions, and a hierarchy of nested/disjoint constraint supports. The second can succeed when the first has only singleton symmetry blocks.

The unresolved task is to get useful structural bounds on the instances we actually care about. Merely expressing an arbitrary formula with auxiliary gates does not guarantee that eliminating those gates stays cheap, that the residual orbit count is small, or that only a few clauses cross a laminar hierarchy. No result reviewed here supplies those guarantees for unrestricted SAT.

The next productive comparisons are broader β-acyclic counting, signed symmetry detection, and structure recovery on existing circuit encodings, with a certificate and explicit cost for each successful transformation. Any claimed general breakthrough must supply the missing bounds, not just a compressed encoding or an existence theorem.

## Reproduce

From the extracted `math_stage22` directory:

```sh
python experiments/definition_recovery.py
python alternative/test_laminar.py
python review/independent_checks.py
python review/independent_laminar_checks.py
python sha_structure/check_sha_crossings.py
lean experiments/FunctionalElimination.lean
CADICAL=/path/to/cadical python experiments/sat_baseline.py
```

The counting implementations and tests use Python's standard library. Lean and CaDiCaL are external executables, not bundled. The archive includes source code, results, independent review notes, the Lean compiler log, and source provenance. The reused stage-21 `orbit_cnf.py` is unchanged. Each script writes its results inside the extracted package. No production mining or live-network work was performed.
