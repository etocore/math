# Stage 23: alternatives beyond the previous structure tests

18 November 2026. This continues the stage-22 experiments associated with the OpenAI/math review at revision `4eaee87548250b2682affda7d05d947c05554bae`. It tests consequences of that review and established SAT/circuit techniques. It does not claim a new full-repository proof review, a new general SAT algorithm, or faster Bitcoin mining.

The most concrete additional result is an equivalent SHA circuit with **43.16% fewer AND gates** and smaller cached affine expressions. Its XOR count, ordinary CNF size and idealized gate depth increase. This is a measured tradeoff between two exact representations, not a demonstrated hashing-speed improvement. Unless explicitly labelled rewritten, the SHA measurements below refer to the original stage-22 circuit.

## Exact XOR representation works on the full circuit

We tested the existing full-round SHA-256d circuit with synthetic header seed 15, all 32 nonce bits variable, and the experimental threshold `(1 << 252) - 1`. The first SHA compression is a fixed midstate and both remaining compressions retain all 64 rounds and carries. This is a synthetic fixture, not current Bitcoin difficulty.

The circuit has 127,305 XOR outputs. Each can be replaced exactly by an affine Boolean expression in the 32 input bits and the formal outputs of the AND gates. A naive representation that retains all sparse expressions exceeds its two-million-term budget. A representation using integer bitsets and deleting an expression after its last use completes the same substitution:

| Quantity | Measured value |
|---|---:|
| XOR outputs substituted | 127,305 |
| Sum of nonzero coefficient occurrences over all XOR expressions | 1,392,454,162 |
| Largest individual XOR expression | 34,750 terms |
| Maximum simultaneously cached XOR expressions | 1,897 |
| Peak measured storage of cached integer/tuple values | 9,926,496 bytes |

The memory measurement excludes the circuit, dictionaries, reference counters, interpreter and other process storage. It is not a peak-RSS figure. The expansion count measures repeated coefficients across expressions, not distinct variables or an exponential lower bound. The improvement is a working representation of the linear portion; it is not a solver for the complete hash constraints.

All 69,340 AND equations in this particular circuit remain genuinely quadratic after the XOR substitution, before restricting the target. That means each still contains some quadratic term in the selected formal coordinates. It does **not** show that those equations are mutually independent, irreducible under further reasoning, or minimal over all equivalent circuits.

The XOR rows have distinct fresh output pivots. Adding the constant and target units gives affine rank 127,307 and an affine relaxation dimension of 69,371. The full deterministic circuit still has only 32 input bits: the larger dimension results from temporarily leaving the AND outputs unconstrained.

An explicit false positive demonstrates the missing condition. For nonce zero, we choose formal AND-output values so that every XOR equation, the constant, and the acceptance unit are satisfied. That assignment violates 9,274 AND equations, and the real `hashlib` digest fails the target. An affine solution therefore cannot be treated as a valid nonce without enforcing the nonlinear equations.

The implementation passed 700 small linear-system comparisons and 160 mixed-circuit comparisons against exhaustive evaluation, an affine 128-variable positive control, and a zero-byte budget-refusal control. Independent review tested 300 additional mixed circuits, including 5,285 affine-form evaluations and 733 explicit product-degree checks. That review caught a utility issue: after an inconsistent row, the Gaussian helper originally returned the rank of only the processed prefix. It now continues to compute the complete coefficient rank, with a regression test. The SHA rank was unaffected because that subsystem is consistent.

This approach has established precedent. [Soos and Bryant's proof-generation paper](https://www.cs.cmu.edu/~bryant/pubdir/pos22.pdf) describes combining Gaussian elimination for parity constraints with CDCL reasoning for the remaining constraints, and generating independently checkable proofs. [CryptoMiniSat](https://github.com/msoos/cryptominisat) is a concrete implementation to compare against. We have not run a new CryptoMiniSat performance benchmark here.

## Signed symmetry repairs the polarity limitation

Stage 22's detector recognized ordinary exchanges of variables. Flipping some coordinate conventions split previously useful symmetry blocks. The new detector checks exchanges that can map xᵢ to ¬xⱼ and xⱼ to ¬xᵢ.

Within each block it fixes a coherent orientation for every variable. The certified signed star exchanges become ordinary permutations after changing to those coordinates. Consequently the old binomial multiplicities still give exact counts. An independent validator checks the original renamed clause set and the conjugated ordinary exchanges; orientation is not inferred solely from matching occurrence statistics.

Two 128-original-variable SAT controls, each first encoded with 126 auxiliary OR variables and then renamed/sign-flipped, went from 4,258,800 and 4,234,464 unsigned states to **16,384 signed states**, returning count one. Their UNSAT counterparts went from over one million states to **4,225**, returning zero. The definition-recovery step still has no origin labels for the auxiliary variables.

The author suite passed 4,339 controls. A separate 712-control suite checked counts, witnesses, the full small-instance signed-weight classes and their multiplicities, budget refusal, and corrupted certificates. These remain easy structured controls, not hard SAT benchmarks. No complete automorphism search, general polynomial state bound, or signed-symmetry scan of the full SHA encoding was performed. Signed literal symmetry is established SAT methodology; see [Aloul, Sakallah and Markov](https://ijcai.org/proceedings/2003/40).

## Broader acyclicity was tested, including after rewriting

The previous laminar-support condition is stronger than β-acyclicity. For example, supports {1,2} and {2,3} cross, but have a β-elimination order. The supports of an isolated AND-gate CNF also pass. Thus the old crossing-pair obstruction did not settle this broader route.

The new recognizer removes a variable only when its incident supports form a containment chain. Every accepted order is independently replayed. If it stops, it records two incomparable incident supports for **each remaining variable**. This certifies the lack of a next elimination step, using the characterization in [Brault-Baron, Capelli and Mengel, STACS 2015](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2015.143). We implemented recognition, not that paper's weighted counting algorithm.

| SHA representation tested | Distinct supports | Used variables left in the non-acyclic core |
|---|---:|---:|
| Original normalized CNF | 335,327 | 196,677 |
| Native AND/XOR gate scopes plus units | 196,647 | 196,676 |
| CNF after the bounded decision preprocessor | 190,549 | 81,778 |

All three fail the β-acyclicity test, with complete replayed obstruction certificates. The first removes only the constant; the second removes the constant and final acceptance variable. In the preprocessed CNF, all 114,900 now-unused declared variables disappear, but **no used variable** can be removed by the nest-point rule.

Recognition passed all 32,768 hypergraphs on four vertices, 1,000 random hypergraphs, four named controls, and two corrupted-certificate controls. These results concern the exact representations tested. They do not exclude further logical simplification, a different encoding, or a different SAT/hash algorithm.

## Decision-only preprocessing changes the circuit substantially

For P=NP, a deterministic polynomial-time SAT decision algorithm would suffice. Preserving exact counts is a stronger requirement than preserving whether any solution exists. We therefore tested standard decision-only preprocessing, rather than restricting every transformation to a model bijection.

CaDiCaL 2.1.3 ran one initial preprocessing round, with zero allowed conflicts, a ten-second internal time cap, and initial lucky-phase/random-walk solving disabled. It returned **UNKNOWN**, with the following residual formula:

| Metric | Before | After |
|---|---:|---:|
| Variables actually used by clauses | 196,678 | 81,778 |
| Clauses | 717,242 | 555,312 |
| Literal occurrences | 2,013,042 | 2,041,374 |
| Maximum clause width | 3 | 7 |

The run took about 5.7 seconds in the external solver on this machine. Used variables fell by about 58%, while the total literal count increased. A smaller variable count alone is not a runtime guarantee. The residual remains outside the tested acyclic class.

The archive retains input/output CNFs, the solver log, reconstruction stack and hashes. This is an external-solver baseline. We did not independently proof-check its preprocessing equivalence or claim model-count preservation. The structural certificate establishes the property of the actual output file regardless of that separate semantic boundary.

## An equivalent circuit with fewer nonlinear gates

The XOR analysis identifies a concrete target: equivalent rewrites of the AND/carry relations. One local identity is

\[
\operatorname{maj}(a,b,c)
=c\oplus\big((a\oplus c)\land(b\oplus c)\big).
\]

It computes a three-input majority with one AND, whereas the previous carry implementation used two. Sharing `a XOR c` with the sum bit gives an equivalent full-adder step. Four local Boolean identities are proved in `nonlinear/CarryIdentity.lean`, compiled with Lean 4.19.0 and `Std`; all printed dependency lists are axiom-free. This verifies the local identities, not the complete Python encoder, hardware timing, or P=NP.

We applied this identity both to ripple-adder carries and to the SHA majority operation, retaining modular addition and all compression rounds. The comparison uses the same target-pruned adapter, input header, 32 nonce bits and four-bit target in both realizations:

| Metric | Original circuit | One-AND majority circuit |
|---|---:|---:|
| AND gates | 69,340 | 39,411 |
| XOR gates | 127,305 | 159,739 |
| Total gates | 196,645 | 199,150 |
| Ordinary CNF clauses | 717,242 | 757,191 |
| Maximum depth if every gate costs one | 7,155 | 10,170 |
| Maximum depth counting only AND gates | 3,006 | 3,006 |
| Peak cached affine-form value bytes | 9,926,496 | 5,700,652 |

The AND reduction is **29,929 gates, or 43.16%**. The larger XOR count means the total gate count increases by 2,505 and the ordinary Tseitin CNF gains 39,949 clauses. Gate depth is an idealized dependency metric, not measured ASIC delay. The AND-only depth does not improve. The memory figure again excludes the rest of the process.

Each realization passed 1,364 exhaustive small-value addition pairs through a 32-bit adder, 2,000 random 32-bit pairs and four edge pairs. Both full-round hash circuits matched all 256 `hashlib` digest bits on 32 nonce cases, including nonce 35 as a positive target control. The code checks that every gate has a fresh output, depends only on already-defined values, and emits exactly its defining CNF clauses. Each local gate has a unique output, so this topological encoding gives a unique auxiliary extension per input. These checks and local Lean identities are not a complete Lean formalization of the Python SHA implementation.

The rewritten circuit's XOR substitution also completed: 159,739 XOR expressions, maximum expression size 20,019 terms, and 5,700,652 measured cached-value bytes. Its 39,411 AND equations remain quadratic in the formal affine coordinates before target restriction. The affine relaxation dimension falls to 39,442; this is still a relaxation, while the genuine input space remains 32 bits.

The exact experiments and full-output-cone counts, before target pruning, are retained separately in `nonlinear/`. No claim is made that the new AND count is a minimum. The identity is established Boolean algebra. More generally, [mockturtle's XOR/AND optimization documentation](https://mockturtle.readthedocs.io/en/latest/algorithms/xag_optimization.html) provides concrete implementations for exploiting linear cancellation and unreachable input combinations, and for resynthesizing XOR networks. These are useful baselines; no new mockturtle run or novelty claim is included here.

Any benefit needs separate measurements of AND count, XOR count, dependency depth, solver work and hardware/CPU runtime. Reducing one metric is not evidence of a mining speedup. The central unresolved issue remains satisfying the nonlinear constraints efficiently, with a proof of correctness and a real cost bound.

## Reproduce and interpret

Run ordinary Python, without `-O`, because certificate checks use assertions. From the extracted `math_stage23` folder:

```sh
python signed/test_signed.py
python signed/independent_check.py
python xor/affine_check.py
python review/check_xor_stream.py
python beta/test_beta.py
python beta/check_sha_beta.py
CADICAL=/path/to/cadical python decision/preprocess.py
python beta/check_dimacs_beta.py decision/simplified.cnf --name preprocessed
lean nonlinear/CarryIdentity.lean
python nonlinear/check_nonlinear.py
python nonlinear/check_xor_after_refactor.py
```

The Python experiments use the standard library. CaDiCaL and Lean are external executables, not bundled. Support copies are prior project code from stages 20–22, with hashes retained; they are not additional OpenAI/math files. Test counts overlap and do not count distinct hard instances. Full hashes use a synthetic fixture. No work was submitted to a mining network.
