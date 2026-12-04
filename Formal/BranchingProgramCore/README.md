# Branching program core and structural paths

## Verification status

- The nine original local core theorems passed the pinned Lean 4.32.1 build and named-theorem axiom audit on commit affaceb1a9dcda53f29d4827ed97858a802669bf ([run 47257496448](https://github.com/etocore/math/actions/runs/47257496448)). PR #1 was merged after successful CI.
- StructuralPaths.lean and SingleCut.lean passed all 29 named axiom audits in [run 47259476573](https://github.com/etocore/math/actions/runs/47259476573), and PR #2 was merged. They model arbitrary finite signed walks including free arcs, input consistency, soundness/completeness, and quotas on **all** structural accepting walks. In acyclic programs such walks are paths.
- The order-free anchor lemma allows a positive exception budget. The initial state-count lower bound in SingleCut.lean handles zero exceptions and assumes a uniform rectangle-capacity bound for the chosen predicate. It is not yet an unconditional exponential lower bound. The graph-specific rank estimate remains to be formalized.
- PositiveException.lean adds the candidate positive-budget state count: accepted input count is at most state count times the uniform rectangle capacity times the two signed codebook volumes, each bounded by sum_i choose(m,i) * 2^i for i <= h. Passed all 35 named axiom audits in [run 47260990581](https://github.com/etocore/math/actions/runs/47260990581); PR #3 merged. This is not yet a graph-specific exponential lower bound.

Run from this directory:

    lake exe cache get
    bash verify.sh

The gate requires compilation of all four libraries and 35 named axiom reports with only propext, Classical.choice and Quot.sound allowed. The finite Python checks are independent sanity checks, not proof checking.

Next: verify the positive-exception extension, prove the quadratic-form rectangle rank bound and acceptance density, and instantiate on explicit graph families. Keep external graph-existence results explicit. Neither the hard-core Vertex Cover nor product-survival quadratic-form bound has been fully formalized.

## Mixed-rank rectangle step

QuadraticRectangle.lean adds eight candidate theorems, including the finite-dimensional bilinear rectangle estimate over ZMod 2, Boolean shore encodings, and its composition with the positive-exception state count. The mixed-rank assumption is formulated via `HasCutRepresentation`. CI must pass all 43 named theorem reports. A concrete graph quadratic-form decomposition, uniform cut-rank bound, acceptance density, and asymptotic exponent still require separate proofs. Do not claim those are verified by the conditional result.

## Concrete graph quadratic bridge

PR #4 passed all 43 audits in [run 47264027870](https://github.com/etocore/math/actions/runs/47264027870) and was merged. GraphQuadratic.lean now proposes ten additional audited theorems. It uses an edge-once coefficient matrix (the symmetric quadratic expression would vanish in characteristic two). See CENTERED_CUT_RANK.md for the stronger written degree-six rank estimate and the exact 0.1% baseline-one target. The graph spectral estimate, acceptance density and final aggregation are not yet kernel-verified. Do not equate the 53-theorem audit target with verification of the full exponential theorem.

## Acceptance density (stacked draft)

QuadraticDensity.lean proposes seven additional audited statements, including the graph acceptance density 2^n <= 8 * |A|. It uses four translates in the even-parity subspace and handles degenerate quadratic forms. This branch depends on the graph-quadratic PR and is pending all 60 named axiom audits. The graph cut-rank estimate and signed-volume aggregation remain separate obligations. No end-to-end exponential lower bound is claimed by this branch.

## Complementary rank and weighted fibers

PR #6 passed all 60 named audits in run 47274089945 and was merged. ComplementaryRank.lean now adds eight candidate declarations, bringing the combined audit target to 68. The retained and inverse-complement kernels are explicitly linearly equivalent, giving the additive rank identity over arbitrary fields. Weighted fiber summation and pivot-mask products have separate explicit premises. This does not yet connect the fixed-coordinate graph rectangle bound to those premises, formalize the binomial expression, or prove the full weighted NBP theorem. All 68 named audits must pass before this branch is merged.

## Mask-sensitive quadratic rectangles

PR #7 passed 68 named axiom audits (run 47274753155) and was merged. MaskedQuadratic.lean proposes six additional audited theorems. Zero extension and affine reconstruction give the retained mixed bilinear form. Summing signed answer fibers cancels the fixed-coordinate dimension. The exact surviving-rank sum bounds each cut-state class in the structural signed program, and the graph specialization uses the verified acceptance-density theorem. The pivot-minor estimate for that sum, uniform graph cut ranks, and final asymptotic constants remain to be established in Lean. All 74 named audits must pass before merging.

## Selected-minor weighted rank bound (stacked draft)

PivotRank.lean proposes eleven additional audited theorems: general composition-rank inequalities, coordinate embeddings, nested restrictions, selected-minor rank loss, weighted mask-rank cost, and the graph-state bound with explicit selected-minor and volume hypotheses. The target is 85 named audits. The existence of rank-sized pivot minors for concrete mixed matrices, their weighted-volume estimate, and uniform graph cut rank remain distinct formal obligations. The inverse-credit improvement is not included in this bound.

## Rank-sized minor existence (stacked draft)

RankSizedMinor.lean proposes six additional audited theorems. Selecting a coordinate basis of the image, trimming to a prescribed rank, and selecting again after transposition produces a square minor of exactly that rank. The graph-state corollary then requires uniform cut rank and weighted shore-volume estimates, not a separate selected-minor existence premise. The target is 91 named audits. The numerical graph rank and volume estimates and final exponential statement remain separate obligations.

## Exact weighted-volume and block aggregation (stacked draft)

WeightedVolume.lean proposes six additional audited theorems, including a powerset generating-function identity, an integer-scaled truncated volume bound, a small-block exact certificate, and the fully aggregated state-size inequality 2^(60t) <= 8|S| for n=21000t, h<=21t, and mixed cut rank at least 500t on every balanced cut. The latter rank hypothesis is explicit and is not yet derived from the graph spectral assumptions. The target is 97 named audits, including the pending RankSizedMinor module. This proves neither unrestricted branching-program lower bounds nor P versus NP. The block-length restriction avoids rounding; the all-n extension and graph rank theorem remain separate.

## Sparse graph cut rank (stacked draft)

GraphCutRank.lean proposes eight additional audited declarations, deriving a degree-six binary cut-rank bound from the explicit squared centered zero-edge mixing condition. The image-basis rows cover all nonzero columns; the mixing condition then yields the necessary rank on balanced cuts. The final theorem needs no rank, pivot or volume premise, only the graph degree cap and zero-edge mixing, and the specified block length and branching-program quota. The spectral-to-mixing implication and graph-family existence are separate obligations. The target is 105 named audits, including the pending WeightedVolume module. No theorem is counted as verified until the full audit passes.

## Verified baseline and spectral bridge

The 105-declaration baseline passed PR #12 (run 47425908026) and merged-main run 47426376444. SpectralMixing.lean adds nine candidate declarations deriving the exact zero-edge mixing condition from six-regularity and the squared real adjacency-action bound on every zero-sum vector. The proof uses unnormalized centered indicators, symmetry, finite Cauchy–Schwarz and positive-factor cancellation. The final candidate theorem concludes 2^(60t)<=8|S| at n=21000t, h<=21t under these spectral and program premises. A standard eigenvalue-to-operator-norm argument and a concrete infinite graph-family existence theorem are not yet kernel-verified. The audit target is 114. Do not count the additional declarations as verified before CI succeeds.

## Eigenvalue-to-norm bridge (draft)

PR #13 passed all 114 named theorem audits in run 47428849592 and was merged. EigenvalueBridge.lean adds six candidate audited declarations, including the symmetric Euclidean spectral argument, the actual graph adjacency bridge, the final block bound with an eigenvector premise, and LPS order arithmetic. The classical LPS graph existence/spectral theorem is external, not formalized by this module. The target is 120 named audits; count the new declarations only after CI succeeds.

## LPS parameters and priority audit (stacked draft)

LPSFamily.lean uses Mathlib prime-congruence and quadratic-reciprocity lemmas to select unbounded admissible primes, then composes the degree-six eigenvalue state bound with an explicit LPSFiveExistence premise. The three added candidate declarations bring the audit target to 123. The actual LPS construction and spectral theorem remain external classical results. See LPS_FAMILY_AND_PRIORITY_AUDIT.md for the written proof, direct literature comparison, and exact verification scope.
