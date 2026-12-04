# Branching program core and structural paths

## Verification status

- The nine original local core theorems passed the pinned Lean 4.32.1 build and named-theorem axiom audit on commit affaceb1a9dcda53f29d4827ed97858a802669bf ([run 47257496448](https://github.com/etocore/math/actions/runs/47257496448)). PR #1 was merged after successful CI.
- StructuralPaths.lean and SingleCut.lean passed all 29 named axiom audits in [run 47259476573](https://github.com/etocore/math/actions/runs/47259476573), and PR #2 was merged. They model arbitrary finite signed walks including free arcs, input consistency, soundness/completeness, and quotas on **all** structural accepting walks. In acyclic programs such walks are paths.
- The order-free anchor lemma allows a positive exception budget. The initial state-count lower bound in SingleCut.lean handles zero exceptions and assumes a uniform rectangle-capacity bound for the chosen predicate. It is not yet an unconditional exponential lower bound. The graph-specific rank estimate remains to be formalized.
- PositiveException.lean adds the candidate positive-budget state count: accepted input count is at most state count times the uniform rectangle capacity times the two signed codebook volumes, each bounded by sum_i choose(m,i) * 2^i for i <= h. Pending kernel replay; this is not yet a graph-specific exponential lower bound.

Run from this directory:

    lake exe cache get
    bash verify.sh

The gate requires compilation of all four libraries and 35 named axiom reports with only propext, Classical.choice and Quot.sound allowed. The finite Python checks are independent sanity checks, not proof checking.

Next: verify the positive-exception extension, prove the quadratic-form rectangle rank bound and acceptance density, and instantiate on explicit graph families. Keep external graph-existence results explicit. Neither the hard-core Vertex Cover nor product-survival quadratic-form bound has been fully formalized.
