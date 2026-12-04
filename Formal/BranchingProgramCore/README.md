# Branching program core and structural paths

## Verification status

- The nine original local core theorems passed the pinned Lean 4.32.1 build and named-theorem axiom audit on commit affaceb1a9dcda53f29d4827ed97858a802669bf ([run 47257496448](https://github.com/etocore/math/actions/runs/47257496448)). PR #1 was merged after successful CI.
- StructuralPaths.lean and SingleCut.lean are the next candidate modules, pending a successful kernel replay. They model arbitrary finite signed walks including free arcs, input consistency, soundness/completeness, and quotas on **all** structural accepting walks. In acyclic programs such walks are paths.
- The order-free anchor lemma allows a positive exception budget. The initial state-count lower bound in SingleCut.lean handles zero exceptions and assumes a uniform rectangle-capacity bound for the chosen predicate. It is not yet an unconditional exponential lower bound. The positive-budget mask-count argument and graph-specific rank estimate remain to be formalized.

Run from this directory:

    lake exe cache get
    bash verify.sh

The gate requires compilation of all three libraries and 29 named axiom reports with only propext, Classical.choice and Quot.sound allowed. The finite Python checks are independent sanity checks, not proof checking.

Next: extend the finite state count to positive exceptions, prove the quadratic-form rectangle rank bound and acceptance density, and instantiate on explicit graph families. Keep external graph-existence results explicit. Neither the hard-core Vertex Cover nor product-survival quadratic-form bound has been fully formalized.
