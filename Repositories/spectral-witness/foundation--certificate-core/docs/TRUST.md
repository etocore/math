# Trust boundary

## Separate three claims

1. **Exact arithmetic:** the Python acceptance path uses integer and Fraction operations. This avoids rounding in acceptance; it does not prove the Python implementation correct.
2. **Formal algebra:** Lean proves the statements named in `Audit.lean`. The kernel checks proof terms produced by tactics. The rational quadratic check bounds all real roots, not just rational roots or the demo's values.
3. **End-to-end formal soundness:** not yet achieved. The noisy-model theorem, its executable implementation, and the connection to serialized certificate inputs remain work items.

## What remains trusted or assumed

Python parsing/runtime and handwritten code are trusted for the Python report. Proposed bases and square-root witnesses are untrusted and rechecked. Input matrices are observations supplied by the caller. State count, positive-residue representation, support, and deterministic error bounds are mathematical hypotheses. A standard deviation is not automatically a deterministic error bound.

The Lean proofs use Mathlib and the Lean kernel. The allowed theorem axioms are the standard `propext`, `Classical.choice`, and `Quot.sound`. CI audits the named public declarations and fails on unexpected axioms; this is not an independent audit of every upstream package. An external kernel recheck can be added later.

A syntactically accepted certificate containing false error budgets does not establish a statement about a physical system. A genuinely verified positive metric does not prove the exact state count. Repeated masses do not identify coupling eigenvectors uniquely.

## Engineering policy

No proof placeholders, project-specific axioms, or native-evaluation proof shortcuts in committed formal modules. No floating values in certificate numeric fields. No NumPy/SciPy imports in the checker. No network access, code execution, or deserialization hooks from certificates. Size limits are conservative input limits, not a comprehensive denial-of-service security audit.

The source-tree CLI works with `python -S`. Tests cover forged bounds and intervals, malformed inputs, rank failure, exact rational congruences, and repeated roots. Passing tests complements but does not replace formal proof.
