# Branching program core

**Status: candidate Lean formalization, pending successful kernel replay.** This package is isolated from the historical archive. It retains seven core statements from the supplied starter and adds two local read-count/anchor lemmas. No complete branching-program lower bound or graph existence claim is formalized here.

The toolchain and Mathlib pin reuse the archived spectral-witness native-checker environment. Run from this directory:

    lake exe cache get
    bash verify.sh

The gate checks the nine public theorem dependencies against propext, Classical.choice and Quot.sound. Python finite checks and synthetic audit-log tests are independent sanity checks, not proof checking.

Next after CI passes: define structural paths and consistency, then finite probability, matching rectangles, expander assumptions and complete lower bounds. Keep external graph-existence results and numerical certificate soundness explicit. Do not describe written quadratic or Vertex Cover results as Lean-verified based on these local lemmas.
