# DLMST audit: independent checks and Lean candidate

Revision: https://github.com/Louiealbp/DLMST/commit/0072335716b145032b418760883daed2a89809db
Pinned PDF: 511567 bytes; 30 pages; Git blob SHA `07226c41bcf7fa3dce336999b19f9816cc93267e`.
The PDF was fetched through GitHub and selected internal streams decoded; the original PDF bytes are not included in this archive.

Cross-reference: https://eccc.weizmann.ac.il/report/2026/339/ and https://arxiv.org/html/2611.31187v1
Pettie–Ramachandran: https://www.cs.utexas.edu/~vlr/papers/jacm02.pdf

Run:

```sh
python3 checks.py
```

`results.json` records actual output. The test suite uses exact integer/rational arithmetic and fixed random seeds. The graph simulation uses scaled parameters (t=3, k=2 or 4, r=2), oracle preferences with injected errors, eager rejection of all inadmissible batched edges, and exact Kruskal forest updates. It tests support/lifting/charging invariants, NOT the full asymptotic certificate procedure, schedule construction on these graphs, or comparison counts. No claim of proof by testing.

`MaximaCompression.lean` is a theorem candidate for the histogram injection, scalar support implications, and local valuation divisibility. Lean and Lake were not available in the runtime. The file has not been compiled; it is not a machine-verified result. To check it inside a Mathlib project:

```sh
lake env lean MaximaCompression.lean
```

The source includes axiom-print commands; no user-added axiom or unfinished proof is written. There is no ETH reduction or claim of a faster exact-counting algorithm.
