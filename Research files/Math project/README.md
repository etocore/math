# SHA-256d / affine 1-in-3-SAT audit

## Scope

Offline synthetic header only. The first 76 bytes are the integers 0 through 75, followed by a little-endian 32-bit nonce. The toy search varies the low 12 bits (high 20 are zero). The hash target is the little-endian digest integer < 2^248, i.e. eight zero bits at the high end. This is not a valid Bitcoin block, a current mining target, or a wallet/private-key search. Reduced-round cases truncate each compression to r rounds with the standard initial values, padding, schedule, and feedforward. All three compressions use the same round count, including the constant first compression of the 80-byte header.

The pinned external source is `zizorobotics/pvsnp-lean` commit `b97c975bd689a026a1b7635153504ce9f1ea0c96`, particularly `GuardedPooling/OneInThree.lean` and `GuardedPooling/Affine.lean`. The Python source-level reconstruction implements canonical clauses, complement folding, complete parity extraction, descending-pivot elimination, affine normalization and the constant/singleton witness check. It does not implement the subsequent Unrestricted solver. It uses hash tables and bit masks rather than Lean list scans. Its timing is not a Lean benchmark. Native Lean and CryptoMiniSat/CaDiCaL were unavailable; the optional ordinary SAT comparisons use system libz3 with the `sat` tactic, not an XOR-aware dedicated cryptographic solver. Unknown is not UNSAT. Timing includes SMT-LIB parsing, is single-run, and does not establish a runtime scaling law.

## Exact reduction

For Boolean inputs a,b (signed literals are allowed), impose three exactly-one rows:

    (not a, t, u)
    (not b, t, v)
    (u, v, w)

Over integers, the first two force u=a-t and v=b-t. The third requires u+v<=1. If either input is zero, t=0. If both are one, t=0 is impossible, so t=1. Thus t=a AND b, and not w=a XOR b. Every input pair has a unique extension, verified by all 64 assignments of the six Boolean variables. The shared-pair circuit compiler uses both outputs when needed. Constants and target pins use a separate exactly-one triangle with a true center and three false leaves. All triples contain three distinct variable labels. The direct CNF baseline encodes the same circuit without gadget auxiliaries.

Mod 2 the three rows reduce to u=a XOR t, v=b XOR t, w=1 XOR a XOR b. The t variable is free in that relaxation. Dropping nonlinear AND conditions from the original Boolean circuit is therefore equivalent, projected onto circuit variables, to the gadget parity equations (with the target constraints, provided no target pin is a constant true bit). This is not an equivalence to the full residual exact-one formula. For the eight-round cases the source port additionally confirms no complement folding and full nonce projection rank 12; its residual clauses remain active.

## Exact projection calculation

Let n be the nonce bits and a the list of AND-gate outputs, treated as arbitrary independent bits only for the linear relaxation. After substituting XOR gates, the output equation is H n + B a + c = y over F2. The backward substitution in projection.py computes the coefficients of the specified target output bits. When rank(B) equals the number of specified bits, B is onto; hence for every nonce and any requested target, one can choose artificial AND outputs that satisfy the relaxed system. This does not produce genuine hash preimages, prove a lower bound for nonlinear solvers, or apply to every possible encoding. It explains why high affine rank reduction alone is insufficient.

For the full 32-bit nonce and fixed synthetic header both encodings have rank(B)=256 for all 256 output bits. A separate forward bit-sliced computation (rank_certificate.py) assigns 320 deterministic directions to the free AND outputs and independently produces a 256-by-320 matrix of output differences of exact rank 256. Its row masks are saved in rank_certificate.json. Since the relaxed map is affine, any full-rank set of directions certifies surjectivity; no statistical inference from random directions is required. The compact carry variant uses the identity carry=ab XOR ((a XOR b)c), which holds because the two terms cannot both be true. This is standard full-adder algebra, not a new cryptanalytic technique.

## Reproduce

Python 3.10+ with standard library only, except optional system libz3 (used via ctypes). From this directory:

    python audit.py --rounds 4 8 16 32 64 --export --output reproduced.json
    python projection.py
    python full_nonce.py
    python rank_certificate.py

To omit optional SAT calls, pass --timeout 0. The source-level full affine preprocessing is capped at 55,000 variables; it was run for four and eight rounds, not sixteen or more. The DIMACS .1in3.cnf files interpret each row as EXACTLY ONE, not ordinary disjunction. The .direct.cnf files are ordinary SAT. The exact-one files can be tried against the external native solver using its --1in3sat option. Verify status/branching with the native executable before claiming a native result. Timing will differ by machine. The saved results combine a 4/8/16/32 run and a separate 64-round run.

## Findings

- 64 exhaustive gate gadget tests, 100 small random formula equivalence controls (exhaustive truth tables), 82 sampled bit-circuit checks against independent integer hash arithmetic in the main benchmark, additional checks for both carry encodings, and all 4,096 full SHA-256d nonces independently checked with Python hashlib. Hash implementation cross-checked for several padding boundaries using hashlib.
- 4 rounds: the target includes constant true bits, so UNSAT is trivial for this fixture. Do not count it as evidence of cryptanalysis.
- 8 rounds: 12 true toy-puzzle nonces; the pinned source-level affine fast path returns NONE on both encodings. Original encoding has 36,300 variables, rank 27,224, 9,076 free affine coordinates and 81,554 residual clauses. All 36,302 witness candidates fail. A real satisfying assignment was checked against the residual affine formula. The projection of the affine equations onto the 12 nonce bits has rank 12, meaning every nonce can be extended to satisfy those equations. The residual formula is not vacuous.
- 16,32,64 rounds: true nonce counts 14,8,17; linear relaxation allows all 4,096 toy nonces. Full 32-bit rank analysis is separate from exhaustive search. We did not enumerate 2^32 genuine hashes.
- Full-round first matching nonce 434; display hash (reversed digest bytes) 00850a7b7c25487178647c3a1518021d228f5068f6253d582df065251d6a56fe. Toy target only. All 17 matching nonces listed in projection_results.json.
- For this fixed header and both full-round encodings the linear-relaxation output rank is 256. Even knowing an entire arbitrary digest does not constrain the 32 nonce bits in that relaxation. Nonlinear equations are the load-bearing missing part. No proof of a lower bound against all SAT algorithms, no Bitcoin mining acceleration, no P versus NP claim.

## Prior art and references

- NIST FIPS 180-4: https://csrc.nist.gov/pubs/fips/180-4/upd1/final
- SHA-256 Collision Attack with Programmatic SAT: https://cs.uwaterloo.ca/~cbright/reports/sc2-hash.pdf (collision task, not comparable to mining; existing bitwise and addition encodings)
- SAT Solving Using XOR-OR-AND Normal Forms: https://doi.org/10.1007/s11786-024-00594-x (XOR/AND cryptographic constraint solvers and competing baselines)
- Pinned source: https://github.com/zizorobotics/pvsnp-lean/blob/b97c975bd689a026a1b7635153504ce9f1ea0c96/GuardedPooling/OneInThree.lean

The rank result is an exact check for a specified circuit, not a claim of literature priority. Compare future nonlinear approaches to optimized XOR-aware SAT, existing algebraic cryptanalysis and direct SHA hashing, not to a weak branching implementation alone.
