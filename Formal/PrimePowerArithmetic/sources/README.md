# What the 41 arithmetic statements ask for

The [index](targets.tsv) matches the [December 7, 2026 statement snapshot][dec7] to the [December 12 Lean source delivery][dec12]. There are **41 distinct statements, 53 copies across projects, 56 proof modules and 15 projects**. Some statements are conjunctions split across projects. One successful part alone does not establish the full conjunction.

These are external targets. The local check below compares files and locates declarations. It does not rebuild the proofs or certify that each formal definition captures all customary versions of its mathematical name. For external checking results and limits of individual checkers consult the [MIT verification record][mit].

## Reading order

The numbers are alphabetical file IDs, matching the MIT ordering used here. Topics follow the eight items in the announcement. Assigning a related file to one topic is a reading aid, not a claim about which implications were used.

| Topic | Statement IDs | Proof modules | Main question |
|---|---|---:|---|
| 1. abc and Szpiro | 1–3, 33–34 | 8 | Control heights by distinct-prime contributions, or discriminants by conductors, with the indicated constants. |
| 2. Effective approximation | 15–16, 18 | 3 | Bound approximation to algebraic numbers and control exceptional hyperplanes. |
| 3. Mordell and Shafarevich | 11–14, 17, 26, 29–30, 37–38 | 13 | Bound heights, models, points or exceptional cosets in their respective settings. |
| 4. Vojta and Bombieri–Lang | 6–8, 36, 39 | 8 | Prove the truncated-count inequality or control rational points and exceptional loci. |
| 5. Zilber–Pink | 40–41 | 2 | Control optimal subvarieties and model heights in the supplied pure and mixed settings. |
| 6. Candidate absolute shtuki | None | 0 | No separate definition or theorem can be identified as this item from the 41 target names. |
| 7. ERH, Artin and Dedekind | 4, 10, 20 | 4 | Establish analytic continuation, the specified zero location and holomorphic quotient identities. |
| 8. Skolem and other applications | 5, 9, 19, 21–25, 27–28, 31–32, 35 | 18 | Includes recurrence questions, arithmetic surfaces, field counts, sum-product growth, polynomial values, heights, Galois images and torsion. |

## Two tests for a proposed reconstruction

**2. Rational abc.** [The exact target][abc] ranges over natural n and positive coprime a, b with c = a + b. Write T₀(x) = x and Tⱼ₊₁(x) = 2 raised to Tⱼ(x). It requires

$$
c \le T_3(12n+90)\,\operatorname{rad}(abc)^{1+1/(n+1)}.
$$

The radical counts each prime once. The positive multiplier is explicit. After raising to n + 1 one has an equivalent integer inequality with exponents n + 1 on c and on the multiplier, and n + 2 on the radical. Recovering the support of abc supplies the radical. Proving the inequality still requires uniform control over every input. IDs 1 and 3 have separate field normalizations and discriminant terms. The [project-11 module][abc-check] concludes with the declaration `w072955.w765667`.

**32. Skolem.** [The zero problem][sk] uses order N, integral coefficients and an initial vector. At step k the state shifts and appends the dot product of the coefficients with the **reversed** state. The zero decision takes lists, sets N to the coefficient length, pads missing initial terms with zero and ignores excess terms. Order zero produces the zero sequence. A separate sign convention uses forward coefficients.

[The composite target][sk-end] asks for a computable zero decision, computable zero-set description, explicit first-zero bound, computability of that bound, positivity decision for the specified simple class, eventual periodicity of zeros and explicit sign bounds for simple recurrences. The first witness may occur **at** the bound. Periodic comparisons use indices **strictly above** the bound. A zero-free modular orbit proves nonvanishing for that input. A modular zero alone does not imply an integer zero. The [project-03 module][sk-check] packages seven results in `w106464.w765667`. The additional [positivity file][pos] includes particular classes and order at most five. Neither file gives a general polynomial running-time guarantee.

## Other scope checks

- [Effective Roth][roth] uses a real root of an integral polynomial irreducible over the rationals of degree at least two. The lower bound on approximation error is strict, and the threshold on log denominator is inclusive. [Effective subspace][sub] allows the parameter n = 0. Its small-height annihilator may depend on the qualifying vector.
- [Effective Mordell][mor] includes a plane height bound and a comparison of genus definitions. Its module also derives `JointStatement`. The separate uniform point counts and bounds on models have different hypotheses.
- [Vojta][voj] uses a proper exceptional set and a truncated counting term. The bounded-degree and all-degrees assertions allow different errors. [Zilber–Pink][zp] uses specified encodings of the pure and mixed data. The translation to any alternate definitions needs to be checked.
- [ERH][erh] concerns an entire continuation of the pole-cleared Dedekind zeta function of each number field and its zeros of positive real part. [Artin][art] concerns nontrivial irreducible finite Galois representations. [Dedekind][ded] splits into a quotient and a compositum identity. A general RH for motives has no dedicated target in this set.
- [Four-term equations][four] exclude exponent eight and exclude vanishing pair subsums. [The explicit rational injection][fp] requires an odd exponent beyond an enormous inclusive cutoff. Checking a small exponent does not meet the stated hypothesis.

## Reproduce the crosswalk

Each row gives the original filename stem and the line defining `Statement`. In the extracted source, open `<project>/src/Statements/<module>.lean` at `entry_line`. Qualify declaration names by project. An identifier can recur in another project. The two SHA-256 columns cover the original file and the indicated proof wrapper, not its imports.

Run `python3 check.py` for the structural checks. For a source comparison, point it at the pinned [Statements directory][dec7] and the `Arithmetic` directory extracted from the [14 source archives][dec12]. The script needs Python 3.10+ and performs no network requests.

```sh
python3 check.py --statements /path/to/Statements --release /path/to/Arithmetic
```

The source check expects the original files to contain one admitted challenge each. It removes the admission and following blank line to compare the project copies. Only `LangSilvermanConjecture` needs one more normalization, a blank line before `sectionValue`. The wrappers are hashed byte-for-byte. The checker uses the declaration conventions of this snapshot. Its entry-point selection is a source locator, not an elaborator. The 15 projects specify Lean 4.34.1.

[dec7]: https://github.com/riccardobrasca/statements_12_07/tree/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements
[dec12]: https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html
[mit]: https://math.mit.edu/~drew/alpoge-anon-claude/
[abc-check]: https://math.mit.edu/~drew/alpoge-anon-claude/project-11/logs/AbcInequalityRationalsProved.con-ron-compare.log
[sk-check]: https://math.mit.edu/~drew/alpoge-anon-claude/project-03/logs/SkolemProblemProved.con-ron-compare.log
[abc]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/AbcInequalityRationals.lean#L15-L49
[sk]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/SkolemProblem.lean#L20-L37
[sk-end]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/SkolemProblem.lean#L69-L181
[pos]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/SkolemPositivity.lean#L145-L213
[roth]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/EffectiveRoth.lean#L12-L27
[sub]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/EffectiveSubspace.lean#L20-L75
[mor]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/EffectiveMordell.lean#L35-L121
[voj]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/VojtaConjecture.lean#L322-L388
[zp]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ZilberPinkConjecture.lean#L258-L313
[erh]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ExtendedRiemannHypothesis.lean#L8-L14
[art]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/ArtinHolomorphy.lean#L42-L60
[ded]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/DedekindConjecture.lean#L10-L24
[four]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/FourTermEquation.lean#L20-L34
[fp]: https://github.com/riccardobrasca/statements_12_07/blob/cf33598912f22fb27710f3dc09dba2623aa1c0af/Statements/FueterPolyaExplicit.lean#L7-L19
