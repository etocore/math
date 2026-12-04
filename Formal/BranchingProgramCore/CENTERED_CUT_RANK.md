# Centered cut rank and a first end-to-end parameter target

This is a written proof and exact arithmetic certificate, not a complete Lean-checked graph lower bound. The 43 theorem core was verified in run 47264027870. The next module connects a concrete edge-once graph quadratic predicate to the mixed rank hypothesis, and checks the parameter arithmetic. The actual spectral, basis-support, acceptance-density and volume-aggregation lemmas still require kernel proofs.

## Stronger balanced cut rank

Let G be a simple d-regular graph on even n vertices with absolute nontrivial spectral ratio ell=lambda/d. Fix a balanced cut L,R. Let T be the vertices in R having no neighbor in L, and t=|T|/n. Centered expander mixing applied to the two indicator functions gives
```
d |L| |T| / n <= lambda sqrt(|L|(1-|L|/n) |T|(1-|T|/n)),
```
because there are no L--T edges. Substituting |L|=n/2 and squaring yields t^2 <= ell^2 t(1-t), hence t <= ell^2/(1+ell^2). A row basis of the binary cut matrix of rank r has at most d*r supported columns; all other columns are zero. Thus r/n >= (1/2-ell^2/(1+ell^2))/d. For degree 6 and lambda <= 2 sqrt(5), this is at least 1/42. This improves the earlier crossing-edge lower estimate (6-2sqrt(5))/144, using only centered mixing and a sparse row-basis support bound.

## Signed volume and exponential margin

Use baseline read-one, h <= n/1000. If V(m,h)=sum_{i<=h} choose(m,i)*2^i, then for z=1/1000, z^i >= z^h for i<=h, so the binomial theorem yields V(m,h)<=1000^h*(501/500)^m. Therefore the product for the two shores is at most 1000000^h*(501/500)^n. Put u=ceil(n/1000). Exact integer comparison
```
1000000*501^1000 < 2^23*500^1000
```
gives a bound of 2^(23u).

On even parity the graph quadratic becomes a degree-at-most-two Boolean polynomial vanishing at zero. If it has a nonzero mixed coefficient, fixing the other variables leaves a two-variable function with odd sum of its four values, so at least one is zero; if linear or constant, at least half are zero. Thus the parity-guarded zero predicate has at least 2^n/8 accepted assignments. Combine with the verified abstract state-counting and rectangle theorem once its concrete graph rank premise is discharged:
```
S >= 2^(n/42-3-23 ceil(n/1000)) >= 2^(17n/21000-26).
```
This is a convenient 0.1% baseline-one formalization target. It is not the strongest written bound from earlier research, and is not a read-four or graph-coordinate transfer theorem.

## Priority

Jukna's 2005 preprint, Theorem 2.1 (https://eccc.weizmann.ac.il/report/2005/079/), already proves exponential replication lower bounds on good dense functions with small rectangle width for deterministic branching programs, and uses Ramanujan quadratic functions and matching rectangles. Borodin--Razborov--Smolensky (1993) already establish exponential syntactic nondeterministic read-k lower bounds. The potential contribution here is the precise nondeterministic structural-exception formulation and its audited finite reduction, not the invention of expander quadratic forms, rank inequalities, or restricted-program lower bounds. Historical priority is unestablished.
