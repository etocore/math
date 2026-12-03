# A quadratic obstruction to linear certificate transport

**Status:** Exact two-qubit calculation in maximum-entry norm. Scope checked by determinant bounds and a constructive nearest separable state. Not a new entanglement criterion, not Lean checked, no priority claim.

The previous inverse-spectral note obtained thresholds linear in a weak component's weight using a fixed separating witness for the lower bound and convex mixing for the upper bound. Convex mixing alone does not imply linear scaling. Here is a second domain where the optimum is exactly quadratic.

## Exact distance theorem

In the computational basis consider the density matrix with diagonal (a,b,b,d), coherence rho[01,10]=rho[10,01]=z, all other off-diagonal entries zero, a,b,d >= 0, a+2b+d=1, and 0 <= z <= b. Measure error by the maximum modulus of any entry of the difference. If z^2 <= ad, the separable distance is zero. Otherwise it is

    epsilon_* = (z^2 - ad)/(a+d+2z).

This minimizes over all separable density matrices, not just ones of this special form.

**Necessary bound.** For a candidate within epsilon < epsilon_*, its partial transpose has the 00/11 principal block with diagonal entries no bigger than a+epsilon and d+epsilon, and off-diagonal modulus at least z-epsilon. We have epsilon_* <= z/2, so the latter lower bound is positive. A positive semidefinite block would require (a+epsilon)(d+epsilon) >= (z-epsilon)^2. The epsilon^2 terms cancel, giving epsilon >= epsilon_*, a contradiction.

**Attainment.** Add epsilon_* to each outer diagonal entry and subtract it from each central diagonal and from z. Trace remains 1. The central block remains positive because b-epsilon_* >= z-epsilon_* >= 0. The partial transpose now has a positive semidefinite outer block of determinant zero and nonnegative central diagonal. For two qubits positive partial transpose is sufficient for separability, by [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038). Each changed entry moves by exactly epsilon_*.

For the vacuum plus single-excitation Bell state rho_t=(1-t)|00><00|+t|Psi+><Psi+|, set a=1-t, d=0, b=z=t/2. The noise threshold is exactly t^2/4, not linear in t. This state family has been studied before, e.g. [Miranowicz et al.](https://arxiv.org/abs/1502.04523); its behavior in other entanglement metrics does not by itself yield this entrywise distance formula.

## What transfers, and what breaks

In both settings the observable noise threshold is pinned by a separating certificate and a matching feasible perturbation. The two-qubit segment leaves the separable set tangentially at t=0: a repair of order t^2 exists, so no fixed separating linear witness can be strictly first-order along it. The necessary principal minor is quadratic and the repair shows its actual cost, rather than treating a vanishing first derivative as proof of non-identifiability. This is a null control for any proposed calculus that assumes scaling with mixture weight regardless of boundary geometry.

Exact-integer grid check: 5,972 entangled instances with denominator 2 through 32 passed the determinant equality, trace and positivity of the explicit optimizer and a strict obstruction at half the predicted radius. The proof above establishes all parameters. No claim about trace distance, other norms, or higher-dimensional separability.
