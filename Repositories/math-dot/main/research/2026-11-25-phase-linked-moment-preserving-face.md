# A positive mixed-Gram repair preserving the normal mass and first moment

Specializes the [moment repair route](./2026-11-25-hankel-kernel-sharp-repair.md) to the actual one-flavor phase-linked source tower. Read the source project derivation first: it already supplies the residual and exact two-root support. This note does not claim that residual, the support threshold, or a new measured observation. The addition is a structured repair of the mixed Gram matrix preserving two prescribed measurements.

Write z=p sqrt(x), |p|=1, 0<x≤1; mu is any finite positive measure on allowed (x,p). Define B_j=∫x^j, A_1=∫z, A_2=∫xz. Fix distinct baseline roots x_-<x_+, baseline phases fixing z_±, and beta≠0,d such that x_±−d=beta z_±. Put r=x−d−beta z and E=∫|r|², all integrals against mu. From the two roots,
|x−d|²−|beta|² x=(x−x_-)(x−x_+)=P(x).
Zero residual forces support at the two fixed (x,z) pairs as in the earlier proof.

**Fit the face without projecting individual atoms.** For B_0>0 and B_1/B_0 in [x_-,x_+], there is exactly one zero-residual positive repair preserving B_0,B_1. Its two weights are (x_+B_0−B_1)/(x_+−x_-) and (B_1−x_-B_0)/(x_+−x_-). If the mean is outside the interval this exact preservation is impossible, even for arbitrarily small E. For the feasible repair its other three observed coordinates are
B_2*= (x_-+x_+)B_1−x_-x_+ B_0,
A_1*=(B_1−d B_0)/beta,  A_2*=(B_2*−d B_1)/beta.
No atom-level assignment or nearest-root rounding is needed.

**Exact errors.** Let Δ denote original minus repair. Then
beta ΔA_1=−∫r,    beta ΔA_2 = ΔB_2 − ∫x r,
ΔB_2=∫P= E+2 Re(beta ∫ z conj(r)).
Consequently |ΔA_1|≤sqrt(B_0 E)/|beta|, |ΔB_2|≤E+2|beta|sqrt(B_1 E), and |ΔA_2|≤(E+sqrt(B_2 E))/|beta|+2sqrt(B_1 E). The repaired Gram uses the same features (1,z,x), remains a moment Gram of physical positive weights at x_±>0, and is the same fixed-kernel face. Its operator-norm change is at most three times the largest changed entry. There is no independent inverse gap from redistributing the weights in these observation-space bounds; beta itself can still be gap-dependent.

That beta dependence is necessary for residual-only repair. At one root, change just its phase and preserve both weights. If its weight is w, then |ΔA_1|=sqrt(w E)/|beta| exactly, since the repair weights are fixed by the normal data. In a small-gap family with separated phases, |beta| may be proportional to the root gap and E alone can be tiny despite a large phase-observation change. This does not contradict the earlier support certificate with all observations bounded separately. For related but different support-control mechanisms, see primary [Fernández-Granda](https://doi.org/10.1093/imaiai/iaw005).

Verified all three complex identities with 512 exact rational fixtures; 304 feasible weighted repairs and 128 one-root-phase equalities. No experimental data, general multiflavor result or worldwide novelty claim. Next: ask what changes for a prescribed additional normal moment or several coupled flavor projections, where this direct two-weight fit loses feasibility.
