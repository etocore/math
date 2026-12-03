# Phase-linked two-band support under unequal residues

**Status:** Paper derivation from an existing equal-residue theorem, not Lean-formalized. No physical-data or literature-priority claim.

## Result

In the same one-flavor tree source-kernel model and observation/error contract as the [phase-linked source note](https://github.com/etocore/spectral-witness/blob/bc46940c978ae78ec6cac09da2954d6879c94c77/research/seesaw_inverse/PHASE_LINKED_SUPPORT.md), set the baseline nodes to 1/2 ± h, 0 < h <= 1/8, and the disjoint bands to radius h/2. Allow arbitrary unit phases p_-,p_+ and unequal positive baseline residues r_-,r_+ with sum 1. Set m=min(r_-,r_+) and S=h^2(h^2+|p_+-p_-|^2/4).

Let epsilon_* be the supremal componentwise absolute error budget for which every compatible competitor has positive mass in both bands. Then

    m S / 864 <= epsilon_* <= 50 m S.

At error at most m S / 864, each band i contains at least (8/25) r_i absolute normal mass. At error at most 50 m S there is a competitor missing the weaker band. The latter need not miss both bands.

## Lower certificate

Use the original witness Q_i=ell_i^2-KR, with R nonnegative and zero on the two baseline states, ell_i equal to 1 at node i and 0 at the other node. Its coefficients and its pointwise bound Q_i <= (25/16) 1_{J_i} depend on locations and phases, not on their residues. Thus its exact baseline integral is r_i, replacing 1/2 in the old derivation. The rest of the error propagation is unchanged:

    integral Q_i >= r_i - 72 epsilon (h^2+|beta|^2)/h^4
                 >= r_i - 432 epsilon/S.

Here the second line reuses the old inequality h^4/(h^2+|beta|^2) >= S/6 in the same location and phase box. If epsilon <= m S / 864, the loss is <= m/2 <= r_i/2. The pointwise bound gives the claimed band mass.

## Upper obstruction by convex mixing

The unequal baseline is 2m times its equal-residue baseline plus (1-2m) times the stronger point with its original phase. Replace only the equal-residue component by the old three-state countermodel, which is outside both bands and within coordinate error 25 S of that component before scaling. Keep the stronger point unchanged. All weights are nonnegative and total mass stays one. The mixture is an allowed spectrum (no fixed state count), entirely avoids the weaker band, and by linearity of observations has coordinate errors at most 2m · 25 S. If m=1/2 this reduces exactly to the original upper bound. If m tends to zero, even a fixed nonzero phase difference cannot protect a vanishing residue.

## Reusable mechanism and limit

This is an instance of a general convex witness rule: an unchanged common component cancels from linear observations, so a countermodel's perturbation scales by the replaced fraction, provided that the common component already respects the target exclusion. The matching lower bound needs a witness whose baseline score scales with that fraction while its coefficients and pointwise inequalities stay fixed. The ingredients are standard linearity and dual certification. The contribution here is the sharp residue dependence under the specific phase-linked observation contract, not the invention of convexity or a new general formalism. Testing transport outside this inverse-spectral setting remains open.
