# Dispersive extension: current scope and corrected physical interpretation

This overview supersedes the exploratory version at commit
`47565e99d1c8fa4ce95bc7d72095028f2da090c9`, retained in Git history.
The detailed derivation is now in `COMMON_SPECTATOR_DISPERSION.md`.
No new Lean proof, exact-QFT construction, loop calculation, or novelty claim.

## What has now been derived

For the actual channels chi phi_a -> chi phi_b, with stable real spin-zero
external particles of equal PHYSICAL mass m and common LSZ normalization,
crossing the common chi leg leaves the channel matrix unchanged. Crossing the
phi leg transposes it. Thus the block is crossing even and symmetric; its
independent-entry crossing matrix is I3.

The optical theorem writes the absorptive block as a Gram matrix over all final
states, so it is PSD. The exact two-cut Cauchy derivation, assuming the stated
mass-gap, pole-subtraction, analyticity and boundedness conditions, gives

    A(nu)-A(0) = (2nu^2/pi) int rho(omega)
                         /[omega(omega^2-nu^2)] d omega.

With x=Lambda^4/omega^2 and Lambda^2 below the first unremoved cut,

    dSigma=pushforward[(Lambda^4/pi)rho(omega)d omega/omega^3],
    C_r=int x^r dSigma=(Lambda^(4r+4)/2)[nu^(2r+2)]A.

The zero-width spectral-pole regression exactly agrees with the tree matching.
Loops and continua can be part of this FULL positive measure. Individual loop
truncations or an arbitrary SM-subtracted absorptive density need not be PSD.

## Light thresholds are not optional

The full scalar channel generally has a chi-phi cut at s=4m^2, or omega=2m^2,
below the heavy tree poles. The new note derives the leading two-body cut formula
and checks the nonzero threshold tree amplitude, even when A_tree(0,0)=0.
The old heavy normalization can therefore give x>1 for light spectral weight.

Either retain the full spectrum with its actual support and normalization, or
restrict the EXACT spectral integral to omega>=Omega. The latter leaves a positive
high-energy measure, but estimated low-energy moments must be subtracted with
error budgets. For estimates Y and Lhat with respective errors e and delta,

    Chat=Y-Lhat, error <= e+delta.

This is restriction by spectral ENERGY, not a claim that subtracting a Standard
Model amplitude leaves a positive BSM spectrum. High-energy light-particle
continuum remains above the chosen cut. A band need not contain a new particle.

## Correction to the earlier upper-bound claim

The polynomial lower certificate applies to EVERY compatible positive measure,
so it transfers to any exact physical amplitude satisfying the derived map and
input-error assumptions. It does not need a fixed state count or atomicity.

The matching positive COUNTERMODELS, however, establish an upper information
obstruction only in the positive-measure class, with local TREE realizations.
Arbitrary PSD densities are not automatically full unitary QFT S matrices.
The heavy tree poles have open chi-phi decays when M>2m and coupling is nonzero;
they are not exact stable heavy poles. Their full loop-corrected theories have
not been shown to preserve the required coefficient ambiguity.

Therefore no matched ALL-ORDER QFT information limit is established. The
h^(2k-2)(h^2+kappa^2) two-sided theorem remains a moment-class theorem; its lower
implication has the conditional interacting-amplitude application above.

## What still needs physical calculation

- The angular T0=int sqrt(x)dSigma identity is tree-model specific and remains
  unproved for the exact amplitude. It needs its own correction analysis.
- Renormalized mass degeneracy is an assumption, not protected by arbitrary g_j.
- A classical stable potential does not establish a nonperturbative UV completion.
- Computed EFT coefficients and low-energy cuts still need quantified errors.
- An exact QFT upper obstruction needs actual physical competing theories with
  controlled FULL coefficients, not merely an assigned positive spectral measure.

`run_dispersion.py` is an exact SYNTHETIC continuum/subtraction replay with two
separate nonzero error budgets. Its manufactured continuum is not a calculated
loop density. See the detailed note for the crossing proof, sources and limits.
