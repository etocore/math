# Inverse-EFT research: current claim boundary

The physical tree model is the crossing-consistent local scalar theory in
`RESEARCH.md`. `COMMON_SPECTATOR_DISPERSION.md` derives the forward crossing/
unitarity bridge for the actual common-spectator channel basis, conditional on
explicit exact-S-matrix assumptions. This folder does not change the formally
checked version-1 certificate contract. Derivations, computation, Lean status,
physical matching, and literature novelty remain separate claims.

## Latest physical calculation

`LIGHT_CUT_CALCULATION.md` and `light_cut.py` calculate the leading one-loop
light-two-particle absorptive integral in an explicitly specified renormalized
scalar model below every heavy pole. The full tree exchange-plus-contact amplitude
is squared. Seven matrix moments are enclosed with rational directed arithmetic
and a derived Gaussian/Cauchy quadrature remainder. This is an actual leading
cut calculation, not another manufactured continuum.

The resulting light contribution overwhelms the chosen tree-reference band
numerators by factors of about 139-167 for the channel filters. Its numerical
subtraction error is tightly controlled; the higher-order amplitude remainder is
NOT. The code reports conditional accuracy requirements instead of assuming them.
No full one-loop amplitude, all-order error, actual full-data spectral certificate,
or CERN measurement is supplied. The optional independent analytic-angle numerical
check is outside interval acceptance.

## Multi-state theorem

`MULTISTATE_LOWER_BOUND.md` is the current multi-state moment-class result.

| Three-state observation contract | Established statement |
|---|---|
| C0,...,C4 and (C6)_11 only | Proposed uniform h^4(h^2+kappa^2) lower bound is false; six-state countermodel |
| C0,...,C4 only | Polynomial channel filters work at sufficiently small O(kappa^2 h^4) error |
| C0,...,C4 plus (C5)_11 and (C6)_11 | Written two-sided moment threshold: S/32 <= epsilon* <= (45/2)S |
| C0,...,C4 plus (C5)_11 and angular T0_11 | Written tree-kernel threshold: S/32768 <= epsilon* <= 945S |

Here S=h^4(h^2+kappa^2). For fixed k the completed polynomial contract is
C0,...,C_(2k-2) plus scalars (C_(2k-1))_11 and (C_(2k))_11. Constants depend on k.
Baseline coupling vectors are affine; competing PSD spectra are unrestricted.
An omitted coefficient cannot be silently supplied by fitting a model.

## Full-amplitude forward bridge and its boundary

`COMMON_SPECTATOR_DISPERSION.md` derives the I3 crossing action on the symmetric
chi-phi flavor block, optical-theorem PSD, both cuts and normalization, the light
threshold, and energy-restricted IR subtraction with error propagation.
`dispersion.py` tests finite algebra; it does not prove QFT axioms.

This supports a conditional application of the LOWER spectral certificates to
exact interacting forward amplitudes, including continua. It does not promote the
matching atomic UPPER counterexamples into exact QFT completions. The heavy tree
poles are unstable at nonzero coupling. `DISPERSIVE_EXTENSION.md` records this
correction explicitly and points to the full derivation.

The full light cut can lie below the heavy scale; retaining the tree support
[0,1] without changing normalization, support, or subtracting the true low-energy
integral is invalid. The older `run_dispersion.py` continuum remains explicitly
synthetic. The new physical leading-cut calculation is separate and does not turn
that synthetic replay into full-QFT data.

## Reproduce

```bash
python -S -m unittest discover -s research/eft_crossing -v
python -S research/eft_crossing/run_multistate.py --out /tmp/multistate_results.json
python -S research/eft_crossing/run_benchmark.py
python -S research/eft_crossing/run_dispersion.py --out /tmp/dispersion_results.json
python -S research/eft_crossing/run_light_cut.py --out /tmp/light_cut_results.json
```

Optional independent numerical check, requiring mpmath already installed:

```bash
python -S research/eft_crossing/run_light_cut.py --out research/eft_crossing/light_cut_results.json
python research/eft_crossing/independent_light_cut.py
```

No new Lean theorem or automatic full-QFT realization is asserted. The angular
three-state corollary remains a written tree-kernel proof with rational constant
checks. Its full-amplitude correction budget and independent novelty review remain
open. Polynomial certificates use exact arithmetic; decimal displays are not
acceptance inputs. Synthetic replays do not establish experimental confidence.
