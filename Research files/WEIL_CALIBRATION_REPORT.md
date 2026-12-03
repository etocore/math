# Weil finite-section calibration report

## Instrument correction

The original compactly supported bump, chirp, and DPSS basis is not exactly band-limited.
It has Fourier tails. Therefore positivity does not follow merely from verification of
zeros below a nominal frequency such as 100.

The finite Guinand-Weil dictionary of arXiv:2607.02828 fixes this by mapping each
Galerkin vector to an explicit admissible band-limited Guinand-Weil test function.
However, band-limited here means compact support of the Fourier transform on the
prime side. The zero-side sum still runs over all nontrivial zeros. Ground-truth
calibration therefore requires a high-zero tail estimate, not merely a low-height
zero list.

## Route agreement: c=13, N=4

Closed-form matrix route:
    0.0499684145710969779274890356646210421

Independent source decomposition:
    0.0499684145710990526567663039259059587

Difference:
    -2.07472928e-15

The source decomposition is:
- prime: 0.00227093191877104439401560378693
- pole: approximately -2.21e-41
- archimedean: 0.047697482652328006439872417749

The sum over the first 512 zeros reaches:
    0.0499684145244978922262291121114685666

Raw discrepancy:
    -4.66011620e-11

Tail-corrected discrepancy:
    -5.36850350e-12

## Route agreement: c=29, N=6 generic vector

Closed-form matrix route:
    0.101177463873419332118785973761987407

Independent source decomposition:
    0.101177464075551046263079513209959259

Difference:
    -2.02131714e-10

This generic vector converges more slowly on the zero side, which makes it a useful
stress test rather than a failure of the dictionary.

## False-swan calibration

At c=13, N=4, the cutoff-free lowest eigenvalue reported by the package is:

    9.679261860506972393e-15

Finite archimedean cutoffs T=11, 14, and 18 produce negative eigenvalues, but each lies
inside the published certification budget [-B_T, 0). They therefore certify nothing.
The sign turns positive by T=25 and converges upward toward the cutoff-free value.

This is the required calibration trap: a search pipeline must reject all three
apparently negative values.

## Gate before the prime-power ladder

A ladder result is accepted only when all checks pass:

1. Closed-form matrix value agrees with the independent prime/pole/archimedean assembly.
2. The induced Guinand-Weil function agrees with the zero-side sum plus a rigorous tail.
3. Grid or quadrature refinements do not alter the sign.
4. Any finite-cutoff negative lies below -B_T, not merely below zero.
5. The cutoff-free matrix sign is certified by interval LDL^T or an equivalent enclosure.

Only after this gate should the path be advanced across c=q for successive prime powers.
