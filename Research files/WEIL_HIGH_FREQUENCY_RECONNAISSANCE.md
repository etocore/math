# High-frequency Weil reconnaissance

Frequency center:
    omega = 10000000174992.291016

Finite section:
    box-exponential modes, N = 10, dimension = 21

Smallest observed surrogate value:
    2.64352771611

Location:
    c = 10000000

No negative candidate appeared.

Important limitation:
The archimedean block is replaced here by its high-frequency diagonal
approximation, and the pole block is neglected. This is a fast candidate
filter, not an interval-certified Weil calculation.

Resolution finding:
The packet's natural resolution is approximately 2*pi/log(c), while the
mean zeta-zero gap near omega is approximately 2*pi/log(omega/(2*pi)).
Matching those scales requires approximately

    c >= omega/(2*pi) = 1.591549e+12.

The largest cutoff reached here was 1.000000e+07, so this run remained
roughly 1.592e+05 times below the prime cutoff needed to
resolve individual zeros near omega.

A genuine negative candidate must be rebuilt with:
1. the exact cutoff-free archimedean block;
2. the pole block;
3. arbitrary-precision phase reduction;
4. interval eigenvalue enclosure.
