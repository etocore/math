# Stable spectral-chain recovery on separated windows with arbitrary phases

A proof note and a reproducible check · November 25, 2026

The original self-calibrating construction uses low-degree moments and routes position and phase errors into one another. The following extension changes the measurements. It allows arbitrary neighboring phases and known windows of any widths with a positive gap. It requires direct access to polynomially filtered normal **and** complex moments of sufficiently high degree, with error controlled on each filtered reading. [Original proof by the project](https://github.com/etocore/math-dot/blob/f9afec46d0487ed5f5282353832dfabf89d107ad/research/2026-11-25-self-calibrating-spectral-chain.md)

## Theorem and measurement model

Let two known closed intervals of positive width inside $[\eta,1]$, with $\eta>0$, be separated by a positive gap. The chain has $L\ge1$ channels. Its $L+1$ peak positions alternate between these intervals in a known order. Each peak has a phase on the unit circle, shared whenever that peak occurs in consecutive channels. The two positive weights in each channel are independent parameters in $[w,W]$, with $0<w<W<\infty$.

For a channel with positions $x,y$, phases $p,q$ and weights $a,b$, allow direct acquisition of
$$
 B_h=a h(x)+b h(y),\qquad
 C_h=a p\,h(x)/\sqrt{x}+b q\,h(y)/\sqrt{y}
$$
for the prescribed real polynomial $h$. Charge one real reading for $B_h$ and two for $C_h$. The constant kernel returns total mass in the normal reading.

There is a fixed design with **exactly $4L+2$ real readings**. Its forward map has a globally Lipschitz inverse on its image, with a constant independent of chain length. The phases can coincide or be opposite. The polynomial degree can depend on the two intervals, $\eta,w,W$, but is independent of $L$. This is the minimum fixed continuous scalar count on this full-dimensional parameter class. If one instead buys individual raw moments and combines them afterward, their cost and propagated noise require separate accounting.

## Which readings to take

Choose a polynomial $H$ which approximates zero on the lower window and one on the upper window, and whose derivative is small on both. For each window use its own filter, $H$ for the upper and $1-H$ for the lower.

- **First channel.** Take $B_h,C_h$ for each of the two window filters. These are six real readings.
- **Each later channel.** Take $B_h,C_h$ for its outgoing window and take the unfiltered total mass $a+b$. These are four real readings.

This gives $6+4(L-1)=4L+2$. For the lower bound, the model contains an open coordinate patch of dimension $(L+1)+(L+1)+2L=4L+2$. The phase coordinates have local angle charts even at configurations with equal phases. Invariance of domain rules out a continuous injection of that patch into fewer real coordinates.

## An ideal filter gives a simple inverse

First imagine that the window filter is exactly its indicator on the two allowed intervals. An isolated peak of weight $d$, position $z$, and phase $p$ then returns a real and complex pair
$$
 m=d,\qquad c=d p/\sqrt z.
$$
Recover its weight, position and phase by $m,\ (m/|c|)^2,\ c/|c|$. Each peak is directly observed once, at the root or as a later outgoing peak. A later incoming weight is the total mass minus the measured outgoing weight.

Write $F_0$ for these ideal readings, $D$ for maximum parameter difference between two chains (chord distance for phases), and $E_0$ for maximum reading difference (modulus for a complex reading). Then $D\le K E_0$, with $K=\max(2,4/w)$. Indeed $|c|\ge w$ and $m/|c|\le1$. The difference of two such ratios is at most $2E_0/w$, so the squared ratios differ by at most $4E_0/w$. Normalized phases differ by at most $2E_0/w$, and the subtracted weights differ by at most $2E_0$. These bounds do not involve a preceding channel's estimate.

## A finite polynomial preserves stability and exact uniqueness

For each window filter let $e=h-\mathbf1_{\rm window}$ on the two intervals. Require $|e|\le\tau$ and $|e'|\le\tau$ there. The bounds are needed only within each interval, because every labeled peak stays in its specified window.

Write the actual forward map as $F=F_0+R$. Each component of $R$ is zero or a sum of two terms. A term in a real reading has the form $a e(x)$. Its difference between parameter tuples is at most $(1+W)\tau D$. A complex term has the form $a p e(x)/\sqrt{x}$. Varying the weight, phase, filter value and inverse square root in succession bounds its difference by
$$
 \tau D\left((1+2W)/\sqrt\eta+W/(2\eta^{3/2})\right).
$$
Consequently $\|R(\theta)-R(\theta')\|_\infty\le C\tau D$, where
$$
 C=2\max\left(1+W,(1+2W)/\sqrt\eta+W/(2\eta^{3/2})\right).
$$
Subtract this upper bound from the ideal map's lower bound to obtain
$$
 \|F(\theta)-F(\theta')\|_\infty\ \ge\ (K^{-1}-C\tau)D.
$$
Choosing $KC\tau<1$ gives exact injectivity and the promised depth-independent stability. In particular, if the largest data error is $\epsilon$, a nearest admissible data point exists by compactness and gives parameter error at most $2\epsilon/(K^{-1}-C\tau)$. If noise is specified per real quadrature, take $\epsilon$ at most $\sqrt2$ times that bound. The proof controls differences of filter errors, which is essential for exact recovery at a fixed finite degree.

## An explicit polynomial

Affinely map the position variable to $t\in[0,1]$ so the two intervals lie on opposite sides of $1/2$, each at distance at least $\rho>0$ from it. For instance, with gap midpoint $c$ one may take $t=1/2+(z-c)/2$. Set
$$
 H_k(t)=\sum_{j=k+1}^{2k+1}\binom{2k+1}{j}t^j(1-t)^{2k+1-j}.
$$
It has degree $2k+1$, endpoints zero and one, and $H_k(1-t)=1-H_k(t)$. Differentiation telescopes to
$$
 H_k'(t)=(2k+1)\binom{2k}{k}[t(1-t)]^k.
$$
On either side away from the central gap its magnitude is at most $(2k+1)(1-4\rho^2)^k$, which tends to zero. Integrating from the nearer endpoint also bounds the value error there. The fixed affine change of variable contributes only its slope to the derivative in $z$. Therefore a finite $k$ achieves any prescribed $\tau>0$. The binomial polynomial is a standard incomplete-beta identity. [NIST DLMF, §8.17](https://dlmf.nist.gov/8.17)

## A numerical example with a certified margin

Use windows $[0.10,0.39]$ and $[0.61,0.90]$, weight interval $[0.8,11]$, and $t=z$. For degree 511, the maximum filter derivative on the windows occurs at 0.39 and 0.61. The rational expression for this derivative is strictly below $0.000058$. The value error is smaller by integration. With $K=5$ and $C<494$, the inverse Lipschitz constant on the image is below 5.84 for every chain length and every phase configuration in this example.

A separate numerical check used eight 1,200-channel chains per case with up to $10^{-9}$ additive noise in each real reading component. The solver iteratively corrected the ideal inversion by the polynomial leakage. The general theorem above uses nearest admissible data and does not require convergence of this particular numerical implementation.

| Phase arrangement | Largest position error | Largest phase chord error | Largest weight error |
| --- | ---: | ---: | ---: |
| All equal | $4.11\times10^{-9}$ | $1.54\times10^{-9}$ | $1.99\times10^{-9}$ |
| Alternating opposites | $4.03\times10^{-9}$ | $1.46\times10^{-9}$ | $1.99\times10^{-9}$ |
| Independent random angles | $4.36\times10^{-9}$ | $1.52\times10^{-9}$ | $2.00\times10^{-9}$ |

Entries round the observed maxima upward. This establishes a mathematical design under the stated acquisition model. Whether such filtered measurements can be implemented at comparable cost and precision in a given experiment is open here. The study did not establish literature priority.

## Reproduce the numerical check

Run the following Python code with NumPy and SciPy installed. The derivative comparison uses exact rational arithmetic.

```python
from fractions import Fraction
from math import comb, sqrt

import numpy as np
from scipy.special import betainc


# The maximum derivative is attained at the gap-facing endpoint of either window.
k = 255
max_derivative = (2*k + 1) * comb(2*k, k) * (Fraction(39, 100) * Fraction(61, 100))**k
assert max_derivative < Fraction(58, 10**6)
eta, lower_weight, upper_weight = 0.1, 0.8, 11.0
K = max(2, 4 / lower_weight)
C = 2 * max(1 + upper_weight,
            (1 + 2*upper_weight) / sqrt(eta) + upper_weight / (2*eta**1.5))
print("Inverse Lipschitz bound", 1 / (1/K - C*float(max_derivative)))


def leakage(positions):
    # Symmetry lets both tails be evaluated on the low side.
    return betainc(k+1, k+1, np.minimum(positions, 1-positions))


def residual(state):
    positions, phases, incoming, outgoing = state
    incident_amplitudes = incoming * phases[:-1] / np.sqrt(positions[:-1])
    outgoing_amplitudes = outgoing * phases[1:] / np.sqrt(positions[1:])
    tail = leakage(positions)
    mass_error = incoming * tail[:-1] - outgoing * tail[1:]
    amplitude_error = incident_amplitudes * tail[:-1] - outgoing_amplitudes * tail[1:]
    # The other root filter is complementary, so its error is the negative.
    return np.r_[-mass_error[0], mass_error], np.r_[-amplitude_error[0], amplitude_error]


def observe(state):
    positions, phases, incoming, outgoing = state
    ideal_mass = np.r_[incoming[0], outgoing]
    ideal_amplitude = ideal_mass * phases / np.sqrt(positions)
    mass_error, amplitude_error = residual(state)
    return ideal_mass + mass_error, ideal_amplitude + amplitude_error, (incoming + outgoing)[1:]


def invert_ideal(mass, amplitude, totals):
    positions = (mass / np.abs(amplitude))**2
    phases = amplitude / np.abs(amplitude)
    outgoing = mass[1:]
    incoming = np.r_[mass[0], totals - outgoing[1:]]
    return positions, phases, incoming, outgoing


rng = np.random.default_rng(20261125)
length, noise_bound = 1200, 1e-9


def noise(size):
    return rng.uniform(-noise_bound, noise_bound, size)


for mode in ("all equal", "successive opposite", "random"):
    worst = np.zeros(3)
    for _ in range(8):
        positions = rng.uniform(.100001, .389999, length+1)
        positions[1::2] = 1 - positions[1::2]
        initial_phase = np.exp(1j * rng.uniform(-np.pi, np.pi))
        if mode == "all equal":
            phases = np.full(length+1, initial_phase)
        elif mode == "successive opposite":
            phases = (-1.)**np.arange(length+1) * initial_phase
        else:
            phases = np.exp(1j * rng.uniform(-np.pi, np.pi, length+1))
        incoming = rng.uniform(8., 11., length)
        outgoing = rng.uniform(.8, 1.1, length)
        truth = positions, phases, incoming, outgoing
        mass, amplitude, totals = observe(truth)
        mass += noise(mass.size)
        amplitude += noise(amplitude.size) + 1j * noise(amplitude.size)
        totals += noise(totals.size)
        estimate = invert_ideal(mass, amplitude, totals)
        for _ in range(6):
            mass_error, amplitude_error = residual(estimate)
            estimate = invert_ideal(mass - mass_error, amplitude - amplitude_error, totals)
        errors = [np.max(np.abs(a-b)) for a, b in zip(estimate, truth)]
        worst = np.maximum(worst, [errors[0], errors[1], max(errors[2:])])
    assert max(worst) < 2e-8
    print(mode, worst)
```
