# How much degree does the wide-window spectral chain need?

November 25, 2026 · Proof note with exact certificates and a numerical replay

For the windows $[0.10,0.39]$ and $[0.61,0.90]$ and independent weights in $[0.8,11]$, **degree eight suffices** for a phase-independent, dimension-minimal chain design with an inverse stability bound independent of chain length. For the earlier, more restrictive requirement that a single filter and its complement approximate flat window indicators, **degree 49 is necessary and sufficient at the published tolerance**. The degree-eight construction uses a different filter for each direction. Its raw-monomial noise gain is large.

The starting points are the project's [quadratic design](https://github.com/etocore/math-dot/blob/a5f7496efd394184fd746225f712eb6778a9d645/research/2026-11-25-quadratic-phase-agnostic-graphs.md) and [filtered-window inverse](https://github.com/etocore/math-dot/blob/a5f7496efd394184fd746225f712eb6778a9d645/research/2026-11-25-filtered-window-inversion-audit.md). The former gives degree two on ordinary edges of sufficiently narrow windows, a possible cubic root on trees, and coefficient noise gain $(1+|\kappa|)^2\le4$ per synthesized quadratic readout. Its stated fourfold bound concerns input to the inverse.

## 1. A one-sided filter of degree eight

Each edge has an incoming pole and phase $(x,p)$, an outgoing pair $(y,q)$ and two independent weights $a,b$. Adjacent edges share a pole and phase. The pole positions alternate between the two windows in known order, and the unit phases are arbitrary. Direct readings with a real filter $h$ give one real number $B_h=a h(x)+b h(y)$ and one complex number $C_h=ap h(x)/\sqrt{x}+bq h(y)/\sqrt{y}$.

Let $r=0.145$ be the incoming window radius, $\kappa$ its center, $D=0.365$ the closest outgoing distance from that center and $N=T_8(D/r)>147443$, with $T_d$ the Chebyshev polynomial of the first kind. Use

$$h_\kappa(z)=T_8((z-\kappa)/r)/N.$$

Both directions work because $T_8$ is even. On the incoming window $|h|\le1/N$ and $|h'|\le64/(rN)$. On the outgoing window $h\ge1$ and $|(\log h)'|\le 8/\sqrt{D^2-r^2}<24$. These follow from the cosine and hyperbolic-cosine representations of $T_d$. The outgoing response may vary substantially. The position estimate can tolerate this variation because the same response multiplies its real mass and its complex amplitude.

On the root edge take $(B_h,C_h)$ in both directions, giving six real readings. On each later edge take the pair targeting its outgoing pole and the total weight $a+b$, giving four. The count $4L+2$ equals the number of free real parameters and is optimal among fixed continuous scalar designs on this full-dimensional class.

### Uniform inverse estimate

For analysis, define an ideal forward map by removing the incoming contribution from each filtered pair while keeping the physical outgoing response $h(y)$. Its isolated readings are

$$m=b h(y),\qquad z=mq/\sqrt y.$$

Recover $y=(m/|z|)^2$, $q=z/|z|$, and $b=m/h(y)$. Each later incoming weight is the total minus its outgoing weight. Every coordinate is accounted for using a bounded number of ideal readings.

Let $E_0$ be the largest difference between two sets of ideal readings, using modulus for complex values. Measure parameter difference by the maximum $d_*$ of position error, phase chord error and absolute weight error **divided by 270**. Because $m,|z|\ge w=0.8$ and $m/|z|\le1$, positions differ by at most $4E_0/w$ and phases by $2E_0/w$. The identity $\log b=\log m-\log h(y)$ and the derivative bound 24 yield

$$|b-b'|\le (W/w)(1+4\cdot24)E_0,\qquad W=11.$$

For an inferred incoming weight add at most $E_0$ from the total. Since $1+(W/w)(1+4\cdot24)<5\cdot270$, this proves $d_*\le5E_0$.

For the actual forward map $F$, the error from the ideal map $F_0$ consists of one term $a h(x)$ or $a p h(x)/\sqrt{x}$ per filtered reading, with zero error on totals. Put $\eta=0.1$. Comparing two parameter tuples, the complex-term difference is at most $\beta d_*$, where

$$\beta=\frac{(270+W)/\sqrt\eta+W/(2\eta^{3/2})+64W/(r\sqrt\eta)}{N}<0.112.$$

The bound follows by varying the weight, phase, inverse square root and filter value in succession. The same bound covers the real term. Thus

$$\|F(\theta)-F(\theta')\|_\infty\ge(1/5-\beta)d_*>0.088d_*\quad\text{for distinct tuples}.$$

This proves global injectivity and a length-independent inverse Lipschitz bound. It bounds position and chord error by less than $11.37$ times the difference of two valid data vectors, and absolute weight error by $270$ times that bound. For arbitrary noisy data, a nearest valid point exists by compactness and adds the usual factor of two. Constants use the specified filter normalization and absolute errors on the directly acquired readings. This is a different, looser stability guarantee than the roughly $5.84$ unweighted bound for the earlier flat design.

### Cost if the filter is synthesized

All eight roots of $h_\kappa$ are positive. The coefficients in the raw monomial basis alternate in sign, so the worst-case per-quadrature noise gain is exactly $|h_\kappa(-1)|$. It is approximately **24,955** for center $0.245$ and **394,379** for center $0.755$. Scaling a filter changes both this number and its signal amplitude. These figures use normalization to unit response at the nearest outgoing point. A fixed raw moment acquisition model and a direct filtered acquisition model have different conditioning.

## 2. Sharp degrees for the earlier flat-window certificate

Ask for a single polynomial $P$ satisfying $|P|\le\tau$ on the left band, $|1-P|\le\tau$ on the right band and $|P'|\le\tau$ on both. Write $u=z-1/2$, $a=0.11$ and $b=0.40$, so the two bands become $[-b,-a]$ and $[a,b]$.

Symmetrize $P$ with its reflected complement. This preserves all three bounds and makes $P-1/2$ odd in $u$. Thus any degree at most $2j+2$ gives a derivative of the form $Q(u^2)$ with $\deg Q\le j$. On $[a^2,b^2]$ this polynomial has magnitude at most $\tau$. Chebyshev's exterior extremal property bounds its magnitude in the gap by $\tau T_j((b^2+a^2-2u^2)/(b^2-a^2))$. Define

$$I_j=\int_{-a}^{a} T_j\!\left(\frac{b^2+a^2-2u^2}{b^2-a^2}\right)\,du.$$

The filter must rise by at least $1-2\tau$ across the gap. Integration gives the necessary bound $\tau\ge 1/(I_j+2)$ for **every** degree at most $2j+2$.

Conversely use the integrand divided by $I_j$ as the derivative of $P$, with $P(-a)=0$ in centered coordinates. Then $P(a)=1$ and $|P'|\le1/I_j$ on either band. Integrating from the inner endpoint bounds the value error by $(b-a)/I_j\le1/I_j$. This gives a degree $2j+1$ construction. The rational integrals are computed exactly by the three-term recurrence in the replay.

| Requirement on the original flat design | Lower-degree obstruction | First certified degree | Why it succeeds |
| --- | --- | ---: | --- |
| Strictly positive margin in the original sufficient test, $\tau<1/(5\cdot156\sqrt{10})$ | Degree at most 40 requires $\tau\ge0.00053541$ | **41** | $1/I_{20}<0.00031206$ |
| Published value and slope tolerance $\tau=0.000058$ | Degree at most 48 requires $\tau\ge0.00006120$ | **49** | $1/I_{24}<0.00003551$ |

The first row fixes the constants of the earlier proof. Both lower bounds allow arbitrary real coefficients. Neither excludes a lower degree for other reconstruction measurements or for a sharper inverse analysis. Degree zero fails universally in the specified polynomial-moment model because constant kernels provide only a real total and a complex total per edge, fewer than $4L+2$ independent real coordinates. The exact minimum for unrestricted designs on this example remains between one and eight.

## 3. A raw-noise lower bound independent of degree

On the same windows, any flat filter at the published tolerance has raw monomial coefficient norm **greater than 73**. Write $l=0.39$, $s=0.61$ and apply the linear functional

$$J(P)=P(s)-P(l)-\tfrac{s-l}{2}[P'(s)+P'(l)].$$

The plateau requirements imply $J(P)\ge1-(2+s-l)\tau$. On monomials, the largest $|J(z^n)|$ is $0.0136965224$ at $n=6$. This is a finite rational check through $n=31$. For $n\ge32$, an upper bound is $2s^{32}+(s-l)32s^{31}<0.000002$, since both sequences used in the bound are decreasing. Hence $\sum|c_n|\ge[1-2.22\tau]/0.0136965224>73$ for $P(z)=\sum c_n z^n$. The obstruction applies at every polynomial degree to this specific flat-filter task. It explains why the quadratic note's fourfold guarantee cannot be carried over to that target.

## Reproducibility and prior work

The program below checks the stated degree obstructions, sufficient bounds and raw-noise lower bound with rational arithmetic. It also reconstructs 24 synthetic chains of 1,200 channels from the degree-eight readings, eight per phase arrangement. With independent additive perturbations bounded by $10^{-9}$ per real component, the largest position, phase-chord and weight errors across all runs were below $2.39\times10^{-9}$, $1.20\times10^{-9}$ and $4.59\times10^{-8}$ respectively. The numerical solver iterates a correction to the ideal inverse. The global inequality above establishes the theorem independently of this solver or these draws.

Chebyshev growth outside an interval is classical. Best uniform approximation of a sign function on separated intervals is also established. The exact degree calculations here impose a derivative tolerance as well, and the one-sided spectral construction retains the outgoing amplitude in the ideal inverse. No literature-priority claim is made. [Exterior growth theorem](https://www.math.auckland.ac.nz/~waldron/Preprints/Extremal-growth/BosMauWaldron1.pdf) · [Eremenko and Yuditskii](https://arxiv.org/abs/math/0604324)

### Run the check with Python and NumPy


```python
from fractions import Fraction as F

import numpy as np
from numpy.polynomial.chebyshev import chebval


def chebyshev(degree, z):
    prev, current = F(1), z
    for _ in range(1, degree):
        prev, current = current, 2*z*current-prev
    return current if degree else prev


radius, distance = F(29, 200), F(73, 200)
normalizer = chebyshev(8, distance/radius)
assert normalizer > 147443
assert 8**2 < 24**2 * (distance**2 - radius**2)
weight_scale = 270
K = 5
assert 1 + F(55, 4)*(1+4*24) < K * weight_scale
assert F(3163, 1000)**2 > 10
leak_bound = F(3163, 1000) * (weight_scale + 11 + 55 + 11*64/radius) / normalizer
assert leak_bound < F(112, 1000)
for center in [F(49, 200), F(151, 200)]:
    gain = chebyshev(8, (1+center)/radius)/normalizer
    print("Raw monomial gain", float(gain))


def gap_integral(m):
    a, b = F(11, 100), F(2, 5)
    constant, slope = (b*b+a*a)/(b*b-a*a), -2/(b*b-a*a)
    prev, current = [F(1)], [constant, slope]
    for _ in range(1, m):
        next_poly = [F(0)] * (len(current)+1)
        for j, coef in enumerate(current):
            next_poly[j] += 2*constant*coef
            next_poly[j+1] += 2*slope*coef
        for j, coef in enumerate(prev):
            next_poly[j] -= coef
        prev, current = current, next_poly
    return 2*sum(v*a**(2*j+1)/(2*j+1) for j, v in enumerate(current))


# The old sufficient threshold is 1/(5*C), with C=156*sqrt(10).
# 493 < C < 494. Both comparisons use safety on the required side.
assert 493**2 < 156**2 * 10 < 494**2
assert 1/(gap_integral(19)+2) > F(1, 5*493)
assert 1/gap_integral(20) < F(1, 5*494)
tau = F(58, 10**6)
assert 1/(gap_integral(23)+2) > tau > 1/gap_integral(24)
for m in [19, 20, 23, 24]:
    print("m, gap integral", m, float(gap_integral(m)))


left, right = F(39, 100), F(61, 100)
half_gap = (right-left)/2
functional = [F(0)] + [
    right**n-left**n-half_gap*n*(right**(n-1)+left**(n-1))
    for n in range(1, 32)
]
max_test = max(map(abs, functional))
assert max_test == abs(functional[6]) == F(136965224, 10**10)
# For n >= 32 both right**n and n*right**(n-1) are decreasing.
assert 2*right**32 + 2*half_gap*32*right**31 < max_test
gain_floor = (1-(2+2*half_gap)*tau)/max_test
assert gain_floor > 73
print("Flat-filter raw noise gain lower bound", float(gain_floor))


def run_chains():
    rng = np.random.default_rng(20261125)
    n, noise = 1200, 1e-9
    coeff = [0]*8 + [1]

    def gate(pos, center):
        return chebval((pos-center)/float(radius), coeff)/float(normalizer)

    center = np.where(np.arange(n+1) % 2 == 0, .245, .755)
    # Each pole has one readout pair, gated around its other endpoint.
    opposite_center = np.r_[center[1], center[:-1]]

    def incoming_error(state):
        pos, phase, a, b = state
        contaminating_mass = np.r_[b[0], a]
        other_pos = np.r_[pos[1], pos[:-1]]
        other_phase = np.r_[phase[1], phase[:-1]]
        residual = contaminating_mass*gate(other_pos, opposite_center)
        return residual, residual*other_phase/np.sqrt(other_pos)

    def ideal_inverse(mass, z, totals):
        pos = (mass/np.abs(z))**2
        phase = z/np.abs(z)
        weights = mass/gate(pos, opposite_center)
        return pos, phase, np.r_[weights[0], totals-weights[2:]], weights[1:]

    def perturb():
        return rng.uniform(-noise, noise, n+1)

    for arrangement in ["equal", "opposite", "random"]:
        maxima = np.zeros(3)
        for _ in range(8):
            pos = center+rng.uniform(-.144999, .144999, n+1)
            phase = np.ones(n+1, dtype=complex)*np.exp(1j*rng.uniform(-np.pi, np.pi))
            if arrangement == "opposite":
                phase[1::2] *= -1
            elif arrangement == "random":
                phase = np.exp(1j*rng.uniform(-np.pi, np.pi, n+1))
            a, b = rng.uniform(8, 11, n), rng.uniform(.8, 1.1, n)
            truth = pos, phase, a, b
            ideal_mass = np.r_[a[0], b]*gate(pos, opposite_center)
            dm, dz = incoming_error(truth)
            mass = ideal_mass+dm+perturb()
            z = ideal_mass*phase/np.sqrt(pos)+dz+perturb()+1j*perturb()
            totals = (a+b)[1:]+rng.uniform(-noise, noise, n-1)
            est = ideal_inverse(mass, z, totals)
            for _ in range(12):
                dm, dz = incoming_error(est)
                est = ideal_inverse(mass-dm, z-dz, totals)
            error = [np.max(np.abs(i-j)) for i, j in zip(truth, est)]
            maxima = np.maximum(maxima, [error[0], error[1], max(error[2:])])
        print(arrangement, "max position, phase, weight errors", maxima)


if __name__ == "__main__":
    run_chains()
```
