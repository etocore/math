# Seven prime harmonics replace the 69-center selector

**One channel per prime suffices to correct any single bad residue of an integer from 0 through 10,920.** The [previous model](Resonance.md) stores one phase center per possible error, including no error. Here the seven periodic responses have multiple lobes. The number of independently specified tests falls from 69 to seven. The number of distinguishable error labels remains 69.

[Exact checker](check_harmonics.py) · [Lean certificates](Harmonics.lean) · [Continuous model](harmonic_flow.py) · [Recorded measurements](harmonic_results.json)

## Where the information comes from

Use the seven rings $P=(3,5,7,11,13,17,19)$, $M=4849845$, $a_p=(M/p)^{-1}\bmod p$. As in the earlier work the input is a vector of sector indices $y_p$ after orientation calibration. Use the centered phase in turns

$$u=\sum_p a_p y_p/p - 5460/M \pmod 1,\qquad z=e^{2\pi i u}.$$

If the only error adds $d$ on ring $q$, CRT gives $u=k/q+\delta\bmod1$, with $k=a_qd\bmod q$ and $\delta=(n-5460+\epsilon)/M$. Here $\epsilon$ is a bias in the shared phase in lattice units. Assume $|\epsilon|\le1540$, so $|\delta|\le7000/M$.

Measure the seven harmonics $z^p$. On the bad ring, multiplication by $q$ cancels the rational offset. On any other ring, $pk/q$ is at least $1/q$ from every integer. Writing $\|\cdot\|$ for distance to the nearest integer, we obtain

$$\|qu\|\le7000q/M,\qquad \|pu\|\ge 1/q-7000p/M\ge8015p/M\quad(p\ne q).$$

The last inequality uses $M/(pq)\ge15015$. On clean input every test is close to zero. Each then requests zero correction. No error locations or candidate messages enter the seven-channel readout.

For example, at $n=5460$ with $+13$ on the 17-ring the shared phase is $8/17$. The 17th harmonic lands exactly at one. Its nearest integer in turns is 8, so the error is $8\cdot8=64\equiv13\bmod17$.

## Exact transfer and in-place repair

Let $b_p$ be the centered residue of $M/p$ modulo $p$, namely $(-1,-1,3,4,4,8,9)$. On a matching harmonic, $k_p=\operatorname{round}(pu)$ satisfies $b_pk_p\equiv d\bmod p$. This is the inverse of the offset multiplication by $a_p$.

The discrete implementation computes $k_p$ by integer division, verifies $|pu-k_p|\le7000p/M$ and subtracts $b_pk_p$ on the corresponding ring. An XOR into a seven-bit register saves the error label before the subtraction. Undo adds it back before undoing the XOR. On promised input the record starts at zero. The map stays invertible for arbitrary initial records. Seven bits are necessary for 69 distinct incoming words with one corrected output. A separate 69-entry bank is unnecessary.

For a continuous version use the earlier cubic switch $S$ from [Resonance](Resonance.md) with the following gains and multipliers. Set $c_p(r)=\cos(2\pi pr/M)$.

$$g_p=S\left(\frac{\Re(z^p)-c_p(7507.5)}{c_p(7000)-c_p(7507.5)}\right),\qquad
C_p=1+g_p\left[z^{-b_p}\exp\left(i(b_p/p)\arg(z^p)\right)-1\right].$$

The bracketed phase removes the small shared drift exactly, since $\arg(z^p)=2\pi(pu-k_p)$ on its active arc. The switch is zero in a neighborhood of the argument cut. The multiplier sends $e^{2\pi i y_p/p}$ to the exact desired phasor.

## A smooth alternative without phase extraction

For each $p$ take $Q=\max(P\setminus\{p\})$ and $\theta=2\pi u$. Define

$$R=\frac{1-\cos(p\theta)}{1-\cos(\pi/Q)},\quad
g_0=\frac1{1+R},\quad g_{j+1}=\frac{g_j^2}{g_j^2+(1-g_j)^2}.$$

The update squares the odds. After five steps $g_5=1/(1+R^{32})$. Use

$$C_p=1+g_5\left[z^{-b_p}\left(1+i\frac{b_p}p\sin(p\theta)\right)-1\right].$$

These are seven **nonlinear** channels with a shared carrier, carrier powers, complex products and five rational stages per channel. The angle function is needed only in the evaluation of sector errors. The output need only land in the correct sector.

**Uniform decision margin.** Put $r=14000/15015$ and $h=\pi/(2Q)$. On a match $\sqrt R\le r/(1-h^2/6)<0.94$ using $\sin h\ge h-h^3/6$. On a mismatch $\sqrt R\ge(2-r)(1-(2h)^2/6)>1.06$ by monotonicity on the folded half-circle. Thus on a match $1-g_5<0.020$ and on a mismatch $g_5<0.024$.

On a match write $x=p\theta-2\pi k_p$, so $|x|<0.173$. Since $|b_p/p|<1/2$, replacing the complex exponential by $1+i(b_p/p)\sin x$ costs at most $|x|^3/12+x^2/8$. Add $2(1-g_5)$ for mixing with the uncorrected ray. On a mismatch the movement away from one is at most $(1+\sqrt{1+1/4})g_5$. Both errors are below 0.052 in complex distance, less than $\sin(\pi/19)$, the shortest distance to a sector boundary. This proves the same shared-bias guarantee as the original bank. It does not cover independent changes to the local input phasors.

## Reversible dynamics and reciprocal feedback

The correction is built into a new time-independent Hamiltonian using the oscillator coordinates of [Aquarius A9](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/FourierRing.lean#L180-L207). The nonlinear interaction is our proposal. For seven input modes with actions $I_p=y_p$ and seven fresh complex output coordinates $v_p=q_p-iP_p$ initially zero, set

$$F_p(I)=\tfrac12 e^{2\pi i I_p/p} C_p(u(I)),\qquad
H=2\sum I_p+\tfrac12\sum|v_p|^2-\Re\sum\overline{v_p}F_p(I).$$

Actions stay constant. The outputs obey $\dot v=i(v-F)$, giving $v(t)=(1-e^{it})F$. At $t=\pi$ the output is $2F$. Inputs keep the error in their actions. Their phases change too. Their angular velocity is $2-\Re(\overline v^{\,T} DF)$ componentwise, where $DF$ is the Jacobian with respect to input actions. Integration gives a phase change of $2\pi-\Re((\pi+2i)\overline F^{\,T}DF)$. Omitting the imaginary contribution gives an incorrect forward-state prediction. Reversing the Hamiltonian flow restores both sides.

This is a timed readout. Discarding the input, resetting the record, or retaining only rounded output labels would lose reversibility. The fresh-output and in-place implementations have separate tests.

## Evidence and limitations

All 10,921 clean words and 742,628 possible single substitutions were evaluated at the analytical endpoint. Error units are fractions of the local sector spacing. A tie at half a sector is a failure.

| Transfer | Wrong words | Worst sector error | First endpoint bias failure |
|---|---:|---:|---:|
| Previous 69-center bank | 0 | < 1e−13 | 1593 |
| Seven-channel exact | 0 | < 1e−13 | 1664 |
| Smooth, no sharpening | 136,122 | 1.74952 | Already fails |
| Smooth, one stage | 23,714 | 1.13987 | Already fails |
| Smooth, two stages | 0 | 0.44567 | Not swept |
| Smooth, three stages | 0 | 0.06499 | 1148 |
| Smooth, four stages | 0 | 0.001389 | 1611 |
| Smooth, five stages | 0 | 0.000837 | 1833 |

The bias experiment moves both endpoints outward by integer lattice steps, testing all error labels at each step. Values beyond the proved 1540 bound are empirical. All three successful main models still have the [two-fault ambiguity](Resonance.md).

Run **python3 check_harmonics.py** for the exhaustive discrete forward and inverse tests and rational bounds. CI also checks seven Lean lemmas on folding, coprimality, separation, rejection, acceptance, magnitude and the odds identity. The analytic arguments here are written proofs. Run **OPENBLAS_NUM_THREADS=1 python3 harmonic_flow.py** with NumPy and SciPy separately for the comparison and continuous integration.

DOP853 integrated each new transfer forward and backward for 75 cases in input action-angle coordinates and four additional Cartesian checks per transfer. The largest reverse discrepancy was below $5.3\times10^{-10}$. The simulation assumes exact initial actions and clean output modes. There is no physical timing, device count, power or performance measurement.

**Why a low-degree linear Fourier sum cannot substitute for this exact transfer.** Consider a univariate trigonometric polynomial giving the same complex correction multiplier on the 3-ring at every promised phase. On 67 of the 69 disjoint error arcs the multiplier must be one, including clean cases. Each arc supplies 10,921 distinct phase points. Subtract one and multiply by $z^D$ for degree $D$. The resulting nonzero polynomial has degree at most $2D$ and at least 731,707 distinct roots, so $D\ge365854$. This is a degree bound, not a term count. It does not constrain approximate sector decisions, rational nonlinearities or multivariate controllers.
