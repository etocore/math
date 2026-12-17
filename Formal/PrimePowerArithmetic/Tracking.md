# A reversible exchange in a moving reference frame

**A matched reference can reject frequency changes throughout an exchange.** In this classical model the reference follows the local phase continuously. The interaction uses relative position and momentum, so it never has to measure the frequency or keep a history. A closed path produces the swap. The environmental oscillator and its reference both finish where they would have been under free motion.

This is a new Hamiltonian designed to implement the [Aquarius exchange endpoint](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L182-L227) in the [nine-ring schedule](LocalChain.md). It needs a matched, energized reference for each independently drifting link, reciprocal access to both quadratures, nonlinear control of the difference mode and an accurate pulse clock. It has no hardware validation.

[Previous controller under drift](drift_control.py) · [Cartesian equations](tracking_flow.py) · [Nine rings](tracking_chain.py) · [Exact checks](check_tracking.py) · [Lean identities](Tracking.lean)

## What failed in the previous design

[Calibration](Calibration.md) assumed a constant frequency during acquisition, exchange and cleanup. Test a gate of duration 3 with angular frequency $5.3+a\sin(2\pi t)$, where $t$ runs from zero to one. The net free rotation remains the same for every $a$. The first sensing window still measures the correct average over that window. The average no longer describes the rest of the gate.

| Modulation amplitude | Previous compact sensor, swap error | Previous meter residue | Matched reference, eight loops, swap error |
|---:|---:|---:|---:|
| 0 | 9.27e−14 | 7.55e−15 | 2.62e−13 |
| 0.0053 | 1.49e−4 | 2.71e−3 | 2.62e−13 |
| 0.053 | 1.52e−3 | 0.0271 | 2.65e−13 |
| 0.53 | 0.0181 | 0.271 | 2.60e−13 |
| 2 | 0.0629 | 1.02 | 2.63e−13 |

Entries are maximum absolute coordinate errors on the same initial carrier and environmental coordinates. The new model changes both resources and equations. It has an extra reference and equal free carrier frequencies. This comparison tests sensitivity to drift. It gives no hardware speed or energy comparison. See the [baseline data](drift_control.json) and [Cartesian results](tracking_ode.json).

## 1. The interaction sees only relative motion

Let $(q_1,p_1),(q_2,p_2)$ be the carriers. Their sum and difference mode actions are

$$I=\frac{(q_1+q_2)^2+(p_1+p_2)^2}{4},\qquad J=\frac{(q_1-q_2)^2+(p_1-p_2)^2}{4}.$$

Write the environmental oscillator as $(X,Y)$ and the pilot as $(U,V)$ with radius $\rho>0$. Use the pilot direction to define coordinates

$$u=\frac{UX+VY}{\rho},\quad v=\frac{UY-VX}{\rho},\quad
\beta=\operatorname{atan2}(-V,U),\quad N=\frac{X^2+Y^2+U^2+V^2}{2}.$$

These are canonical pairs $(u,v),(\beta,N)$. In polar action coordinates, the relative angle is the difference of the two clockwise angles. Substituting that difference in the symplectic form gives $du\wedge dv+d\beta\wedge dN$. The dot product and determinant in the formulas work even when the environment starts at rest. The interaction never evaluates an angle.

Take the free angular rates to be $\omega_b(t),\omega_r(t)$ in radians per physical time unit. Define $\delta=3(\omega_b-\omega_r)$ and $B=(u^2+v^2)/2$. With clock position $s$ and momentum $L$, the Hamiltonian for one loop is

$$H=L+2\pi(I+J)+3\omega_r(t)N+\delta(t)B+
A(J)(x'(s)v-y'(s)u).$$

Primes on the path refer to the normalized clock, which advances at unit speed. The two rates appear only in the free terms. They are prescribed functions of external time, independent of the pulse clock. The model does not account for a physical source of that modulation. The pulse has no input giving either rate.

Hamilton's equations give

$$\dot u=\delta v+A x',\quad \dot v=-\delta u+A y',\quad
\dot\beta=3\omega_r,\quad \dot N=0,\quad
\dot L=-A(x''v-y''u).$$

The pilot receives a radial force $-A(x'u+y'v)/\rho$ in addition to free rotation. Removing this recoil would invalidate the action balance. In particular $\dot B=A(x'u+y'v)$.

## 2. Make the path perform the exchange

Split the gate into $m$ equal loops indexed from $j=0$. Set $\ell=ms-j$ on loop $j$, taking $s=0$ at the gate entrance. For orientation $\sigma=\pm1$ choose

$$Z=x+iy=\frac{1}{\sqrt{380}}\sum_{k=1}^4 c_k e^{-2\pi i\sigma k\ell},
\qquad (c_1,c_2,c_3,c_4)=(1,-6,9,-4).$$

Both $Z$ and $Z'$ vanish at the boundaries since $\sum c_k=\sum k c_k=0$. Thus changing orientation or amplitude there creates no impulse. Orthogonality gives $\oint x\,dy=-\sigma\pi$ from $\sum k c_k^2=380$, counting signed area even where the path crosses itself. Its mean square radius is $134/380$. Its first two time moments vanish because there is no constant term and $\sum c_k/k=0$.

| Loops | Orientations | Squared amplitude |
|---:|---|---|
| 1 | $+$ | $1+J$ |
| 2 | $+,-$ | $4+\sigma J/2$ |
| $4r$ | $+,-,-,+$ repeated $r$ times | $4+\sigma J/(4r)$ |

Both carrier actions are constant. With matched rates, **any integrable common frequency profile** drops out of the relative equations. On each loop $(u,v)=(u_0,v_0)+A(x,y)$. The relative state returns and so does the pilot radius by conservation of $N$. Both physical oscillators acquire exactly their free forward phase. The contribution to the difference-mode angle beyond its base rotation is

$$\Delta\theta=\frac{dA}{dJ}\int(x'v-y'u)\,ds=
-\frac{d(A^2)}{dJ}\oint x\,dy=\frac{\pi}{m}.$$

The sum mode rotates by $2\pi$ and the difference mode by $3\pi$ over the gate. This swaps both positions and both momenta. Integrating the clock equation by parts gives

$$\Delta L=A\int(x'\dot v-y'\dot u)\,ds=-\int\delta \dot B\,ds.$$

Hence the clock momentum returns under common drift and the clock position advances by one. A second positive gate can use a different matched frequency history and still undo the data exchange. The oscillators and elapsed time continue forward.

**Validity of the coordinates.** The clean nine-ring schedule swaps a carrier of magnitude at most $9/2$ with a blank neighbor, so $J\le81/16$. Use $J<7$, initial environmental radius at most 1 and initial pilot radius 5. Then $A^2\le8$ and $|Z|\le20/\sqrt{380}$. The environmental radius is below $1+20\sqrt{8/380}<4$, so $\rho^2>25-16=9$. This costs an initial pilot action of 12.5 per link. In the mismatch runs, integration by parts against the free rotation bounds the driven displacement by $\max A\max |Z|(1+\int|\delta|)$ since every loop closes. The chain checks that bound on every active gate.

## 3. What survives frequency mismatch

![One closed oscillator path and carrier sensitivity at one, two and three cycles per gate](tracking.svg)

Set $\delta=\epsilon d(s)$. Use $z=(x,y)$ and let $w_0$ denote the initial relative vector. At zero mismatch $w=w_0+Az$. The first variation of $\dot w$ is $d(s)(v,-u)$. After subtracting free motion, the endpoint variation depends on the integrals of $d A z$. The angle derivative, integrating by parts on each loop, is

$$\left.\frac{d\theta}{d\epsilon}\right|_0=
\sum_j \frac{dA_j}{dJ}\int_j d(s)\,z\cdot(w_0+A_jz)\,ds.$$

* **Constant and linear mismatch.** Both moments of $Z$ vanish, so the relative endpoint agrees with free motion to first order and the term involving $w_0$ drops out. The remaining integral is weighted by $A_j\,dA_j/dJ=\sigma_j/(2m)$. Since $|Z|^2$ is symmetric around each midpoint, two opposite signs cancel constant error and the four signs also cancel a linear trend. Their signed zeroth and first moments are zero.
* **Clock limitation.** For physical rate difference $\epsilon(2s-1)$ the clock derivative is $6\int(B-B_0)\,ds=402/95$ for every balanced sequence. Extra repeats cannot cancel it. At amplitude 0.01 the eight-loop carrier error was $2.06\times10^{-8}$ but the clock momentum shifted by 0.0423.
* **Periodic mismatch.** For $r$ identical four-loop blocks the unperturbed kernels multiplying $d$ in the relative, angular and clock variations repeat every $1/r$. For integer frequency $n$ cycles per gate, the sum of the $r$ phase factors $\sum_{k=0}^{r-1}e^{2\pi i nk/r}$ vanishes whenever $r$ does not divide $n$. Thus the first-order effects cancel for every phase of those harmonics. Multiples of $r$ have no such guarantee. A small value at one phase can still occur, as at four loops and two cosine cycles. This statement concerns first derivatives, with no guarantee of exact cancellation at finite amplitude.

Increasing $m$ in a fixed duration increases path velocities proportionally to $m$ and accelerations to $m^2$. The model assigns no bandwidth or force ceiling. The result depends on exact timing. Related geometric paths and robustness to detuning have precedent in [Leung et al., Physical Review Letters 120, 020501](https://doi.org/10.1103/PhysRevLett.120.020501). No historical priority is claimed.

## 4. Evidence from the full equations and the nine-ring schedule

The Cartesian integration uses all ten coordinates, including both pilot components and both clock variables. Its 29 matched trials include the five sinusoidal tests above plus six randomized inputs each under a constant rate, a ramp, rapid oscillations and a smooth step. Maximum absolute errors for eight loops were $5.10\times10^{-13}$ on the swap, $1.04\times10^{-12}$ on the environment, $1.08\times10^{-12}$ on the reference and $4.41\times10^{-10}$ on the clock. These are solver residuals. With the interaction disabled, the carrier map became the identity with a swap error of 0.85. With the interaction on, two successive gates using different histories and different total phases restored the data to $6.13\times10^{-13}$.

The [chain simulation](tracking_chain.py) integrates a reduced linear response on the basis of initial $u$, initial $v$ and drive amplitude, then applies the matrices with the actual carrier action on every exchange. It factors out common rotation exactly. The maximum difference from the Cartesian endpoint on the comparison seed over 38 settings was $7.08\times10^{-10}$. The chain is a sequence of ideal scheduled gates with the previous load, mark and repair maps. It does not simulate a physical network of triggers.

Each setting tests all 6,007 patterns of up to two substituted residues at the three messages 0, 5,460 and 10,920. This samples three of the 10,921 possible messages. Each example uses 68 operations forward and 68 in reverse order, with 32 positive exchanges per pass. Eight local oscillator pairs persist across both passes. The same mismatch waveform repeats every slot on each link. The initial relative phases differ by link. The decoder keeps the error record until undo. Removing the frequency register does not remove this logical record.

**Wrong repaired words out of 18,021** at physical mismatch amplitude 0.01. A word fails if any ring misses its target by at least half a sector. The ramp ranges from −0.01 to +0.01. The last four columns vary phase and cycle count.

| Loops | Constant | Ramp | Sine 1 | Cosine 1 | Cosine 2 | Cosine 3 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 17,846 | 0 | 0 | 17,606 | 16,183 | 15,102 |
| 2 | 0 | 13,735 | 16,886 | 0 | 0 | 0 |
| 4 | 0 | 0 | 0 | 9,707 | 0 | 8,109 |
| 8 | 0 | 0 | 0 | 0 | 2,668 | 0 |
| 12 | 0 | 0 | 0 | 0 | 0 | 809 |

With matched references the 4-, 8- and 12-loop designs each repaired all 18,021 inputs, retained the intended record, restored every received word and cleared the record on undo. All reported matched residuals were below $10^{-8}$. The environmental and pilot residuals are distances from **free forward evolution**. The clock metric is the largest accumulated momentum change on any link.

**Why the zeros need caution.** A correct discrete answer can hide a continuous error. With eight loops under the ramp all repairs succeeded but after undo the clock momentum residual reached 0.339. With four loops under the first cosine the inverse arithmetic restored the received words despite 9,707 wrong repairs. The record residual reached 28 sectors. Reversing a sequence of ideal involutions is only a logical inverse while the exchanges implement those involutions. See the [complete results](tracking_results.json).

## 5. A necessary condition for arbitrary drift

Consider a smooth Hamiltonian $H_0(t,z)+\omega(t)N(z)$ with controls independent of the unknown history. Suppose that for every allowed input and every small localized variation of the profile, the **entire** endpoint is a fixed logical map followed by free $N$ flow for time $\int\omega$. Assume the fixed map preserves $N$ on the input slice, as a clean gate does here. Include all work coordinates in this hypothesis.

Let $W$ be a variation along the input slice and $V$ the response to changing $\omega$ by $\epsilon h$, with $V(0)=0$. For the canonical form $\Omega=\sum dq\wedge dp$, the homogeneous terms in the variational equations cancel, leaving

$$\frac{d}{dt}\Omega(W,V)=-h(t)\,dN(W(t)).$$

The endpoint hypothesis gives $\Omega(W(1),V(1))=-dN(W(0))\int h$. Subtraction and arbitrary smooth localized $h$ imply $dN(W(t))=dN(W(0))$ throughout. On a connected input slice the excess $N(z_t)-N(z_0)$ must therefore be independent of the input at each instant.

For a single oscillator with action $N=(X^2+Y^2)/2$, suppose all starting points in a disk around rest are allowed with other inputs fixed. The common excess is nonnegative by considering the center. The boundary circle can never reach zero, so its projected winding stays one by continuity from the identity. Its image must surround a zero attained inside the disk, which forces the excess to be zero. This applies separately to each independently perturbed oscillator admitting that input disk.

This explains the role of the matched pilot. A shared perturbation couples to total action, which stays fixed while the two individual actions change. An arbitrary independent perturbation of the environmental rate would require the environmental action itself to stay fixed under the stated clean-endpoint hypothesis. This particular drive changes that action, by over 2.5 in a matched example. The argument leaves room for other gates that conserve the independently perturbed action, restricted drift classes or a weaker endpoint requirement.

## 6. Reproduction

From this directory, use Python with NumPy and SciPy for the numerical experiments. The archived run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Floating-point roundoff may vary.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 drift_control.py > drift_control.json
python3 tracking_flow.py > tracking_ode.json
python3 tracking_chain.py > tracking_results.json
python3 tracking_plot.py
python3 check_tracking.py
python3 verify.py
~~~

The final command also needs the pinned Lean toolchain. The offline check reads the path constants and verifies rational identities and regressions in the archived results. CI does not rerun SciPy. Lean checks ten integer identities used in the derivation. The Hamiltonian analysis, sensitivity result and winding argument above are written proofs.

The next physical test would fix maximum drive, slew rate and reference action, then compare pulse durations and sweep mismatch frequencies **between** integer harmonics. The current model covers a common scalar angular rate multiplying a fixed normalized action. Independent damping, changing spring stiffness with fixed mass, clock jitter and the cost of generating these couplings remain open.
