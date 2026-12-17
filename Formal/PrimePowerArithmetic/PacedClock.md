# Can the clock drive a reversible exchange and still come back clean?

**Yes, in an ideal Hamiltonian model.** Make the clock spend more time on the positive part of a drive than on its negative part. The difference accumulates exactly half a turn of extra rotation. That swaps two carriers. The clock advances one unit in one unit of elapsed time and recovers its initial momentum. The two environmental oscillators finish at their independent free positions and momenta.

The new design changes the coupling. It preserves the two oscillator actions separately, even from rest. It needs no frequency estimate. A fixed timing waveform also works, so this result establishes drift rejection through the choice of interaction. A claim of active self-calibration would require further evidence.

[Clock equations](paced_flow.py) · [Full integration](paced_results.json) · [Nine-ring schedule](clock_chain.py) · [Chain results](clock_results.json) · [Gain sweep](clock_gain.json) · [Lean identities](PacedClock.lean)

![The extra angle ends at one half turn with pacing and at zero for uniform speed. A direct swap misses fewer repairs over the plotted gain range.](paced.svg)

The left panel uses the comparison seed and plots against clock position. The two curves end after the same elapsed time. The right panel shows systematic gain errors in the forward calculation. Lines connect sampled settings.

## 1. Why the old loop left momentum behind

In [Tracking](Tracking.md), the clock momentum obeys $\Delta L=-\int_0^1\delta(t)\dot B(t)\,dt$, where $B$ is the environmental action and $\delta$ the normalized differential rate. The drive is a closed displacement when the oscillators are matched. For physical rate error $\epsilon(2t-1)$ and physical duration 3, differentiation at zero mismatch gives

$$\left.\frac{d\Delta L}{d\epsilon}\right|_0
=6\int_0^1 (B_{\rm matched}(t)-B_{\rm initial})\,dt.$$

If the oscillator starts at rest, this is strictly positive for every continuous path that excites it. Reorienting or reordering those displacements cannot remove the term. The previous balanced design gave $402/95$ per unit of slope amplitude. At 0.01 it left 0.0423 on one gate and up to 0.339 per link after repair and undo. This obstruction applies to that displacement mechanism with externally imposed rates.

We tested two ways around it. Section 2 preserves the separate actions and uses the clock to generate the exchange. Section 5 keeps an actual transfer of action, with a narrower operating range.

## 2. A clock that supplies the half turn

Write $q_i,p_i$ for the carrier coordinates. As in Tracking, the sum and difference mode actions are

$$I=\frac{(q_1+q_2)^2+(p_1+p_2)^2}{4},\qquad
J=\frac{(q_1-q_2)^2+(p_1-p_2)^2}{4}.$$

For the environmental and pilot oscillators use $B=(X^2+Y^2)/2$ and $P=(U^2+V^2)/2$. Let $(s,L)$ be a canonical clock with $s$ starting at zero and $L$ arbitrary. A dot denotes derivative with respect to normalized elapsed time $t$. Use the on-site actions to select a waveform through $\alpha=0.37(B-P)$.

$$u(s)=\frac{\cos(2\pi s)-\cos(4\pi s)}{\sqrt{2}},\quad
v(s)=\frac{\cos(6\pi s)-\cos(8\pi s)}{\sqrt{2}},\quad
f=u\cos\alpha+v\sin\alpha.$$

Set $h=1+\eta f$, with $\eta=1/3$ and $g=6\pi$. The Hamiltonian is

$$H=2\pi(I+J)+3\omega_b(t)B+3\omega_r(t)P+\frac{L}{h(s,\alpha)}+gJf(s,\alpha).$$

This is a proposed replacement for the [Aquarius carrier exchange](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L182-L227) in the [local repair schedule](LocalChain.md). It uses direct access to the difference mode, an action-dependent waveform and a canonical clock with a variable rate. These are new modeling assumptions.

**Clock and data.** The four actions commute and are separately constant. In particular $\alpha$ stays fixed for any two integrable external angular-rate histories. Orthogonality gives

$$\int_0^1 f\,ds=0,\qquad \int_0^1 f^2\,ds=\tfrac12,\qquad
\int_0^1 f_\alpha\,ds=\int_0^1 ff_\alpha\,ds=0.$$

Both $f$ and $f_s$ vanish at each boundary. Since $|f|\le 2$, the clock has $1/3\le h\le5/3$ and advances monotonically by $\dot s=1/h$. The elapsed duration is $\int_0^1 h\,ds=1$. The sum mode rotates by $2\pi$. In the difference mode the extra angle is

$$\Delta\theta=g\int_0^1 f\,dt=g\int_0^1 f(1+\eta f)\,ds
=\frac{g\eta}{2}=\pi.$$

The sum stays fixed while the difference reverses, swapping positions and momenta. Setting $\eta=0$ at fixed $g$ makes the angle vanish. The effect comes from the unequal time spent on the two parts of the waveform.

**Clock recoil.** The internal term $L/h+gJf$ is conserved since it has no explicit time dependence and commutes with the external terms. Hence $L=h(L_0-gJf)$ and $L(1)=L_0$. There is no reset operation. The momentum can be large in the middle of the gate.

**Oscillator recoil.** Put $D=gJ-\eta L/h^2$. The two additional angular speeds are $+0.37 Df_\alpha$ and $-0.37 Df_\alpha$. Substituting the expression for $L$ gives

$$\int_0^1 D f_\alpha\,dt
=\int_0^1(gJ-\eta L_0+2\eta gJf)f_\alpha\,ds=0.$$

Thus the oscillators end on their free trajectories even though they can depart from them during the gate. At zero radius the Cartesian equations preserve zero without requiring an angle. This construction respects the independent-action condition in [Tracking, section 5](Tracking.md#5-a-necessary-condition-for-arbitrary-drift).

A second positive exchange restores the carriers. Time and the free environmental phases continue forward. This is a reversible logical gate with clean workspace relative to free evolution. It does not reverse the external sources of the rates.

## 3. Tests that separate the claims

The [Cartesian simulation](paced_flow.py) integrates all ten coordinates and four independent free comparison coordinates. It stops on the clock crossing, allowing the elapsed duration to be measured. The two external rates include different offsets, trends, frequencies and a chirp. The 21 initial states include zero amplitude on either or both oscillators and nonzero initial clock momentum.

| Check | Absolute error or departure |
|---|---:|
| Largest carrier endpoint error across 21 cases | 1.11e−12 |
| Largest bath and pilot departures at the endpoint | 3.87e−12 and 2.30e−11 |
| Largest clock momentum error | 1.79e−11 |
| Largest elapsed duration error | 3.29e−14 |
| Example peak departures during one exchange, bath and pilot | 0.157 and 0.960 |
| Example peak change in clock momentum | 8.72 |
| After 64 consecutive positive gates, carrier and momentum errors | 8.77e−12 and 4.60e−11 |

These are integration residuals, with the small endpoint values rounded up. The 64-gate experiment uses one pair and one continuous external history. It is separate from the scheduled chain test.

| Perturbation on the comparison seed | Result |
|---|---|
| Uniform clock, same carrier waveform | Identity to 2.21e−13. Swap error 0.85 |
| Remove the carrier drive, keep the paced clock | Identity to 1.91e−13 |
| Remove dependence on $B-P$, keeping $f=u$ | Swap error 5.15e−14 |
| Raise $g$ or $\eta$ by 1% independently | Swap error 0.0135. Clock momentum still returns within 1.30e−12 |
| Raise $\eta$ by 1% and divide $g$ by the same factor | Swap error 2.31e−13. This is an imposed reciprocal correction |
| Add $0.05(1+0.5\sin(6\pi t))X^2/2$ to the bath and its free copy | Swap error 0.000215 and clock momentum error 0.00260 |

The last control changes the spring term separately from the momentum term. It breaks conservation of $B$. Independent changes of angular rate multiplying a fixed normalized action are much less general than arbitrary physical resonator disturbances. Damping, clock noise and fluctuating gains are also outside the exact result.

## 4. Can a simpler exchange do the same job?

Yes. For the carrier vector $a=(q_1+ip_1,q_2+ip_2)^T/\sqrt{2}$, a direct interaction $\pi\sin^2(\pi s)a^\dagger\sigma_x a$ with common rotation $3\pi/2$ and a uniform clock gives the swap. The phase from the common rotation is $i$ and the integrated mixing gives $-i\sigma_x$. The oscillator pair evolves freely.

We also implemented a control that has genuine phase recoil with a uniform clock. Each half uses $2\pi\sin^2(2\pi s)a^\dagger M_j a$, where $M_j=\cos(\alpha+j\pi/2)\sigma_z+\sin(\alpha+j\pi/2)\sigma_y$ for $j=0,1$ and the $\sigma$ matrices are the Pauli matrices. Each pulse has area $\pi/2$. The product $(-iM_1)(-iM_0)=-i\sigma_x$ is independent of $\alpha$. For the unitary propagator $W$ of the carrier matrix $K$, differentiating $iW^\dagger\partial_\alpha W$ in time gives $W^\dagger(\partial_\alpha K)W$. The zero endpoint derivative therefore cancels both integrated phase kicks. Clock momentum returns on each pulse since its fixed generator is conserved and the pulse vanishes at both ends.

The [two-axis experiment](axis_flow.py) passed 16 cases with peak endpoint errors below $8\times10^{-12}$. Changing the second pulse area by 1% disturbed the carriers, bath and pilot despite a clean clock. The direct and fixed-axis controls also passed. See [control results](axis_results.json). The paced construction shows a mechanism for clock participation. There is no demonstrated efficiency or robustness advantage over direct mixing.

## 5. An alternative that still exchanges action with the environment

The [action-angle model](clock_flow.py) starts the bath at radius 1 and the pilot at radius 5. Take the relative clockwise phase $\phi=\theta_b-\theta_r$, conjugate to $B$ at fixed total action $B+P$. Keep the free terms of the previous design including $L$ and set

$$V=A(J)(x'B-y'F(\phi)),\quad A=\sqrt{1+J},\quad k=12,\quad z=2\pi ks,$$
$$x=(\sin z-\tfrac12\sin 2z)/2,\qquad y=(\cos z-\cos 2z)/k.$$

Use the signed angle on $|\phi|\le2.60$. Outside this arc a periodic twice continuously differentiable extension tapers to zero at $\pm\pi$. This matters because a globally single-valued periodic potential cannot produce the same nonzero action translation at every phase.

On the valid arc, $F(\phi)=\phi$, so $\dot B=Ay'$, $\dot P=-Ay'$ and $\dot\phi=\delta+A x'$. Both actions return and both phases finish at their free values. We have $\int x'y\,ds=\pi$. Substitution followed by integration by parts gives the exact residuals

$$\theta_{\rm extra}-\pi=\frac{1}{2A}\int_0^1\delta y\,ds,\qquad
\Delta L=-A\int_0^1\delta y'\,ds.$$

Every affine differential rate cancels in both expressions because $y$ has zero mean and first moment and vanishes at both ends. Integer harmonics outside 12 and 24 also cancel by orthogonality. The displacement of the two actions can now have either sign.

For the chain, initial relative phases run from −0.2 to 0.2. The code tracks the accumulated free phase through idle and active slots. It adds a bound on the within-slot free drift and $3A/4$ for the pulse. The largest bound across the eight settings was below 1.721 radians. Both actions stayed bounded away from zero by at least 0.243. A separate test starting at relative phase 1.95 left the linear arc during the pulse and had a swap error of 0.226 even with matched rates. An indefinitely accumulating phase difference or a dark oscillator defeats this design. See [Cartesian checks](clock_ode.json).

## 6. Nine-ring results and gain sensitivity

The [scheduled test](clock_chain.py) uses analytically reduced endpoints, checked separately against the full equations. It runs all 6,007 patterns of up to two residue substitutions at each of 0, 5,460 and 10,920. There are 68 operations per pass, including 32 neighbor swaps. Undo uses the reverse schedule and another positive exchange for each swap. On the paced branch the exact return of clock momentum and free evolution of both oscillators are built into that map. The independent continuous checks in section 3 are essential.

| Gate and disturbance | Wrong repairs out of 18,021 | Largest clock momentum residue after undo |
|---|---:|---:|
| Previous displacement loop, eight loops, ramp | 0 | 0.339 |
| Action-angle, same ramp | 0 | 2.81e−16 |
| Action-angle, bias plus ramp and harmonic | 0 | 9.07e−16 |
| Action-angle, 2.5 cycles | 0 | 0.001995 |
| Action-angle, 12 cycles, cosine | 4,434 | 2.33e−15 |
| Action-angle, 12 cycles, sine | 0 | 1.109 |
| Paced, exact gain | 0 | 0 by construction |
| Paced, 1% high gain | 17,989 | 0 by construction |

The ramp runs from −0.01 to 0.01 per physical time unit. The mixed profile adds 0.001 and a three-cycle cosine of amplitude 0.01 and phase 0.74. The individual harmonic examples use amplitude 0.01, with phase 0.17 for the 2.5-cycle case. The previous row uses the [earlier data](tracking_results.json) and its own initialization. All received words were restored on undo even in the faulty settings. In the 1% case the record still contained up to 28 sectors of error and the bus residual reached 1.26. A good clock reading alone cannot certify computation.

### A sufficient gain bound for all promised words

Keep common free rotation exact and let the fractional angle error on each gate have magnitude at most $e$. The paced error concerns the product $g\eta$ and the direct error concerns the mixing pulse area. For the paced gate the imperfect unitary is a swap times an exponential on the difference-mode projector with generator norm at most $\pi e$. For the direct gate the corresponding norm is at most $\pi e/2$, since its mixing area is $\pi/2$. These are different controls. The comparison uses the same fractional error on each control.

Scale every error from zero to its actual value by a parameter in $[0,1]$. After $n$ exchanges, the product has second derivative of norm at most $n^2(\lambda e)^2$, by differentiating each ordered pair of factors and using unitarity. Here $\lambda$ is $\pi$ or $\pi/2$. Every ideal exchange is real and each derivative at zero is purely imaginary. With real loads the first derivative therefore vanishes in the position readout. Taylor's integral remainder bounds the position displacement per unit load by $n^2(\lambda e)^2/2$.

Each load has magnitude below $1/2$. Before any forward mark, the nine loads have traversed at most 16 through 8 exchanges respectively. They enter additively and the record writes leave the bus unchanged on this slice. Thus for $M=3{,}234{,}846{,}615$ the total error in grid units is bounded by

$$M\frac{(\lambda e)^2}{4}\sum_{n=8}^{16}n^2 =
M\frac{1356(\lambda e)^2}{4}.$$

The [window margin](LocalChain.md) is 1,540 grid units for all 10,921 messages under the two-substitution promise. Staying within this conservative bound suffices for correct forward writes. The corresponding limits are about 11.93 ppm for the paced gate and 23.86 ppm for the direct gate. Using $\pi<22/7$ gives simple safe choices of **11 ppm and 23 ppm**. This argument allows different small errors on different gates. It assumes exact loads and windows and gives no guarantee that a perturbed bus will clear.

### What a constant error actually did

| Positive gain error in parts per million | Paced, wrong words | Direct, wrong words |
|---:|---:|---:|
| 40 | 0 | 0 |
| 60 | 57 | 0 |
| 100 | 892 | 0 |
| 150 | 2,834 | 7 |
| 500 | 15,153 | 6,381 |
| 10,000 | 17,989 | 17,991 |

This [sweep](clock_gain.py) tests 13 levels on the same three messages and 18,021 inputs per level. The measured points apply to the sampled inputs. The direct gate tolerated more gain error near the first failures. No physical resource or power comparison was made.

## 7. Reproduce and interpret

Run the following commands from this directory with Python 3.12, NumPy and SciPy. The numerical tests are separate from the offline checks.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 axis_flow.py > axis_results.json
python3 paced_flow.py > paced_results.json
python3 clock_flow.py > clock_ode.json
python3 clock_chain.py > clock_results.json
python3 clock_gain.py > clock_gain.json
python3 paced_plot.py
python3 check_paced.py
python3 verify.py
~~~

The final command also needs the pinned Lean toolchain. [Lean](PacedClock.lean) checks 11 integer identities and inequalities. The [offline script](check_paced.py) checks rational identities and the archived regressions. The differential equations, endpoint proofs and norm estimates are written arguments. The simulations model an ideal classical system, with prescribed external rates, direct coupling and scheduled gates. They do not establish physical feasibility, thermodynamic reversibility or an advantage over ordinary computation.

The next test should compare the direct and paced exchanges with a fixed peak interaction, equal elapsed time and correlated imperfections in the common and difference rotations. Matching the hardware constraints matters because the two drives have different areas and waveforms.
