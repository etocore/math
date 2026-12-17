# Five pulses and an inverse route for the nine-ring computer

**Every one of the 65,602,447 promised inputs is corrected in the model for a static mixing gain error of up to ±4.48% on each link.** Each link may have its own error. That error must multiply all five mixing pulses on the link and repeat on the return visits. The axes, common carrier rotation and readout are calibrated. Independent angular drift of the environmental oscillators is allowed. No hardware was tested.

The protection comes from the choice of rotation axes and routing. A uniform clock gives the same answer as the [paced clock](PacedClock.md) and needs one sixth of the exchange time at the same nominal peak mixing strength in our comparison. We recommend the uniform version for the next engineering test.

[Chain and controls](composite_chain.py) · [Results](composite_results.json) · [Full equations](composite_flow.py) · [Proof checks](check_composite.py) · [Lean](Composite.lean)

![Static gain errors in the sampled messages and a failure on the omitted message 90](composite.svg)

## 1. What the samples missed

The original sweep used every pattern of zero to two substituted residues at messages 0, 5,460 and 10,920. An input fails if any corrected ring misses its target by at least half a sector. The table counts failures among these 18,021 inputs. Every design here gets the same inverse routing, which changes the direct baseline from the previous experiment.

| Shared gain error | Direct swap | Five pulses XY | Five pulses XZ |
|---:|---:|---:|---:|
| +0.1% | 8,481 | 0 | 0 |
| +1% | 17,902 | 0 | 0 |
| +4.48% | 17,901 | 0 | 0 |
| +4.7% | 17,904 | 11 | 0 |
| +5% | 17,912 | 166 | 0 |
| +6% | 17,907 | 2,362 | 180 |

**Counterexample outside the sample.** Take message 90 with received residues $(1,0,6,2,12,5,14,12,3)$ on rings $(3,5,7,11,13,17,19,23,29)$. The shifts are 1 on ring 3 and 14 on ring 23. With uniform +4.7% gain the XZ design misses the entire first shift. The received word is restored on undo even though forward repair failed.

The distance of the ring-3 readout from the correct window center is 5,370 units before gain error. The additional displacement is about 2,146.93 units in the same direction. The total exceeds the outer radius of 7,507.5. The next candidate is over 1.6 million units away before displacement. The [rational check](check_composite.py) brackets the additional displacement using $3.1415<\pi<22/7$ and sine bounds. It proves the miss without depending on the ODE solver. At +4.5% the same input already has a nonzero analog record error of about 0.00093 sectors. The guarantee below requires exact decisions and records.

## 2. Why the five rotations work

Use the classical carrier column $a=(q_1+ip_1,q_2+ip_2)^T/\sqrt2$. Write $X,Y,Z$ for the Pauli matrices. The traceless generator is $M_\phi=X\cos\phi+Z\sin\phi$ in the selected design. For the comparison plane replace $Z$ by $Y$. A pulse of width $d$ implements

$$R(d,\phi)=\exp[-i(1+e)d\pi M_\phi/2].$$

| Pulse | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Width | 1/2 | 1 | 2 | 1 | 1/2 |
| Axis angle | 0 | $\phi$ | $3\phi$ | $\phi$ | 0 |

Here $\phi=\arccos(-1/4)$. This is the symmetric BB1 composite pulse from magnetic resonance, originally due to Wimperis. See [Cummins, Llewellyn and Jones, equations 24–25](https://arxiv.org/pdf/quant-ph/0208092#page=4) and [Jones on symmetric composite pulses](https://pubmed.ncbi.nlm.nih.gov/23500528/). We use the same two-component algebra on classical oscillators. No novelty claim is made for the pulse sequence.

The common carrier rotation is $3\pi/2$, supplying the scalar factor $i$. The differential generator can change sign and axis independently of this common rotation. This changes the single difference-mode coupling in the preceding design. A rotation of both carriers by an unknown common phase would also change the real position readout.

Put $A=\pi(1+e)/2$, $c=\cos A$, $s=\sin A$, $z=c^2$. In the convention $wI-i(xX+yZ)$ the three middle pulses have coefficients $(1-c^2s^2/2,cs(1-z/8),\sqrt{15}c^3s/8)$. The two outer half pulses rotate the scalar and X components by $A$. After the common phase the gate is

$$U=iwI+xX+yZ,\quad w=c^3(5+3z)/8,\quad
x=s(1+z/2+3z^2/8),\quad y=\sqrt{15}c^3s/8.$$

In particular $1-x^2=z^3(40+15z+9z^2)/64$. The full gate error is cubic in the gain error near zero. Crucially, the transmitted component in XZ is the **real** number $x$, with sixth-order loss. In XY the corresponding component is $x+iy$, so phase can accumulate across several links. The untransmitted complex error in XZ can also matter if the route fails to undo it.

A finite sequence of this form cannot be an exact swap over an open interval of gains. Analytic continuation would then make it a swap at zero mixing, where only a scalar phase remains. Also, varying just pulse $j$ gives a derivative of operator norm $d_j\pi/2$ by unitary invariance. The robustness is specific to the pattern of errors.

## 3. Make the return trip undo the actual rotation

Keep the 68 operations in [LocalChain](LocalChain.md) and a fixed physical order for each pair of neighboring sites. Use $U$ when moving right. Moving left, reverse the order of the five pulses, change each axis angle by $\pi$ and use common rotation $\pi/2$. This gives $U^\dagger$ even at unknown gain if the corresponding pulse errors repeat. A sign reversal of the mixing term is a control requirement. The implementation uses positive elapsed time.

A mark leaves the bus unchanged on the zero record-momentum slice. The middle left and right sweeps therefore cancel. Unloading then reverses loading, leaving the bus blank. The error record stays available to reverse the arithmetic. On undo the received residue is restored before each corresponding load, so the marks are reproduced and subtracted.

By linearity, follow one load at site $j$ until the mark at site $i$. Outward and return visits beyond the intervening links cancel in pairs. On the unique path that remains, each edge transmits exactly its off-diagonal coefficient. The XZ readout is therefore

$$Q_i=\sum_j l_j\prod_{k=\min(i,j)}^{\max(i,j)-1}x_k,$$

with centered loads $l_j$ in integer grid units and empty product one. The simulator checks this identity on a basis against the full matrix schedule. It evaluates the nearest candidate on each harmonic row and cross-checks against the original bank of 944 windows. After an imperfect decision near a steep window edge, floating-point undo can leave small record errors, up to about $3\times10^{-6}$ sectors in the uniform sweep. Inside the certified XZ interval the sampled forward and undo record errors are below $10^{-10}$.

## 4. A bound for the entire input set

For $|e|\le0.0448$, $|c|\le11|e|/7\le44/625$. Since $1-x^2$ increases with $z$ and $x>0$, squaring the expression for $x$ gives $1-x\le\lambda=382/10^{10}$. The direct swap with inverse routing has $x=\cos(\pi e/2)$ and meets this same loss budget for $|e|\le175$ parts per million. These are sufficient limits.

For each mark, cut the chain at each of the eight links. Let $C_k$ be the sum of loads on the side **away** from the mark. A telescoping expansion expresses the readout displacement as a sum of $-(1-x_k)C_k$ times the intervening transmissions closer to the mark. Each intervening product is in $[0,1]$. Thus downward displacement is at most $\lambda\sum_k\max(C_k,0)$ and upward displacement at most $\lambda\sum_k\max(-C_k,0)$.

At message $m$ the nominal offset is $m-5460$. A faulty site must stay inside the flat radius 7,000. A clean site may use radius 7,507 because wrong centers are at least 15,015 units away after normalizing by the row multiplier. The offline check verifies these distances over all 6,007 fault patterns. For radius $R$, compare the downward and upward bounds with $R+m-5460$ and $R-m+5460$ respectively.

* The [integer scan](composite_bound.cpp) checks both directions at all nine marks for every message and fault pattern. The [largest mass divided by available distance](composite_bound.json) is $42{,}573{,}625{,}155/1630$ at the message-90 example. Multiplication by $\lambda$ leaves more than 3.68 grid units of clearance.
* An [independent interval calculation](composite_interval.py) propagates every left and right partial sum with transmissions in $[1-\lambda,1]$. It rounds outward after each multiplication to thousandths of a grid unit. The [smallest remaining clearance](composite_interval.json) was 3.682 units across the same 65,602,447 inputs.

These are exhaustive checks of sufficient inequalities on the reduced model. They do not simulate millions of continuous trajectories. The margin allows different static gains on different links and any error signs.

### How much pulse mismatch is allowed?

There is a smaller guarantee even when the five gains differ. Start with at most 1% common error per link and add at most 10 ppm of nominal gain to each pulse in either direction. Keep the return matched. The common-error column differs from the ideal column by norm at most $r=3.1\times10^{-6}$. Telescoping the five perturbed rotations gives additional norm at most $d=5\pi\cdot10^{-5}/2$. For transmission $t$, unitarity gives $1-\Re t\le(r+d)^2/2$ and the nominal XZ transmission is real, so $|\Im t|\le d$.

For a path of length $n$ its real loss is at most $n(r+d)^2/2+n(n-1)d^2/2$, by expanding one factor at a time and bounding the partial imaginary part by $nd$. Across the chain $\sum n\le36$ and $\sum n^2\le204$. Each load has magnitude below $M/2$, where $M=3234846615$. Hence the displacement is at most $M[9(r+d)^2+42d^2]<1034$ grid units. This fits the conservative 1,540-unit margin for every promised input.

## 5. Clock recoil and equal-peak comparison

For the paced realization keep $f,h,\alpha,B,P$ from [PacedClock](PacedClock.md). Use the local clock coordinate $\xi$ running from 0 to 1 on each pulse. Put $T=a^\dagger a$ and $D=a^\dagger M_\phi a$. During one pulse use

$$H=3\omega_b(t)B+3\omega_r(t)P+L/h+\nu(\xi)T+G(1+e)fD.$$

Here $G=3\pi$, $h=1+f/3$ and the forward common rate is $\nu=3\pi/10$. Within a pulse $T,D,B,P$ are constant. Since $dt=h\,ds$ and $\int_0^1 fh\,d\xi=1/6$, each integrated mixing angle is $(1+e)d\pi/2$. The clock part including $\nu T$ is conserved for constant pulse gain and the drive vanishes at boundaries, so the clock momentum returns on every pulse. Pulse-to-pulse jumps of the gain happen at zeros of the drive.

For the adjoint, use $\nu=3\pi/10-(2\pi/10)(1-\cos(10\pi\xi))$. Its mean is $\pi/10$ and it matches the forward value at the endpoints. This requires the common rate to become temporarily negative. The fifth harmonic is orthogonal to $f$ and $f_\alpha$, which only contain harmonics 1 through 4. Thus the extra common term integrates to the intended phase and the phase recoils of both oscillators still cancel. Explicitly, substituting $L=h(E-\nu T-G(1+e)fD)$ into the recoil leaves terms proportional to $f_\alpha$, $\nu f_\alpha$ and $ff_\alpha$, whose integrals vanish.

The [16 continuous tests](composite_ode.json) include both oscillator recoils, clock position and momentum, free comparators and a work integral for gain varying in time. Carrier endpoints agreed with independent pulse products within $6.5\times10^{-12}$. In XZ at +1%, a single swap had carrier error $2.43\times10^{-6}$ on the comparison seed. Following it with the actual adjoint restored the initial carrier coordinates within $1.89\times10^{-12}$.

**A clean data endpoint can hide external work.** In the XY test with 1% sinusoidal gain ripple over the gate, the carrier error was below $3\times10^{-13}$ but clock momentum changed by 0.0185. Odd modulation gives opposite corrections in the mirrored pulses and zero correction in the center. The center rotation is $-I$, so the two side rotations recombine and the data errors cancel. The work integral $\int \dot G_{\rm actual} fD\,dt$ can still be nonzero. Shifting that ripple by 0.7 radians gave a carrier error of 0.0195 and a pilot error of 0.00400.

**Equal nominal peak.** Cap the operator norm of the traceless part at $\pi$ before applying gain error. With a uniform clock the envelope $\pi\sin^2(\pi\xi)$ has the required area per unit width. The paced envelope can reach $6\pi$ since $|f|\le2$. Stretch every paced pulse by six and divide both mixing and common rates by six to keep the areas. The [elapsed-time integration](composite_budget.py) uses $\alpha=\pi/4$, where the peak is attained.

| Realization | Exchange duration | Serial repair duration | Operator error at +1% |
|---|---:|---:|---:|
| Direct, uniform | 1 | 68 | 0.0157 |
| BB1 XZ, uniform | 5 | 196 | 0.00000306 |
| BB1 XZ, paced | 30 | 996 | 0.00000306 |

The [budget results](composite_budget.json) measure normalized exchange duration. Serial totals count 32 exchanges and 36 other operations at one unit each. No equal-power, slew rate or hardware timing claim follows. The paced form preserves independent angular drift rejection but offers no extra static gain protection in this comparison.

## 6. Limits and reproduction

A 1% common error plus an extra 0.1% on only the center pulse caused 16,816 wrong XZ repairs. A +100 ppm change in the return gain at 1% common error left the sampled XZ decisions correct but a bus residual near $8\times10^{-7}$ after undo. Applying +100 ppm to the common carrier rotation at that same gain caused 4,320 wrong XZ repairs. The calibrated common phase and repeatable inverse are substantive assumptions.

The [earlier echo](Echo.md) uses multiple separate displacement readings and models a spring error. Its 2.5% sufficient bound concerns a different physical parameter. The next useful comparison is a joint perturbation of the common and differential rotations with a measured link stability budget.

Run from this directory using Python with NumPy and SciPy, a C++17 compiler and the pinned Lean toolchain.

~~~sh
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 composite_bound.cpp -o /tmp/composite_bound
/tmp/composite_bound > composite_bound.json
python3 composite_interval.py > composite_interval.json
python3 composite_flow.py > composite_ode.json
python3 composite_chain.py > composite_results.json
python3 composite_budget.py > composite_budget.json
python3 composite_plot.py
python3 check_composite.py
python3 verify.py
~~~

[Lean](Composite.lean) checks 11 algebraic identities and integer inequalities. The offline script verifies rational pulse products, decision-window distances, the specific failure and archived regressions. It recompiles and reruns the full integer scan when g++ is available. The interval and ODE experiments are separate numerical runs. The routing proof, continuous dynamics and perturbation bounds above are written arguments.
