# Continuous compensation with a reference resonator

**A matched reference cancels common time-varying coupling during a transfer.** The receiver continuously normalizes the transmitted value over the final tenth of an exchange. It does not estimate the spring constant or retune the spring. Reversibility requires retaining the error record and reversing the actual dynamics, including whatever produced the drift.

[Wiring and bounds](check_reference.py) · [Hamilton equations](reference_flow.py) · [ODE results](reference_ode.json) · [Sweep](reference_sweep.py) · [Counts](reference_results.json) · [Lean components](Reference.lean)

## What changed

Keep the nine rings, 944 decision windows and two-substitution promise from [LocalChain](LocalChain.md). Keep the left and right partial sums from [Echo](Echo.md). Replace an exchange on each directed link by two simultaneous copies of the same [Aquarius A14 oscillator pair](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L182-L227). One carries the partial sum $a$, the other a unit reference. Both start with zero momentum and blank receivers. A single global reference would not track independent link drift.

Let $V$ and $U$ be the received signal and reference vectors in position and momentum. With identical time-dependent linear dynamics and zero readout back-action on the promised slice, uniqueness gives $V(s)=aU(s)$ at every instant. Therefore

$$D(V,U)=\frac{V\cdot U}{U\cdot U}=a.$$

No transfer coefficient, message or fault label enters this expression. To avoid a singular Hamiltonian, replace $1/r$ for $r=U\cdot U<1/4$ by $4(1+b+b^2)$ with $b=1-4r$. This joins with two continuous derivatives. The calibration guarantee uses the region $r\ge1/4$. A missing reference does not yield a valid reading.

## Reversible readout

For a link with local clock pair $(s,J)$ use the following autonomous gate Hamiltonian. A channel has source and receiver positions $q_l,q_r$ and momenta $p_l,p_r$.

$$H_c(s)=\pi\left(q_l^2+q_r^2+p_l^2+p_r^2+\tfrac58(1+\epsilon_c(s))(q_l-q_r)^2\right).$$

$$H=J+H_{\rm signal}(s)+H_{\rm ref}(s)+P_{\rm dest}\,B(s)D(V,U).$$

The receiver's destination is the neighboring partial sum. Its momentum $P_{\rm dest}$ is distinct from either channel's momentum. Put $u=10(s-0.9)$ and use $B=1400u^3(1-u)^3$ for $0<u<1$, zero elsewhere. Its integral is one. The clock advances at unit speed. The destination moves continuously by $B D$. On blank destination momentum the readout exerts no force on either channel. For general inputs the simulator includes all reciprocal terms, including $\dot J=-\partial H/\partial s$. A nonzero destination momentum test checks inversion off the promised slice.

Use the [local trigger construction](LocalChain.md) to drive the following program.

1. Initialize the signal by a shear from the local sum and translate the reference by one. Send both together. Keep their states until the return pass.
2. Build left and right sums, then write the error from their sum minus the duplicated local contribution. Undo the incoming right transfer after its destination has been read.
3. On the return sweep unload the original contribution, repair the ring from its record and undo the incoming left transfer. Each inverse transfer includes the inverse read, both oscillator pairs and the link clock. Undo initialization last.

With the modeled drift $\epsilon_c(s)$ and signed generators, running the negative gate takes the clock back through its own trajectory. No waveform samples need be stored. For uncontrolled external drift, simply negating the exchange while the environment continues forward need not clear the work registers. A mathematical inverse of a specified history is different from being able to reproduce it physically.

The single design allocates 16 directed links, each with four oscillator modes and one clock pair, alongside 36 data, sum and error pairs. There are 100 operations, giving 216 canonical pairs with one trigger per operation. The optional second pass uses fresh scratch, 164 operations and 360 total canonical pairs. The one-shot outer trigger coordinates still advance. Cost counts exclude synthesis of the nonlinear interaction, control precision and physical reset. The simulations integrate the gates in pulse area, including link clocks. They use the previously derived separation of the outer triggers rather than integrating those extra coordinates again.

## Channel mismatch and exchanging roles

Let $A,B$ be the two unit responses at a fixed instant. With response $A$ carrying data and $B$ carrying the reference the gain is $A\cdot B/\|B\|^2$. Repeat the transfer with the roles exchanged and add half of each read. For the same two responses,

$$G-1=\tfrac12(A-B)\cdot\left(\frac B{\|B\|^2}-\frac A{\|A\|^2}\right),\qquad
|G-1|\le\frac{\|A-B\|^2}{2\|A\|\|B\|}.$$

The inequality follows by squaring the norm of the second factor. Thus the linear sensitivity cancels. It requires both role assignments to see the same pair of responses. The second transfer in the simulation uses identical clock profiles with the channel assignments interchanged.

## Sufficient bounds for every promised input

Each channel may follow its own piecewise continuous trajectory with $|\epsilon_c|\le0.025$. Here are conservative bounds for the one-period design.

* The common mode is independent of the spring. For the difference mode use coordinates $(q,p/1.5)$ and normalize its initial displacement to one. The nominal generator is skew symmetric. The perturbation has operator norm at most $\alpha=2\pi(5/4)(1/40)/(3/2)\le11/84$. Variation of constants bounds the deviation at time $s\le1$ by $e^\alpha-1\le\alpha/(1-\alpha)$.
* The nominal received position on the read interval is $(\cos(2\pi s)-\cos(3\pi s))/2>0.65$, by $\cos t\ge1-t^2/2$ about the endpoints of the rotations. The receiver gets half the difference-mode perturbation, so the received norm stays above $1/2$. This ensures the denominator guard is inactive.
* If the instantaneous channel detunings differ by at most $d$, variation of constants between the two perturbed propagators bounds their unit receiver difference by $Cd$, with $C=(22/7)(5/4)/(1-11/84)=330/73$. The propagator norms on the two sides of the perturbation multiply to at most $e^\alpha$. Conversion back to physical coordinates contributes a factor $1.5/2$.
* Single and exchanged gain errors are at most $2Cd$ and $2(Cd)^2$ respectively. These inequalities survive integration against the nonnegative unit-area window. The per-hop gain error is below $\eta=26\times10^{-9}$ for **2 parts per billion** differential detuning in a single pass or **25 parts per million** with repeated roles exchanged.
* A path of length $k\le8$ has gain error at most $k\eta(1+\eta)^7$ by telescoping. Centered contributions have magnitude below half a turn and the maximum sum of distances is 36. Hence $18M\eta(1+\eta)^7<1540$ for $M=3234846615$. This is inside the original write margin for all 65,602,447 promised inputs. Exact common drift needs no differential allowance. These bounds assume ideal initialization, arithmetic, unit pulse area and reversible cleanup. They are sufficient bounds, not estimated fabrication tolerances.

## What the tests found

The forward sweep evaluates the continuous transfer of a unit source, forms the path products by linearity and evaluates all 944 nonlinear windows on the 6,007 allowed fault patterns at messages 0, 5,460 and 10,920. Each count below is wrong messages out of **18,021**.

The previous five-period stress test added one part per million after the first period on a +2.5% base. The [previous design](Echo.md) missed **943**. With the same forward coupling history and the paired read over the last tenth of period five, **zero** failed. This control compares forward decisions. The one-period bound above does not cover the extended test.

With sinusoidal drift $0.025\sin(2\pi(s+0.117j))$ on directed link $j$, a single displacement channel calibrated at nominal coupling missed 17,903. Matched simultaneous reference channels missed zero. Adding a constant differential bias to the signal path gave the following results. These sweeps can take one channel slightly outside the symmetric proof envelope.

| Difference in nominal spring strength | Single reference pass | Exchanged roles |
|---:|---:|---:|
| 0.1 ppm | 0 | Not run |
| 1 ppm | 157 | 0 |
| 10 ppm | 13,944 | 0 |
| 25 ppm | 16,916 | 0 |
| 100 ppm | 17,837 | 0 |
| 1,000 ppm | 17,902 | 8,422 |

At 10 ppm, changing only the second pass to 11 ppm led to **291 failures**. A quarter-cycle common shift on the second pass still passed this sample, with a larger phase error. The sweep does not establish immunity to independent noise, timing errors or arbitrary differential drift.

In the integrated nine-ring equations the four matched runs with a reversible link clock had zero sector and record error at reported precision. Worst work residue was below $4\times10^{-14}$ and reverse discrepancy below $8\times10^{-14}$. Changing the return profile so drift continued forward preserved the decision on the tested word but left $3.29\times10^{-5}$ work residue. Reversing that entire specified history still recovered the input. At 10 ppm differential error the single-pass boundary case missed by a sector. Exchanging roles restored it with reverse discrepancy below $1.5\times10^{-13}$. These are numerical results on normalized coordinates, with no hardware demonstration.

## Reproduce

* **python3 check_reference.py** checks the rational bounds, adjacency, scratch cleanup and basis transfers. The [Lean file](Reference.lean) checks seven algebraic and integer components. The ODE estimates and architecture argument are written proofs.
* **OPENBLAS_NUM_THREADS=1 python3 reference_flow.py** reproduces the [reciprocal gate integrations](reference_ode.json).
* **OPENBLAS_NUM_THREADS=1 python3 reference_sweep.py** reproduces the [comparisons](reference_results.json). Both simulations require SciPy and NumPy.
