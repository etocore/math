# Undoing a resonant exchange while the environment moves forward

**For a known set of harmonic environmental modes, the modified exchange implements a swap on the carriers and free forward motion on the environment.** A second positive pulse undoes the swap. The initial environmental coordinates can be unknown. No environmental waveform is recorded, played backward or sampled by a controller. The whole system advances in time, so this is a logical inverse on the carriers only.

[Cartesian equations](environment_flow.py) · [Integration data](environment_ode.json) · [Nine-ring simulation](environment_chain.py) · [Chain results](environment_results.json) · [Exact checks](check_environment.py) · [Lean components](Environment.lean)

![The two carrier coordinates return after two exchanges. The environmental disturbance is nonzero between the endpoints.](environment.svg)

The lower curve measures distance from the oscillator's **freely evolving** position and momentum. In this example its initial coordinates are $(0.700,0.440)$, then $(-0.414,0.716)$ and $(-0.731,-0.387)$ at successive gate boundaries. It does not return to its initial point.

## Control with an ordinary spring

In the [reference design](Reference.md), equal linear responses cancel from a normalized read. Replace the scripted drift by a dynamical coordinate $Q$ in the shared spring $\kappa=0.625(1+0.025\sin Q)$. Include the reciprocal force $-\pi\kappa'(Q)\sum(q_l-q_r)^2$ on the environment, with free Hamiltonian $\omega(Q^2+P^2)/2$. The sum is over a data pair and a reference pair.

In one run the pilot-normalized reading of 0.73 was accurate to $3.4\times10^{-16}$ over the last 101 sampled points. The environment departed from free motion by 0.00697 at the endpoint. Running the negative carrier and interaction Hamiltonian while the environment continued forward left a maximum carrier error of 0.01288. A diagnostic that flipped all momenta, evolved forward and flipped them back restored the carriers to within $7\times10^{-15}$. A momentum flip is a time-reversal diagnostic, not a proposed Hamiltonian gate. A correct read alone gives no guarantee of cleanup.

## New interaction

Retain the uncoupled [Aquarius A14 exchange](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L182-L227) with normalized period one. Set $r=3/2$ and define the symmetric and difference actions

$$I=\frac{(q_1+q_2)^2+(p_1+p_2)^2}{4},\qquad
J=\frac{r(q_1-q_2)^2+(p_1-p_2)^2/r}{4}.$$

Use $F(J)=J/(1+J)$ to bound the strength of the environmental force. A unit-speed clock has coordinate $s$ modulo one and conjugate momentum $L$. For a finite set of independent harmonic modes use

$$H=L+2\pi I+3\pi J+\sum_j\left[\frac{\omega_j}{2}(Q_j^2+P_j^2)+g_j f_j(s)Q_j F(J)\right]+\frac{k}{2}F(J)^2.$$

The new coupling acts on position and momentum through $J$. It requires shaping the interaction with each environmental mode. Simply attaching an unknown spring to the existing device does not implement it. For fixed clock phase the physical part is bounded below by completing the squares. The ideal linear clock momentum remains unbounded.

### Step 1. Close each environmental displacement

Take $h(s)=\sin^4(\pi s)$, $C=4\pi^2$, and

$$f_j(s)=\frac{h''(s)+\omega_j^2 h(s)}{C}.$$

Both actions are conserved. The environmental equations are $\dot Q_j=\omega_j P_j$ and $\dot P_j=-\omega_jQ_j-g_j f_j F(J)$. With superscript 0 denoting free motion from the same initial coordinates, direct substitution gives

$$Q_j=Q_j^0-g_j F(J)\omega_j h/C,\qquad P_j=P_j^0-g_j F(J)h'/C.$$

Both differences vanish at the boundaries because $h=h'=0$ there. The environmental displacement can be substantial in between. No recurrence assumption enters this calculation.

### Step 2. Close the carrier phase

The difference mode accumulates the angle $3\pi+F'(J)[\sum_j g_j\int f_j Q_j\,ds+kF(J)]$ over a pulse. The contribution from each free trajectory vanishes because

$$C f_j Q_j^0=\frac{d}{ds}(h'Q_j^0-\omega_j h P_j^0).$$

The forced part still shifts the angle. Integrating by parts gives $\int h^2=35/128$ and $\int(h')^2=5\pi^2/8$ over one period. With $\omega_*^2=16\pi^2/7$, choose

$$k=\frac{35}{128C^2}\sum_j g_j^2\omega_j(\omega_j^2-\omega_*^2).$$

This exactly cancels the forced term. For one mode at $\omega_*=4\pi/\sqrt7$, $k=0$ even for unknown constant $g$. The environment advances $2/\sqrt7$ cycles in one exchange. For general known frequencies the coefficient uses the couplings as well.

The sum mode turns by $2\pi$ and the difference mode by $3\pi$. Their recombination swaps both positions and momenta. Energy conservation and the endpoint values $f_j=0$ restore the clock momentum. Repeating this positive gate returns the carrier pair and advances every mode by another free interval. This mechanism replaces the reference readout on these exchange links. It has stronger assumptions about the interaction.

## Why frequency calibration still matters

There is a first-order obstruction for a fixed pulse in this family. Normalize the forced response by removing the constant $gF(J)$. Write $z=(x,y)$, $z(0)=0$, $\dot x=\omega y$, $\dot y=-\omega x-f$. Keep $f$ and the compensation fixed while varying the actual frequency. Put $(u,v)=\partial_\omega z$. Differentiation gives

$$\frac{d}{ds}(xv-yu)=fu-(x^2+y^2).$$

At a design frequency with $z(1)=0$ the boundary terms vanish, hence

$$\frac{d}{d\omega}\int_0^1 f x\,ds=\int_0^1(x^2+y^2)\,ds>0$$

for any nonzero continuous drive. Thus even for an initially resting bath, a fixed correction cannot also remove the first derivative of this forced phase when $g F(J)F'(J)\ne0$. For the single-mode example the normalized derivative is $5/(64\pi^2)=0.007915717472\ldots$. A central difference returned 0.007915717471. This calculation is confined to the stated Hamiltonian and one independently varied mode. It gives no general impossibility theorem for reversible computation.

## Tests

### Continuous pair dynamics

The Cartesian integrator includes both reciprocal forces, the internal clock and its conjugate momentum. It ran 43 compensated integrations of two successive positive gates, including one tighter repeat, a two-mode example with frequencies in ratio $\sqrt2$, and 40 seeded random trials. Across those integrations the maximum swap error was below $4.0\times10^{-13}$, the carrier return error below $2.9\times10^{-13}$ and environmental departure from free motion at either boundary below $8.0\times10^{-14}$. Errors are maxima of absolute normalized coordinate differences.

Removing $k$ in the two-mode example left the environment within $1.2\times10^{-14}$ of free motion after one pulse but missed the data swap by 0.00530. Restoring $k$ reduced the swap error below $2.0\times10^{-14}$. This isolates the second condition.

### Nine-ring repair and logical undo

Use the 68-operation [local chain](LocalChain.md) with one dynamic environmental mode on each of its eight links. All eight advance every unit slot. Each active exchange uses the new positive pulse both during the forward computation and during logical undo. The other local shears are inverted in reverse order on undo. The outer schedule is supplied by the simulator. The pair clock is analyzed and simulated separately. A reusable physical scheduler is outside this test.

The chain uses an independent reduction to modal endpoint coefficients. At nominal, +0.1% and −2% frequency changes its one-gate prediction agreed with the Cartesian solver to within $2.4\times10^{-14}$. At each setting below we tested 6,007 fault patterns at 0, 5,460 and 10,920. The initial environmental phases are fixed by link index and unavailable to the control rule. The frequency change is applied to all links with the pulse held fixed.

| Frequency error | Wrong repairs / 18,021 | Max work residue after undo | Max environmental deviation after undo |
|---|---:|---:|---:|
| 0 | 0 | 6.25e−15 | 2.19e−14 |
| +0.001% | 0 | 1.03e−5 | 1.37e−5 |
| +0.01% | 0 | 1.04e−4 | 1.39e−4 |
| +0.1% | 0 | 1.14e−3 | 1.57e−3 |
| −0.1% | 0 | 9.87e−4 | 1.31e−3 |
| +1% | 14,592 | 1.36e−2 | 1.56e−2 |

Work residue here covers carrier positions and momenta. The raw data separately track the error registers. Even at +1% the saved changes restored the original data sectors, but the error registers failed to clear by as much as 28 sector units. Reporting only the final data would hide the failure. At nominal frequency the exchange proof transfers the original ideal interval guarantee to all 65,602,447 promised inputs. The dynamical simulation sampled 18,021 per setting.

## Scope and reproduction

This is an engineered finite Hamiltonian model. It assumes controllable coupling to known oscillator modes, accurate timing and no unmodeled dissipation. It does not establish reversal of the environment, immunity to broadband noise, a physical implementation or an advantage in energy or speed. Related pulse design precedents include [Torrontegui et al. on inverse engineering harmonic motion](https://doi.org/10.1103/PhysRevA.83.013415) and [fast phase gates with trapped ions](https://arxiv.org/abs/1609.01892). The calculations here concern the classical exchange above. No priority claim is made.

* **python3 check_environment.py** checks exact rational pulse identities and the schedule. The Lean module checks seven algebraic components. The real-variable and Hamiltonian arguments are written deductions.
* **OPENBLAS_NUM_THREADS=1 python3 environment_flow.py** reproduces the pair experiments, including the spring control.
* **OPENBLAS_NUM_THREADS=1 python3 environment_chain.py** reproduces the chain tests. Both simulations require NumPy and SciPy.
* **python3 environment_plot.py** regenerates the plot from the Cartesian trajectory.
