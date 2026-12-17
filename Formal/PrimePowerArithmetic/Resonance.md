# Reversible error correction on seven prime rings

**Result.** One fixed nonlinear interaction can write corrected residues to fresh oscillators in one period. A second construction repairs the original rings in three scheduled periods and leaves a 69-state error record. Both are reversible Hamiltonian models. A fixed linear oscillator network alone cannot perform the same exact recovery on the one-hot representation.

The [Aquarius A9 modal flow](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/FourierRing.lean#L180-L207) and [A14 resonant exchange](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L182-L227) are upstream. We introduce a global phase, nonlinear selectors and the couplings below. These implement the decoder mathematically inside the equations. The public engine does not supply these interactions. No hardware realization, speedup or energy saving follows.

## Turn a single faulty residue into one phase displacement

Use the [previously tested rings](PrimeGeometry.md) with a common origin convention and a consistent successor on each. Work on sector indices along those cycles. The software test also maps recorded sector IDs into these indices and back. Conversion of the previous readout into oscillator initial conditions is assumed. It is not a simulated optical transducer.

Let $p=(3,5,7,11,13,17,19)$, $M=\prod p_i=4849845$, $a=(2,4,5,3,10,15,17)$, and $W_i=a_i M/p_i$. Each $W_i$ is one modulo its own prime and zero modulo the others. The promise is $0\le n\le10920$ and $y_i=n\bmod p_i$ with at most one replacement. Every change is an addition by some nonzero $d$ on one ring $i$.

$$\phi(y)=2\pi\sum_i a_i y_i/p_i \pmod{2\pi}.$$

In units of $2\pi/M$ this equals $n+o_j\bmod M$, where $o_0=0$ and $o_{(i,d)}=dW_i\bmod M$. There are only $1+\sum_i(p_i-1)=69$ centers. In turns the nonzero offsets enumerate all nonzero fractions with the seven prime denominators. Distinct fractions on two rings have circular separation at least $1/(p_i p_k)$ by cross multiplication, also across the wrap. For a single denominator the spacing is at least $1/p_i$. Thus the minimum is at least $M/(17\cdot19)=15015$ lattice units. The offsets for errors $(p=17,d=13)$ and $(p=19,d=5)$ attain it.

Each error label occupies an arc from $o_j$ to $o_j+10920$. In particular the nearest gap is 4095. This result depends on the range promise. Including 15015 would allow one received word consistent with both 0 and 15015 under single errors.

### A fixed bank of smooth switches

Define $S(u)$ as zero below 0, $3u^2-2u^3$ on $[0,1]$, and one above 1. Let $c_r=\cos(2\pi r/M)$ and set

$$g_j(\phi)=S\left(\frac{\cos(\phi-2\pi(o_j+5460)/M)-c_{7507.5}}{c_{7000}-c_{7507.5}}\right).$$

The response is continuously differentiable. The supports have disjoint interiors. For promised inputs exactly one gain is one and all derivatives vanish. The full plateau survives up to 1540 lattice units of aggregate phase bias, about 0.001995 radians. This tolerance is on the combined phase only. At a worst endpoint an adversarial bias of 2555 units already drives the neighboring switch fully on. The 69 cross-ring comparisons and their required precision are real costs. The model needs no external nearest-integer search.

## A. Autonomous fresh readout

Use unit oscillators $z=q-iP$ with action $|z|^2/2$. A unit harmonic Hamiltonian rotates $z$ by $e^{it}$. Initialize seven input actions $I_i=y_i$ and seven output actions $J_i=1$ at phase zero. Put $D_i(I)=\sum_{d=1}^{p_i-1}d\,g_{(i,d)}(\phi(I))$. Our time-independent Hamiltonian is

$$H=\sum_i(I_i+J_i)+\sum_i(J_i-1)\frac{I_i-D_i(I)}{p_i}.$$

All actions are conserved because the Hamiltonian depends only on actions. Angular frequencies are the corresponding partial derivatives of $H$. At $J_i=1$ the inputs have frequency 1, including the reciprocal interaction terms. The outputs have frequencies $1+(I_i-D_i)/p_i$. After $T=2\pi$ the original input state returns and each output phasor divided by $\sqrt2$ is

$$e^{2\pi i(y_i-D_i)/p_i}=e^{2\pi i n/p_i}.$$

No settling or damping occurs. Read at the designated instant. The input still contains the fault, and reversing time restores the fresh output. This is an action-dependent extension of normalized modal rotation, not a fixed-stiffness spring network. It uses 14 modes plus the assumed nonlinear interaction.

## B. In-place correction with an error record

Use 75 one-hot data rails, one per sector, and 69 one-hot flag rails initially at home. Active oscillators have action one and inactive ones zero. Set $y_i=\sum_r r I_{i,r}$. With unit mass and ground stiffness, [A14's tuning](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L266-L281) adds $\kappa(q_a-q_b)^2/2$ per active pair with $\kappa=5/8$. The symmetric and antisymmetric frequencies are 1 and 3/2. Over $2\pi$ they accumulate $2\pi$ and $3\pi$, exchanging both displacement and momentum. Uncoupled rails return unchanged.

1. Couple home to each nonzero flag $j$ with strength $\kappa g_j(\phi(y))$. Only the matching pair exchanges. Home stays in place for a clean input.
2. Apply every ring reflection $r\mapsto-r$ as disjoint exchanges.
3. For each flag $j$, weight its reflection bank by $S((I_j-1/4)/(1/2))$. In that bank ring $i$ uses $r\mapsto-r-d_i(j)$, with zero displacement for unaffected rings. The two reflections compose to subtraction of the recorded error.

Only the stage schedule is external. The gates depend on oscillator actions. Control actions stay fixed during each controlled stage, and derivatives of the switches vanish on valid inputs. The [ODE implementation](resonance_flow.py) includes the back-action terms as well. Each stage is Hamiltonian. Arbitrary switching can exchange work with a controller. We make no claim of zero work. To invert, run stages 3, 2 and 1 for negative time, so the original corrupted word is back before clearing its flag.

The record is essential. For any fixed correct word, 69 different inputs produce that output. An injective machine needs at least 69 distinguishable residual states, or seven binary bits if stored digitally. The one-hot implementation uses 69 oscillators. Reusing the flag without uncomputing or transferring it would discard information.

### Why a passive linear bank fails

At a fixed readout time, a linear evolution with a fixed initial workspace and linear output gives an affine map on one-hot input blocks. Holding all other blocks at the clean word for zero, substituting **any** symbol in a single block must preserve the same exact output. Thus the linear contribution of that block is constant across all symbols. This holds for every block, so the output would be constant on all words. This argument does not rule out nonlinear observations, additional encodings or the nonlinear couplings above.

## Checks and failure cases

| Check | Result |
|---|---|
| Exact in-place endpoints and inverse | 10,921 clean and 742,628 single substitutions passed |
| Autonomous analytical endpoint with cosine selectors | All 753,549 passed. Uncoupled readout missed all 742,628 errors |
| Independent full ODE integration, 75 cases per system | Worst complex-coordinate error under $4\times10^{-11}$ forward and $1.1\times10^{-11}$ backward |
| Two faults on zero, 17-ring reads 16 and 19-ring reads 15 | Miscorrected to 1155, still exactly reversible |
| Three pulses stretched by 30% on the tight 17-ring boundary case | Wrong largest-amplitude decision, still numerically reversible |

The [exact script](check_resonance.py) uses an efficient interval search and permutation model at period boundaries. The [continuous script](resonance_flow.py) instead evaluates the cosine bank and uses SciPy DOP853 on both Hamiltonians for every error label at one test value each plus six boundary cases. [Results](resonance_results.json) list the cases as integer and label index. Error arrays are forward and reverse maxima. Perturbation arrays also include the Boolean joint rail/flag decision. Detuning and clock sweeps cover one boundary input; largest amplitude alone can hide large state errors.

Run **python3 check_resonance.py** and **OPENBLAS_NUM_THREADS=1 python3 resonance_flow.py**. The latter needs NumPy and SciPy and runs separately from CI. [Lean](Resonance.lean) checks the reflection identity, local window inequalities, reversible flag logic, distinguishability requirement and affine sum lemma. The physical modeling, general spacing proof and Hamiltonian derivations are written arguments.
