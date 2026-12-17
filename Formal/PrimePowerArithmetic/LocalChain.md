# Autonomous correction with neighboring resonators

**One internally triggered Hamiltonian repairs the original data angles in the ideal model.** The observed residues determine the whole evolution. Nothing measures the error, branches on observed data or calls an external decoder during the flow. The decoding rule is engineered into nonlinear interactions. A resonant exchange by itself does not supply that rule.

[Exact certificates](check_chain.py) · [ODE and modal calculation](chain_flow.py) · [Numerical results](chain_results.json) · [Lean components](LocalChain.lean)

## What changed

The [earlier in-place model](Resonance.md) used a global interaction and three externally scheduled periods. Here all interactions are on one site or two adjacent sites. A chain of internal triggers carries a fixed program. The only Aquarius exchange required is [A14](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean#L182-L227). The triggers, local nonlinear functions, error registers and routing are additions. This is a mathematical model and simulation, with no proposed physical implementation of those extra components.

Use the first seven or nine odd primes in increasing order, with respectively one or two arbitrary residue substitutions. Messages run from 0 to 10,920. At site $i$ use three canonical coordinate and momentum pairs in normalized units.

| Coordinates | Initial values | Final values in the ideal model |
|---|---|---|
| Data angle and conjugate action deviation $(\theta_i,I_i)$ | $y_i/p_i$ turns, 0 | $x/p_i$ modulo one, 0 |
| Carrier oscillator $(Q_i,P_i)$ | 0, 0 | 0, 0 |
| Error register $(E_i,R_i)$ | 0, 0 | $d_i/p_i$, 0 |

Here $d_i=(y_i-x)\bmod p_i$. The registers retain the distinguishing information. They use one real coordinate per ring. We do not attain the 13-bit storage cost of the packed digital representation.

## One fixed Hamiltonian

Number the operations $j=0,\dots,G-1$. Place a canonical pair $(z_j,w_j)$ at the initiating site of each operation. Start all these pairs at zero. Write $S(u)=u^3(10-15u+6u^2)$ on $[0,1]$, extended by zero below and one above. Let $b(u)=140u^3(1-u)^3$ on $[0,1]$ and zero elsewhere. Its integral is one.

$$H=w_0+\sum_{j=0}^{G-2}w_{j+1}S(z_j-2)+\sum_{j=0}^{G-1}b(z_j-1)H_j.$$

There is no independent time parameter in $H$. Hamilton's equations give $\dot z_0=1$ and $\dot z_{j+1}=S(z_j-2)$. When $z_j$ reaches 3 the next coordinate has advanced by $\int_0^1 S(u)\,du=1/2$ and continues at unit speed. Hence operation $j$ acts only from $2.5j+1$ to $2.5j+2$. Consecutive trigger sites are equal or adjacent. The operation order is encoded spatially.

During a pulse, $H_j$ is conserved and its flow runs for unit integrated time. The reciprocal term in $\dot w_j$ is $-b'(z_j-1)H_j$, whose integral vanishes. The other term $-w_{j+1}S'(z_j-2)$ vanishes on this initialization since the next pulse has yet to start during the transition. At $T=2.5G$ all trigger momenta vanish and $z_j=T-2.5j$. Read after the last pulse. The trigger coordinates keep advancing. There is no automatic reset, periodic reuse or relaxation. These ideal clock momenta enter linearly, so this Hamiltonian is unbounded below. It is a one-shot autonomous controller.

## Four passes

1. Move right. At each site load its contribution to the carrier, then exchange with the next site if present.
2. Move left. At each site write the local error from the full carrier, then exchange with the previous site if present.
3. Move right using exchanges alone.
4. Move left. At each site subtract its original contribution before rotating its data by the saved correction. Then exchange toward the next site to the left.

A load has $H_j=P_i L_i(\theta_i)$, with a negative sign to unload. For each digit $r$ use the centered residue of $a_i r$ divided by $p_i$ as the weight, where $M=\prod p_i$ and $a_i=(M/p_i)^{-1}\bmod p_i$. Multiply each weight by a periodic window centered on $r/p_i$, flat through a quarter sector and zero from half a sector, then sum. A window of inner and outer radii $l<u<1/2$ is

$$W(v;l,u)=S\left(\frac{\sin^2(\pi u)-\sin^2(\pi v)}{\sin^2(\pi u)-\sin^2(\pi l)}\right).$$

Thus $Q=\sum L_i(\theta_i)$ after accumulation agrees modulo one with the received CRT phase. We transport an unwrapped real coordinate. An exchange on neighbors $i,k$ has

$$H_j=\pi\left(Q_i^2+P_i^2+Q_k^2+P_k^2+\kappa(Q_i-Q_k)^2\right),\qquad \kappa=5/8.$$

The two modes turn by $2\pi$ and $3\pi$, so the full canonical pairs swap. A write has $H_j=R_i F_i(Q_i)$ and repair has $H_j=-I_i E_i$. On the initial momentum slice the writes do not kick the carrier and repairs do not kick the record. The software includes those derivatives. Every unload uses the still uncorrected local angle, ensuring all carrier coordinates return to zero. Negative time restores the entire input including the triggers. Discarding the error register would destroy this property.

## Building the local write function

For site $p=p_i$ use every support product $h=mp$ of exactly $t$ distinct primes containing that site. Write $U=Q-5460/M$ and $c_h=(M/h)^{-1}\bmod p$. For $1\le d<p$ set

$$g_{h,d}=W(mU-c_h d/p;7000m/M,7507.5m/M),\qquad
F_i(Q)=\sum_{d=1}^{p-1}\frac d p\left(1-\prod_{h:p\mid h}(1-g_{h,d})\right).$$

This folds each possible support at a local frequency $m$. If the support contains all faults, the error offset is $k/h$ modulo one. Reducing the offset in integer units modulo $p$ gives $k(M/h)=d_i\bmod p$. Thus $m$ times the offset lands exactly on $c_h d_i/p$ modulo one. Zero needs no window. Multiple matching supports contribute once.

For a support missing a fault, the distance of $h$ times the offset to an integer is at least $h\cdot15015/M$ by the [product bound](Scaling.md). A wrong digit on a matching support is separated by at least $1/p$. Both yield at least $15015m/M$ distance from an incorrect window center before message displacement. Even after $7000m/M$ displacement the remaining distance exceeds the outer radius. Thus $F_i=d_i/p$ everywhere in the promised interval, including an extra 1,540 units of shared phase bias at a write. This bound does not guarantee cleanup under detuning.

| Rings | Pulses | Canonical pairs including triggers | Error windows | Max write frequency in turns per carrier unit |
|---:|---:|---:|---:|---:|
| 7 | 52 | 73 | 68 | 1 |
| 9 | 68 | 95 | 944 | 29 |

There are $8n-4$ pulses. The error windows cost $\binom{n-1}{t-1}\sum_i(p_i-1)$, in addition to the sector windows for loading. Their narrow transitions require precision. This construction inherits the shared-phase limitation and the exponential support count for growing error fractions. The [multiscale decoder](Scaling.md) has different resources.

## Why information must cross the chain

The received words $(1,0,0,0,0,7,0,0,0)$ and $(1,0,0,0,0,7,0,0,17)$ differ only on the last ring. The first is two substitutions from zero. The second is two substitutions from 5,005, whose clean residues are $(1,0,0,0,0,7,8,14,17)$. The first ring must become 0 in one case and 1 in the other.

For synchronous layers reading only the previous layer at the site and its immediate neighbors, a common prefix can shrink by at most one site per layer. Therefore eight layers are necessary. The Lean proof treats arbitrary local workspace with identical initialization on that prefix. This depth argument does not impose a speed limit on general continuous ODEs.

With all links, the ODE returned the two correct first sectors. Setting the spring coupling between 23 and 29 to zero while keeping the trigger chain intact gave 0 for both. A separate cut between 11 and 13 still allowed the zero message with two errors confined to the right side to pass. A single easy example can conceal a disconnected link.

## Checks and limits

* The exact integer script certifies every window for 69 and 6,007 fault patterns over the entire message interval, covering 753,549 and 65,602,447 inputs respectively. It explicitly walks both directions on three messages per pattern, 18,228 round trips in total.
* DOP853 integrated the full autonomous equations forward and backward on 13 nominal runs including a tighter repeat. Worst data error was below $1.31\times10^{-7}$ sectors, worst record error below $8.13\times10^{-8}$ sectors, and maximum reverse discrepancy below $10^{-6}$ in the normalized coordinates. These were sampled ODE checks.
* On zero with shifts 22 on ring 23 and 28 on ring 29, increasing all exchange couplings by 0.01% preserved the sectors but left momentum behind. At +0.1% the independent normal-mode calculation gave a worst error of 3.506543 sectors. The default integrator gave 4.21 and a tighter run gave 3.506535, with reverse discrepancy about $1.87\times10^{-5}$ on the tighter run. The decision failed in each calculation. These samples do not define a general threshold.
* Lean checks seven components including pulse separation, a margin inequality and the local depth bound. The Hamiltonian derivation and full interval argument are written mathematics. No hardware, energy, speed or novelty claim is made.

Run **python3 check_chain.py** for the offline certificate and **OPENBLAS_NUM_THREADS=1 python3 chain_flow.py** with NumPy and SciPy for the separate [simulation output](chain_results.json). The ODE right-hand side ignores solver time. Reference messages and faults enter initialization and scoring only.
