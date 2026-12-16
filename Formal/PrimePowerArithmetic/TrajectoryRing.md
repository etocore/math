# Recovering arithmetic from Aquarius trajectories

**A single directed cycle through all sectors, with a known origin, determines the ring.** If the observer keeps only when pairs of clocks reunite, the result depends on the modulus. With 0 and 1 marked, passive recovery works exactly for the nontrivial divisors of 12. At 105 one can change the answers to both $1+1$ and $2\cdot2$ without changing a single reunion.

## What is given

[Aquarius A0(d)](https://aquariuslab.org/#Thmidtheoremx1) and its [Lean implementation](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/StateContraction.lean#L174-L202) split a 12-sector ring into channels 3 and 4 and rejoin by $4x_3-3x_4\bmod 12$. We generalize that split and ask which observations determine the coordinates in the first place. The [web bench](https://bench.aquariuslab.org/) illustrates modular motion with Gray-coded states. The odd-prime channels and detectors below are mathematical extensions. The tests simulate them in software.

Take a known $M\ge2$ and one opaque identifier per residue in $\mathbb Z/M$. Marking an ID gives its numerical residue. The same ID is recognized across all channels. A trajectory in channel $q$ starts at $s$ and advances by $v$ sectors each tick, giving $s+tv\bmod q$. Assume exact comparisons, uniform discrete ticks and no missing sectors. We distinguish an ID used as a position from the extra ability to use it as a stride.

## Keeping direction

Use two clocks per channel, launched together. The first starts at zero and steps by one. The second starts at $s$ and steps by $v$. A detector returns a yes/no answer for the candidate IDs $b,c$ over one complete turn of the first clock, including tick zero.

$$
E_q(b;s,v,c)\ \Longleftrightarrow\
\exists t:\quad t\equiv b,\quad s+tv\equiv c\pmod q .
$$

The first hit forces $t\equiv b$. Conversely choose the representative of $b$ in $[0,q)$. Hence $E_q$ is equivalent to $c\equiv s+vb$. This remains true when $v$ is zero or a zero divisor. Only the reference needs to visit every sector.

| Second clock | Simultaneous hit identifies |
|---|---|
| Start at 1, step by 1 | The successor of $b$ |
| Start at $a$, step by 1 | $a+b$ |
| Start at 0, step by $a$ | $ab$ |

For pairwise coprime channels of product $M$, intersect the sets of output IDs accepted by all channels. Exactly one ID survives by the Chinese remainder theorem. Each channel can run independently. Its two clocks must share a tick. Without consistent IDs between channels this intersection is unavailable.

**A weaker device suffices for reconstruction.** Keep only the first row. Equivalently, a single unit clock reports which ID follows which, with no tick numbers. From zero, following that permutation $j$ times finds the ID of $j$. This determines both tables by ordinary arithmetic on the indices. The unit step supplies a choice of orientation and scale. With a fixed step of 3 on 105 sectors a clock from zero sees only 35, so this enumeration fails. The direct product row requires the ability to load an unknown ID as a stride. Following the successor requires no such operation.

These are identifiability statements. A bit tests a candidate, and a full graph can take many comparisons to acquire. A unit walk can cost a full turn. There is no speed, energy or optical accuracy claim.

### An example with different possible integer answers

For $a=17,b=23$ the two moving probes give the following target sectors when the reference hits $b$.

| Channel | Trigger | Sum | Product |
|---|---:|---:|---:|
| 3 | 2 | 1 | 1 |
| 5 | 3 | 0 | 1 |
| 7 | 2 | 5 | 6 |
| 11 | 1 | 7 | 6 |

The first three give 40 and 76 modulo 105. Adding 11 gives 40 and 391 modulo 1155. For $|a|,|b|\le B$ the centered representatives are exact whenever $M>2\max(2B,B^2)$, as for $B=23$ with four channels. A fixed finite ring cannot identify arbitrary unbounded integers. The [square-gap theorem](OneBit.md) uses the entire integer line.

## Keeping only reunions

Launch clocks with strides $x,y$ together from zero. The first positive reunion is

$$T_M(x,y)=M/\gcd(M,x-y).$$

Indeed $M\mid t(x-y)$ exactly at multiples of this period, so even every tick's equality bit gives the same information. For $q=p^e$ a maximal prime power dividing $M$, $T_q=\gcd(q,T_M)$ by comparing prime exponents. Conversely $T_M$ is the least common multiple of the local periods. A score $M T_M$ carries the same information for known $M$.

**Calibration theorem.** Suppose the marks include 0 and 1. In each channel $q=p^e$, group the $q$ residues by their value modulo $q/p$. Both ring operations are determined by the full pairwise periods exactly when every such group has at most one residue missing from the projected marks.

* Sufficiency. Against any mark, $T_q=1$ tests equality in the channel and $T_q\mid p$ tests membership in the same group. Each group contains $p$ residues and at least $p-1$ marked projections. Therefore each point either matches a mark or is the unique missing residue in its group. Join the coordinates. In fact only periods against the marks were needed.
* Necessity. Swap two missing residues from one group in just this channel and leave all other channels fixed. The swap preserves equality modulo $q$ and every coarser congruence since the swapped residues agree modulo $q/p$. It preserves every period and every mark. A nonidentity permutation fixing 1 cannot preserve addition on a cyclic group generated by 1. Thus the pair of operations is ambiguous.

Each channel needs at least $(p-1)q/p$ distinct projected marks. The first $q-q/p$ consecutive residues starting at zero cover each group exactly $p-1$ times. Taking a single initial segment long enough for every channel proves the sharp minimum, counting the two required marks,

$$K(M)=\max\bigl(2,\max_{p^e\parallel M}\varphi(p^e)\bigr).$$

Placement matters. Only the prime powers 2, 3 and 4 have totient at most two, giving the divisor-of-12 criterion. In particular $K(12)=2$, $K(105)=6$. Marks 0 through 5 suffice for 105.

**Concrete ambiguity.** At 105 swap 2 and 4 modulo 5, leaving the 3 and 7 coordinates unchanged. This fixes 0 and 1 and sends the old IDs of 2 and 4 to values 44 and 67. Yet $1+1=2$ and $44^2\equiv46\pmod{105}$. Both old output IDs fail. Reweighting any collection of these passive data gives identical inputs under both labelings.

### Exactly how much is lost at 105?

With marks 0 and 1, the whole period matrix admits **720 different addition tables and 180 different multiplication tables**. Every compatible relabeling must preserve equality modulo each prime because the corresponding local period can be read from the matrix. Thus it induces one permutation of the residue classes per prime. Conversely any independent choice of permutations fixing 0 and 1 works, since 105 is squarefree. This gives $1!\,3!\,5!=720$ labelings.

Each gives a distinct successor function and therefore a distinct addition table. For products, two labelings give the same table exactly when their relative permutation preserves multiplication. On each prime channel it must fix zero and act as an automorphism of the cyclic group of nonzero residues. There are $\varphi(2)\varphi(4)\varphi(6)=4$ choices, giving $720/4=180$ tables. The offline test enumerates all 720 permutations and compares the entire product tables byte for byte.

| Consecutive marks starting at 0 | Distinct profiles against the marks | Compatible labelings with all pairwise periods |
|---:|---:|---:|
| 2 | 27 | 720 |
| 3 | 48 | 48 |
| 4 | 75 | 6 |
| 5 | 90 | 2 |
| 6 | 105 | 1 |

For $k$ such marks each prime channel contributes $\min(p,k+1)$ profiles and $\max(0,p-k)!$ permutations. The counts multiply across channels. The profile count concerns observations against the marks alone. The labeling count concerns the full period matrix.

## Verification scope

[Lean](TrajectoryRing.lean) proves the event identity, the coprime join with Bézout witnesses, recovery of the operation graphs on IDs, the successor criterion, a 105-channel certificate and the local separation lemma. The counting, swap argument and iteration from zero are written proofs above.

Run **python3 check_trajectory_ring.py** from this directory. The [offline check](check_trajectory_ring.py) tests passive profiles for moduli 2 through 160 and three full-table ambiguities. It compares coverage with separation for every mark set containing 0 and 1 on rings of size 2 through 16, a total of 32,767 sets. It steps clocks by repeated shifts under shuffled names and intersects masks of accepted IDs. It checks every ordered pair at 12, 60, 72, 105 and 315 and all signed inputs from −23 through 23 at 1155. It also checks the successor cycle and the failed stride-3 control. The arithmetic oracle is used for validation only.
