# A 13-offset phase design for seven prime rings

**Changing only the azimuth offsets increases the guaranteed loss budget from two to seven missing rays** for the existing [distance readout](DistanceFrame.md) in the ideal model. A separate template decoder can recover direction from three exact rays on **either** design. Redundant prime arithmetic can independently correct a faulty output residue.

[Design and prime list](phase_geometry.json) · [Paired replay](replay_primes.mjs) · [Results including the replacement offsets](prime_replay.json) · [Offline checks](check_prime_geometry.py) · [Lean](PrimeGeometry.lean)

## Construction

Keep the 13 slots, moving words, swirl, poloidal offsets, 256th harmonic, unsigned ranges, and the same decision threshold 0.001. For original azimuth offset $\sigma_j$ in turns use

$$\sigma'_j=\frac{\lfloor 256\sigma_j\rfloor+(-t_j\bmod 2048)/2048}{256}.$$

The numerator vector $t$ is **0, 2047, 442, 600, 700, 795, 870, 887, 1018, 1016, 1021, 1012, 1005**. Only the fractional part within a 1/256-turn cell changes. Both encoder and payload decoder use the same offsets.

For surviving slots $J$, put $w_j=\exp(2\pi i t_j/2048)$. In the frame pointing to increasing indices, maximize the worst margin

$$-\operatorname{Im}\left[\left(\operatorname{mean}_J w\right)^2\overline{\operatorname{mean}_J w^2}\right].$$

We searched continuous phases by smoothing the worst subset score with log-sum-exp and using multistart L-BFGS. The six-survivor search suggested a cluster of five and several separated angles. We translated and rounded targets to thousandths of a turn. The deterministic constructor in the offline check snaps each to the nearest available grid position, breaking ties downward and rejecting repeated nonzero ordered differences. This yielded a feasible design. Global optimality is open. The encoder trials were run after choosing the design.

## What changes with the same decoder?

The rational check uses the [Taylor enclosure](check_distance_frame.py) with absolute score error below $10^{-10}$. Each column counts **every** loss mask of the indicated size that selects the expected neighbor beyond the threshold. The common motion and integer payload disappear analytically in the ideal model.

| Missing | Masks | Original correct | Designed correct |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 1 | 13 | 13 | 13 |
| 2 | 78 | 78 | 78 |
| 3 | 286 | 249 | 286 |
| 4 | 715 | 608 | 715 |
| 5 | 1,287 | 995 | 1,287 |
| 6 | 1,716 | 1,217 | 1,716 |
| 7 | 1,716 | 1,136 | 1,716 |
| 8 | 1,287 | 790 | 1,189 |

The complete margin rises from 0.0302641 to 0.1228607. The worst new seven-loss margin is 0.00500497. Deleting zero-based slots 4,5,6,7,8,9,11,12 reverses it to −0.033519. A loss guarantee concerns the orientation bit only. Missing payload words are not reconstructed.

## Paired encoder replay

Use Node 20+ and [Aquarius at 51f27bf](https://github.com/aquariuslab/computer/tree/51f27bfc7b54120299b654bf82c97b37ea8039d6). Run **node replay_primes.mjs /path/to/computer > prime_replay.json** and **python3 check_prime_geometry.py** here. The external replay uses the pinned [Pass D code](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/engine/runtime/kernels/ts/geometry_runtime.mjs#L146-L278). CI verifies the recorded results and independent mathematics offline.

We retained the native 12-vessel table as a control. For seven additional rings we replaced the vessel sine and cosine tables with regular polygons at the same radius. The primes are vessel counts and arithmetic moduli. The payload alphabet remains 256. These extra rings are software extensions. Each vessel ran five shells, 900 steps per shell, the same initial row and paired random perturbations across arms. Centers were exact inputs to the readout up to table rounding. Ring totals weight by frame count.

| Vessels | Frames | Correct with seven lost, original | Designed | Correct at range σ = 0.001, original | Designed |
|---:|---:|---:|---:|---:|---:|
| 3 | 13,500 | 8,940 | 13,500 | 12,551 | 13,090 |
| 5 | 22,500 | 14,875 | 22,500 | 21,309 | 21,990 |
| 7 | 31,500 | 20,845 | 31,500 | 28,311 | 29,982 |
| 11 | 49,500 | 32,817 | 49,500 | 36,552 | 42,835 |
| 13 | 58,500 | 38,788 | 58,500 | 38,455 | 47,131 |
| 17 | 76,500 | 50,768 | 76,500 | 41,286 | 51,948 |
| 19 | 85,500 | 56,441 | 85,500 | 42,865 | 53,355 |
| **Prime total** | **337,500** | **223,474** | **337,500** | **221,329** | **260,331** |
| Native 12 | 54,000 | 35,574 | 54,000 | 37,567 | 45,236 |

All clean frames passed. Both arms decoded all 5,089,500 slot words each across the eight rings and agreed on the packed state after every update. Seven losses use one common random mask per frame. Independently, the largest measured new powered-ray deviation from ideal was below 0.0008. For unit rays perturbed by at most $e$, the three-factor score changes by at most $4e$ by telescoping. This leaves margin above 0.001 even at the worst seven-loss subset for those measured deviations. Floating-point replay is empirical.

The range sweep adds independent centered Gaussian errors to **lengths** in simulator units before squaring. All rays are present during the sweep. No real sensor noise model is assumed.

| Prime frames | Original correct / wrong / abstain | Designed correct / wrong / abstain |
|---|---:|---:|
| Seven lost, clean | 223474 / 100611 / 13415 | 337500 / 0 / 0 |
| σ = 0 or 0.00001 | 337500 / 0 / 0 | 337500 / 0 / 0 |
| σ = 0.0001 | 337499 / 0 / 1 | 337499 / 1 / 0 |
| σ = 0.0003 | 331243 / 3776 / 2481 | 334630 / 2611 / 259 |
| σ = 0.001 | 221329 / 79727 / 36444 | 260331 / 68066 / 9103 |

At σ = 0.0001 the new arm made one wrong choice while the old arm recorded one abstention in aggregate. Larger polygons have closer neighbors. Neither configuration is reliable at the highest noise level. There is no physical energy, throughput or optics result.

## Separate correction mechanisms

**Exact angle templates.** For both patterns the 91 unordered pair sums including doubles are distinct modulo one. The minimum circular spacing between sums improves 32-fold from 2 to 64 units of $1/131072$ turn. A reflected and shifted template can share at most two distinct rays with the true one, since all matches have the same pair sum. A different same-orientation shift shares at most one by uniqueness of differences. With $e$ missing slots and $b$ replacements, at least $13-e-b$ match the correct template and at most $2+b$ match a rival. Thus $e+2b\le10$ suffices. The offline check votes on exact cyclic offsets, including every three-slot subset at two shifted orientations. This decoder assumes known templates and exact relative phases. The noisy replay uses the original bispectrum throughout.

**Prime-channel correction.** Following the recorded edges from zero fixes a label map for each ring. With those labels we computed modular sums, products and multiply-adds, then looked up the bounded integer with the matching residue vector. Both arms passed 11,025 ordered pairs for each binary operation and 1,157,625 triples for $ab+c$ on inputs 0 through 104. These checks use ordinary arithmetic on recovered labels.

All outputs lie in $[0,10920]$. Two candidates matching six of seven channels each must agree on at least five. Their difference is divisible by the product of those primes, at least $3\cdot5\cdot7\cdot11\cdot13=15015$. Thus the candidates coincide. The offline decoder omits each channel in turn and tests the remaining six. It recovered every one of 742,628 possible single-residue substitutions across that interval. This assumes a single faulty output channel. It does not correct arbitrary upstream logic errors or multiple wrong phases. [Colony's multiply and MAC checks](https://github.com/colonytech/speedrunpapi/blob/5773d412415adbf8056a7d57515ad2932fe983cb/README.md#L284-L286) motivated the MAC comparison and address a different circuit fault model.

Lean covers the bounded lift from shared coprime channels, MAC range, pair-sum overlap implication, vote inequality and scaled margin inequality. The subset enumeration, template property, empirical measurements and full decoder tests are separate checks.
