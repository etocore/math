# Multiple errors on prime rings

**A single shared phase loses precision very quickly.** With access to the individual rings, a polynomial number of bounded-order phase interactions and a reversible digital decoding map suffice, even when the number of errors grows with the ring count. In synthetic noise tests, individually rounding the sectors before digital decoding was simpler and more robust. No physical device or autonomous many-error Hamiltonian is assumed.

[Implementation](check_scaling.py) · [Exact sweep](scaling_exhaustive.cpp) · [Scale data](scaling_results.json) · [Noise experiment](scaling_noise.py) · [Measurements](scaling_noise.json) · [Lean](Scaling.lean)

## Capacity and precision

Let $p_1<\dots<p_n$ be distinct odd primes, $1\le t<n/2$, $M=\prod_i p_i$, and

$$K=\prod_{i=1}^{n-2t}p_i.$$

Encode $x\in[0,B]$ by its residues. Up to $t$ arbitrary substitutions are uniquely correctable **if and only if $B<K$**. Two explanations of the same word agree on at least $n-2t$ primes. Their difference is a multiple of a product at least $K$. For sharpness, 0 and $K$ coincide in the first $n-2t$ places. Split their last $2t$ coordinates evenly to obtain a word within $t$ of both.

For one shared phase let $Y$ be the CRT integer of the received residues, so the observed phase is $Y/M$ turns. By CRT a corruption adds a fraction $r/D$ modulo one, where $D$ is the product of the affected primes. When every listed change is nonzero this is in lowest terms. Two distinct offsets differ by at least $K/M$ on the circle since their joint denominator divides the product over at most $2t$ primes. Therefore the **sharp uncertainty radius for identifying the error offset from the shared phase** for $1\le B<K$ is

$$\rho=\frac{K-B}{2M}\quad\text{turns, with strict error below }\rho.$$

Indeed the arcs of valid messages have length $B/M$. The split witness above has CRT integer $R$ and is reachable from zero. Its difference from the codeword for $K$ is another allowed error. Apply that second error to $B$ to obtain $R-K+B$ modulo $M$. At the midpoint of the short gap the observations are indistinguishable. This radius concerns choosing a correction to apply to the stored rings. If the rings themselves are gone and the goal is to read the exact message from the phase alone, adjacent clean messages already force a strict radius of $1/(2M)$, attained by rounding to the received grid and decoding. Taking more harmonics of an already uncertain scalar cannot distinguish those inputs.

## A. Direct product harmonics

Center the phase at $u=(Y-B/2)/M$. For every set of $t$ primes, use its product $h$ and accept when distance from $hu$ to the nearest integer is strictly below $hK/(2M)$. At least one set contains the faulty coordinates. Its harmonic folds the offset to an integer, and its residual is below threshold even with shared phase error below $\rho$. For a set missing any error, the residual before message displacement is at least $1/(D/\gcd(D,h))\ge hK/M$. Thus every accepted set gives the same correction. Subtract $(M/h)\operatorname{round}(hu)$ modulo $M$ from the received word, or apply the residue shifts directly to the rings.

This generalizes the [prime harmonics](Harmonics.md). It uses $\binom nt$ tests and maximum order the product of the largest $t$ primes. For polynomially bounded primes these grow at most polynomially for fixed $t$. When $t$ is a positive fraction of $n$, the test count grows exponentially. This cost applies specifically to this design.

## B. Multiple coarse measurements

Assume independent access to ring phases $y_i/p_i$. Write $a_i=(M/p_i)^{-1}\bmod p_i$ and $L=\lceil\log_2 M\rceil$. For $0\le j<L$ form the product of the individual ring phasors to powers

$$w_{ji}=\operatorname{centered}(2^ja_i\bmod p_i).$$

Ideally its phase is $2^jY/M$ modulo one. Reduction of exponents works **before** mixing because the inputs lie on prime grids. A real local error is multiplied by $w_{ji}$. This requires $L$ composite readings, at most $nL$ weighted terms and local order at most $(p_n-1)/2$. For polynomially bounded primes, $L=O(n\log n)$, so there are $O(n^2\log n)$ weighted terms even for $t$ proportional to $n$. Binary powering and product trees also have polynomial cost.

Let every local error be at most $1/(8\sum_i(p_i-1))$ turns, and allow an additional $1/32$ turn per mixed reading. Rounding each reading to one of eight bins adds at most $1/16$. Total error is at most $1/16+1/32+1/16=5/32$ turn. Starting at the highest index, halve the estimate and choose the closer of the two possible halves to the next lower reading. The correct half is within $5/64+5/32=15/64<1/4$, so the choice is unique. Error halves on every step. Finally rounding to the $M$-grid recovers **the corrupted word**, with error below half a grid step. Large integer precision is used digitally.

The simpler baseline is to read each ring directly within $1/(2p_n)$ turns and compute its CRT integer. Both routes still need to correct the wrong symbols. The baseline needs local sector resolution, while the mixed route uses eight bins per composite reading.

## C. Recover the message without enumerating faulty sets

For each prefix left after dropping 0 through $2t$ of the largest primes, let $N$ be the remaining product and $z=Y\bmod N$. Approximate

$$\frac{2z-B}{2N}$$

by its nearest rational of denominator at most $\lfloor\sqrt{N/K}\rfloor$ using continued fractions. For a candidate $a/d$ require $d\mid N$, set $x=z-aN/d$ and check the range and distance to **all** received symbols. Return only a validated candidate.

**Why a prefix works.** Scan largest first, adding 1 for a good coordinate and subtracting 1 for a bad one. Cut just after a minimum running balance, counting the empty prefix too. At most $2t$ terms have been removed. In the retained sequence every initial balance is nonnegative, so each bad prime can be paired with a larger good prime preceding it. At least $n-2t$ good primes remain unpaired. If $D$ is the product of retained bad primes then $N/D^2\ge K$, since each pair contributes a ratio greater than one and the unpaired good primes contribute at least $K$. This argument is for the proof only. The implementation tries cuts without knowing which primes are bad.

At that cut $(z-x)/N$ has denominator dividing $D$. Its distance to the centered fraction is at most $B/(2N)<K/(2N)$. Distinct eligible rationals are separated by at least $K/N$ by cross multiplication. The nearest approximation is therefore unique and correct. The C++ implementation uses the last convergent within the denominator bound. The target is a convergent by Legendre's criterion, and any later eligible convergent would be closer, contradicting uniqueness. The Python implementation uses exact bounded rational approximation.

This uses at most $2t+1$ continued-fraction runs on $O(L)$-bit integers with polynomial validation work. It builds on classical Chinese remainder code decoding, including the product-of-errors criterion in [Goldreich, Ron and Sudan](https://www.wisdom.weizmann.ac.il/~oded/PSX/crt.pdf) and the broader [Guruswami, Sahai and Sudan treatment](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf). No priority claim is made.

## Reversibility

The number of possible received words for one message is

$$V=\sum_{|S|\le t}\prod_{i\in S}(p_i-1).$$

An injective repair leaving the same corrected symbols needs at least $\lceil\log_2 V\rceil$ residual bits. A suffix count table with $O(nt)$ entries ranks the sparse error vector in precisely this many bits. XOR its rank into a blank record, then subtract the unranked changes. Undo adds the changes back, recomputes the rank on the restored word and clears the record by XOR. This also defines a permutation on nonblank states, with unused ranks acting as zero shifts. The implementation tests the discrete map. It does not reverse sensor noise, implement physical reversible gates, or count temporary computation and uncomputation workspace.

## Evidence

All rows below use the first $n$ odd primes and $B=10920$. The precision columns quantify different measurement models. Each row has 100 seeded trials with local phase errors at both signs of the stated bound. We also tested the full capacity of seven rings at two errors and 63 rings at 15 errors.

| Rings | Faults | Product tests | Mixed readings | Single phase radius, turns | Sufficient local error, turns | Record bits |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 1 | 7 | 23 | 4.22e−4 | 1.84e−3 | 7 |
| 9 | 2 | 36 | 32 | 6.33e−7 | 1.06e−3 | 13 |
| 11 | 3 | 165 | 42 | 5.52e−10 | 6.79e−4 | 20 |
| 15 | 5 | 3,003 | 64 | 1.26e−16 | 3.43e−4 | 35 |
| 21 | 8 | 203,490 | 101 | 1.27e−27 | 1.63e−4 | 59 |
| 31 | 13 | 206,253,075 | 168 | 7.79e−48 | 6.88e−5 | 103 |
| 63 | 29 | 759,510,004,936,100,355 | 416 | 2.10e−122 | 1.42e−5 | 262 |

The nine-ring integer sweep tested both routes on **65,602,447** cases (10,921 messages times 6,007 fault patterns), including recovery and reapplication of each error. The mixed route reconstructed ideal dyadic readings from the exact packed integer here. The first prefix sufficed 48,478,319 times, dropping one prime sufficed 17,124,128 times. The C++ run uses 128-bit intermediates for products beyond signed 64-bit range. The separate complex experiment tested the direct product readout on all patterns at 0, 5,460 and 10,920.

### Noise test

Each entry below counts exact message recoveries per 1,000 seeded trials, with exactly $t$ substitutions and independent Gaussian local jitter of standard deviation 0.001 turns. The mixed and individual routes share the same prefix decoder. The direct route reads the corrected sectors without a second decoder.

| Rings / faults | Mixed | Individual | Direct |
|---|---:|---:|---:|
| 9 / 2 | 1,000 | 1,000 | 0 |
| 15 / 5 | 1,000 | 1,000 | Not run |
| 31 / 13 | 76 | 1,000 | Not run |
| 63 / 29 | 0 | 543 | Not run |

At 0.0001 turns both digital routes passed all 4,000 trials. The mixed route also recovered every corrupted integer with simultaneous signed local errors at the design limit and 1/32 turn of extra tap bias. These are numerical tests, with no model of correlated drift, hardware calibration or physical error rates. Individual readout is the preferred baseline when available.

### Reproduce

* **python3 check_scaling.py** uses the standard library and runs under CI. It checks every support for the balancing lemma through 21 rings and tests the reversible map including arbitrary records. The [Lean module](Scaling.lean) verifies seven component lemmas on cuts, pairing, rational separation, phase lifting and inversion. The complete argument is written above.
* **g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all scaling_exhaustive.cpp -o sweep && ./sweep** runs the nine-ring sweep separately.
* **OPENBLAS_NUM_THREADS=1 python3 scaling_noise.py** produces the separate NumPy results. [Raw counts](scaling_noise.json) include all six noise levels.
