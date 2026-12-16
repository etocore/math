# Aquarius 105 joint readout on an RTX 4070

One query takes two resident child words in 0…104 and returns a byte encoding their joint image size. This is a digital benchmark with a controlled software boundary. The question is whether local comparison helps once we account for a strong conventional implementation and the cheapest valid checkpoint.

[Local Codex instructions](CODEX.md) · [CUDA kernels](routes.cu) · [Original CPU replay](nested/verify.mjs) · [Mathematical context](https://github.com/etocore/math/blob/6bd8b0eda0d29fd9c4767ee1a9e0737f084ce88b/Formal/PrimePowerArithmetic/WeightedIncidence.md)

## Design

For $x,y\in\mathbb Z/105$, the input to a pair of maps is the same $(t,s)$. The two outputs are $xt+2s$ and $yt+2s$. For each $t$ the second output ranges freely because 2 is invertible. Their difference ranges over the multiples of $x-y$. Consequently

$$
J(x,y)=105\cdot\frac{105}{\gcd(105,x-y)}
      =105\prod_{p\in\{3,5,7\}:\ x\not\equiv y\pmod p}p .
$$

At the child, add the difference of residues into a clean digit, XOR its nonzero test into an output bit, and subtract the difference again. The target bits for 3, 5 and 7 have weights 1, 2 and 4. Repeating with the same inputs undoes the XOR. Codes 0 through 7 mean ranks 105, 315, 525, 1575, 735, 2205, 3675 and 11025. A single ternary comparison misses 3,570 of 10,920 unequal ordered pairs. All three comparisons determine the rank on all 11,025 ordered pairs.

This computation requires both words before projection. Evaluations at $t=1$ with a shared offset $2s$ also suffice. Unrelated offsets need not cancel. [PR 17](https://github.com/etocore/math/pull/17) found an information obstruction after projection. Its eight transferred ranks can agree even when joint ranks differ. The direct weighted comparison then forces the lifted norm to zero. Sending a comparison result from inside the child changes the observation. This benchmark does not extract lost information from those eight ranks or solve the specialized rational abc case.

### What counts as the original

The earlier 105-word cycle uses $w\mapsto w+3\pmod {105}$ after each read, a trit every tick and the full word before ticks 0, 7, 14, 21 and 28. The paired GPU port instantiates this protocol for two children. It omits optical noise, photon decoding and file scrubbing. Both words return after 35 ticks. The trits and their difference are constant throughout the cycle. A single initial checkpoint suffices for this query. For that reason we benchmark both the full traffic and its task-specific simplification.

The original nested AQ-8R implementation is a separate CPU simulator with firmware, ABI particle passes and feedback. The original fixture harness is under nested/. Restore eight upstream files by their pinned Git blob IDs, then replay with Node 24. The initial root bytes are 69,52. Perturbing one grandchild changes them to 70,55. This is a regression test with a different output contract. It cannot supply a comparable GPU speed.

| Route | CUDA launches | Intermediate bytes/pair | Purpose |
|---|---:|---:|---|
| trace | 2 | 80 | 70 trits and 10 checkpoints, one byte per symbol. Parent checks the whole trace and returns the code. |
| checkpoint | 2 | 2 | Parent receives the two initial full words. |
| joint | 2 | 1 | Child exports a reversible comparison code, parent reads it. |
| direct_staged | 2 | 1 | Conventional residue comparisons with identical communication and launch count. |
| joint_fused | 1 | 0 | Local comparison with the parent copy fused. |
| flat | 1 | 0 | Direct conventional modular comparisons. |
| table | 1 | 0 | Conventional 105-byte lookup indexed by absolute difference. |

The full trace includes a consistency check and provides a stronger diagnostic than the other routes. Its speed ratio includes that extra work. The strongest timing controls are joint vs checkpoint and direct_staged, and joint_fused vs the faster of flat and table. Reducing logical traffic by a factor of 80 vs trace or 2 vs checkpoint does not guarantee a speedup. The compiler may simplify reversible expressions to the same instructions. The software gate map is reversible on input, target and restored scratch. CUDA memory stores, the host and the whole simulator are ordinary dissipative operations.

## Run

Use a desktop RTX 4070, 64-bit Python 3.12, a current compatible NVIDIA driver and an isolated environment. From this folder in PowerShell run the following in order, stopping on failure. No administrator rights or clock changes are needed.

~~~powershell
nvidia-smi
py -3.12 -m venv .venv4070
$py = ".\.venv4070\Scripts\python.exe"
& $py -m pip install -r requirements.txt
& $py suite.py --smoke-only
& $py suite.py
~~~

On Linux replace the launcher with python3.12 and use .venv4070/bin/python. The [CuPy installation guide](https://docs.cupy.dev/en/stable/install.html) describes the CUDA 12.x component wheels. Never mix two CuPy packages in one environment. If multiple 4070 cards are present select the intended CUDA device with --device INDEX. The suite checks the name and matches NVML by PCI bus ID.

The default suite uses 1,048,576, 4,194,304 and 16,777,216 pairs, nine paired rounds and a two-second target per timed block. Allow several minutes. Each round has new seeded inputs containing all ordered pairs, a CPU gcd oracle, rotating route order, warmup and calibration. The separate 11,027-pair smoke case exercises a non-multiple of the launch width. All output bytes, retained inputs, scratch round trips and the first 11,025 full transcripts are checked. Each size gets a separate process. Open the new results-* folder for REPORT.md and receipts.zip. Preserve partial results if a later run fails.

Use --large on the suite to also test 202,000,000 and 329,252,864 **pairs** without the full trace, or run just one extra size with run.py --size 202000000 --compact --rounds 7 --seconds 2 --out results-large202 and then audit.py results-large202. These are workload sizes only. They have different memory footprints and meanings from the earlier GPU state counts. The full trace would exceed the board's memory at these sizes. The runner rejects payloads above 70% of reported free device memory. Results directories must be new.

### How to read the receipts

- environment.json records device, package versions, source hashes, seed, memory and power-limit context. blocks.jsonl contains input-matched observations, output SHA-256, clock and temperature snapshots and power telemetry. summary.json computes medians, median absolute deviations and descriptive 95% paired bootstrap intervals. Each resampling unit is a round. Nine rounds give limited precision.
- CUDA events cover repeated resident launches including their device-side gaps. Python launch starvation can affect small kernels. A separate wall measurement includes host transfers and one invocation into preallocated storage. Logical GB/s counts bytes requested by the protocol per time, including scratch writes and reads. It is not a measured DRAM counter. The common allocation reserves space for the largest selected route. Per-route logical scratch appears in every block.
- [NVML](https://docs.nvidia.com/deploy/nvml-api/group__nvmlDeviceQueries.html) energy deltas are whole-board readings. If unavailable, integrate sampled board power at about 100 ms intervals and label the estimate. If neither works leave energy blank. Smoothed samples and unrelated GPU work can bias small differences. No idle subtraction. Use longer repeat runs for energy conclusions. Do not use smoke timings.
- No full GPU performance claim follows from CPU fixtures, CUDA compilation, logical traffic or simulated phase separations. The test has no optical apparatus and measures neither actual energy recovery nor consciousness, general cryptographic speed or discrete logarithms.

### Sources and provenance

| Source | Use |
|---|---|
| [Aquarius original engine](https://github.com/aquariuslab/computer/tree/274bd2b9a1f4435cca674fa5fd362c18f35e5f34) | AQ-8R and ABI CPU inputs. [Blob IDs](nested/source-blobs.json) and the upstream license are checked on restore. |
| [State contraction A0](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/StateContraction.lean#L44), [ternary gates](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/TernaryAlgebra.lean#L23-L26), [A14](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/Reversible.lean) | Observation, trit addition/subtraction and compute-copy-uncompute. The mod-5 and mod-7 extensions and GPU protocol are our design. |
| [A12 phase observable](https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/paper.tex#L540-L547) and [phase_reference.py](phase_reference.py) | Ideal phase controls. Three grids give a minimum normalized gap of 0.37651 vs 0.00179 for one 105-level grid. The ratio excludes physical gain, noise, optical power and sampling cost. |
| [Zhang v1.2, section 5](https://github.com/kzoacn/math/blob/cf77218a1476080a28a408160bd41e06e1025e93/preprints/A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026/build/secants.tex), [transfer symmetry](https://github.com/etocore/math/blob/6bd8b0eda0d29fd9c4767ee1a9e0737f084ce88b/Formal/PrimePowerArithmetic/TransferSymmetry.md), [Witt paths](https://github.com/etocore/math/blob/6bd8b0eda0d29fd9c4767ee1a9e0737f084ce88b/Formal/PrimePowerArithmetic/WittPaths.md) | Motivation for checking a relation prior to losing its labels. Zhang's elliptic-curve machinery is outside this benchmark. |

Original project files used to build these tests, with SHA-256 for offline comparison

- Aquarius-cycle-integrity-test.zip  aae095debb649a5cd6df22d2e312b85ff7582c029234b472fa1a8f12823e7aa6
- cycle.py inside it  a070d95a7d0f57dd29f2a887243485f915e89fcd20e7f7d435fa9efe2d20ccdb
- aquarius-recursive-machines-verified.zip  7261c37b52d09ef605fd67c28b9e74f68d9210ec599e3dcbfc019e8f2def1803
- Aquarius-joint-readout.py copied to phase_reference.py  b2d49bfac140da7e45a33cc715c7bcb2190180a2e4e917d80b69623a362b3f9f

The archived CPU replay uses no npm packages. The CUDA suite is self-contained and requires no private archive or access to the prior chat.
