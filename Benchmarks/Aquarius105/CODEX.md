# Local Codex assignment for PR 18

Run this on the Windows PC with the physical desktop RTX 4070. Work in etocore/math on research/aquarius-105-readout. Read Benchmarks/Aquarius105/README.md and this file first. The user wants real measurements, raw receipts and a defensible verdict. The GPU work is pending. Do not present the CPU tests or a GPU model as device evidence.

## Background you need

The previous AQ-8R simulation had one root, 32 children, 1,024 grandchildren, 32,768 leaf particles, two rounds, 2,114 particle passes, 695,506 AQ-8R cycles and 2,112 feedback writes. Its copy and uncompute operation is reversible. The whole original CPU program has no general inverse. The four-thread and sequential first-level runs matched. Its earlier matrix routing and binary-feedback studies used other workloads. Keep these historical controls out of the GPU speed ranking.

The optical cycle has 105 words. Its trit stays constant under +3 for 35 ticks. Every seventh read includes the full address. The original optical work tested calibration, jitter and 10,000-photon reads. Today's target is the noiseless digital interaction. A parent cannot infer a relation that was already lost. A joint observation before that loss can encode the required rank in three residue comparisons. In particular, (1,1) and (1,7) agree modulo 3 yet give ranks 105 and 3,675. The first restricted experiment used (1,1), (1,5), (5,1), (5,5) with 105 common masks each. Every mask worked but that did not generalize to arbitrary words. All details, formulas and source links are in README.md.

The reported 8.702 vs 8.691 billion evaluations/s at roughly 181 W and the historical 202M and 329,252,864 resident-state checks came from different work. Ignore them as baselines. The older report suggested a conventional energy advantage despite similar throughput. Measure both metrics independently. A ratio of ideal optical phase gaps near 210 is not a hardware prediction.

## Run these steps

1. Use a clean clone or worktree for branch research/aquarius-105-readout, preserving all local changes. Record git rev-parse HEAD and git status --short. If a newer local benchmark exists, identify its actual input/output contract before using it. Keep this seven-route comparison. Do not merge the PR, publish raw system logs or edit unrelated work.
2. In Windows PowerShell, from the root of that checkout, run each command below. Check the exit code after each. Use a fresh environment. Select an installed 64-bit Python 3.12 if the py launcher is absent. Leave power limits, clocks, drivers and desktop settings alone. If other GPU jobs are active, record that fact. Do not kill them.

~~~powershell
Set-Location Benchmarks/Aquarius105
nvidia-smi --query-gpu=index,name,driver_version,memory.total,memory.free,power.limit,temperature.gpu --format=csv
py -3.12 -m venv .venv4070
$py = ".\.venv4070\Scripts\python.exe"
& $py -m pip install -r requirements.txt
& $py -c "import cupy as cp; cp.show_config()"
& $py suite.py --smoke-only
~~~

3. Replay the separate original CPU fixtures if Node 24 is available. Allow several minutes. The restore script verifies each pinned blob. If access to raw GitHub is blocked, extract the upstream directory from the exact verified archive beside nested/verify.mjs. When offline, record the missing piece and proceed with the self-contained GPU run. If the replay fails, investigate the source hash, Node version and fixture difference separately.

~~~powershell
& $py nested/restore.py
node --version
node nested/verify.mjs
~~~

4. After a successful CUDA smoke test, run the full regular suite. Each invocation creates a fresh results directory. Keep it. If only the optional telemetry fails, preserve the validated timings and say which metrics were unavailable. If the standard NVIDIA driver or runtime is incompatible, diagnose the precise error. Try a compatible CuPy CUDA component package in a separate isolated environment if appropriate. Do not change system drivers. Never emulate a GPU for a result.

~~~powershell
& $py suite.py
~~~

5. Once the main report is safe, run the two additional large controls individually if memory permits. The trace is too large at those sizes. Use fresh suffixes for any repeated runs.

~~~powershell
& $py run.py --size 202000000 --compact --rounds 7 --seconds 2 --out results-large202
& $py audit.py results-large202
& $py run.py --size 329252864 --compact --rounds 7 --seconds 2 --out results-large329
& $py audit.py results-large329
~~~

6. Inspect results for hash mismatch, throttling, clock drift, wall windows shorter than one second, missing or mixed energy sources and unusual dispatch delays. If a comparison looks close or inconsistent, repeat at the largest normal size with a second seed and longer blocks, then audit it. If Nsight Compute is installed and profiling is permitted, collect measured DRAM bytes and kernel statistics separately from timed runs. Keep logical bytes and measured DRAM traffic separate. Record when no counters were available. For a surprising advantage, inspect generated code, check for compiler folding, caching and Python dispatch overhead. Preserve pre-fix results if you change any code and rerun all affected routes.

~~~powershell
& $py run.py --size 16777216 --seed 713022 --rounds 11 --seconds 4 --out results-repeat
& $py audit.py results-repeat
~~~

## Deliver

Return the commit, exact commands, actual device, validation results, workload sizes, raw local paths, and a readable table for every route. Show median ns per pair, MAD, pairs/s, transfer-inclusive ms, scratch bytes, logical bandwidth, board watts, nJ/pair and power measurement method. Include paired intervals and ratios versus the full trace, initial checkpoint, staged conventional comparator and fastest flat baseline. Identify any skipped case explicitly. The primary fair comparison uses equal outputs, with a separate discussion of the additional integrity work in trace. A gain only over the 80-byte trace is evidence for reducing communications. Treat a statistical tie as inconclusive. No speed or energy claim is predetermined.

Package the report and receipts locally, including the extra compact and repeat runs if performed. Review environment metadata before sharing. Keep raw files out of public Git history. If a code fix is needed, make a focused commit on the PR branch and preserve a small sanitized benchmark summary for review. Leave PR 18 open.
