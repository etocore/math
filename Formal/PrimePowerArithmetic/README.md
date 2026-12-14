# Prime-power arithmetic

This directory is independent of the branching program project. It uses Lean 4.32.1 and Std.

## Starting point

[Arithmetic.lean](Arithmetic.lean) defines addition and multiplication from a family of binary observations with two marked points. The main result is `PartitionGeometry.hidden_ring`. The point identifiers must cover all integer values, and the layer identifiers must cover all prime powers. Both maps may have repetitions.

One bit for each pair and layer says whether the difference in scores reaches the full cutoff. The decoder compares rows to recover equality and uses unions of layers to recognize squares. It can use two squares to recognize a product. The proof starts at the explicit single-label score formulas. It does not construct an arithmetic tensor model or give height bounds.

Run from this directory with the pinned Lean toolchain and Python 3.10 or later.

```sh
lean -DwarningAsError=true Arithmetic.lean
python3 experiments/check_geometry.py
```

The [offline experiment](experiments/Arithmetic-Lab.html) needs a browser with JavaScript enabled. Download and open it locally. The Python [decoder](experiments/blind.py) receives opaque IDs and memberships. The test harness retains the answer key. Experiments on finite tables supplement the proof for the full integer line.

Julia Robinson's [Theorem 1.2](https://www.math.umd.edu/~laskow/713/Spring17/juliarobinson.pdf#page=4) is a classical antecedent on definability from successor and divisibility. No historical priority is claimed.
