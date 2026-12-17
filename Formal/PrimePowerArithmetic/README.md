# Prime-power arithmetic

**How little of the displacement table can we keep and still recover arithmetic?** Start with [One bit per pair](OneBit.md). On the entire integer line, keep whether the hits in each prime chain pair off. This is a symmetric graph marking exactly the square gaps, including zero. The decoder receives no numerical coordinates, prime names or distances.

| Available information | Result | Where to look |
|---|---|---|
| Square-gap graph and names for zero and one | Fixed formulas recover order, addition and multiplication on the original points, even with duplicate identifiers | [Lean proof on opaque identifiers](SquareHidden.lean) |
| Same graph with no marked points | A copy of the ring on equivalence classes of pairs, the smallest possible tuple length in this model | [Lean construction](Unmarked.lean) and [lower bound](OneBit.md#no-marks-at-all) |
| Only first-power congruences, compressed to one bit per triple | First-order arithmetic on the line with two marks | [Written proof](PrimeOnly.md) and [Lean recovery of the prime layers](PrimeRows.lean) |
| Whether any prime hits on a nonzero gap | An algorithm for the integer path, with a sharp error threshold on finite intervals | [Window theorem](Window.md) and [Python decoder](experiments/unit_path.py) |
| Finite Aquarius clocks with hidden labels | Sharp calibration count for passive reunions. Synchronized hits recover both operations with two marks across coprime channels | [Trajectory theorem](TrajectoryRing.md), [Lean](TrajectoryRing.lean) and [checks](check_trajectory_ring.py) |
| Unordered Aquarius trajectories | Signed height and a resolved winding select a neighbor. The undirected ring alone leaves a reflection | [Orientation](Orientation.md), [Lean](Orientation.lean) and [Pass D replay](replay_pass_d.mjs) |
| Simultaneous Pass D particles | Three ranges per particle and the built-in phase pattern select a neighbor without signed height | [Distance test](DistanceFrame.md), [Lean](DistanceFrame.lean) and [packed replay](replay_distances.mjs) |
| Designed Pass D offsets across seven primes | Same readout tolerates any seven missing rays in the ideal model. Redundant residues correct one bad channel | [Phase design](PrimeGeometry.md), [Lean](PrimeGeometry.lean) and [comparison](replay_primes.mjs) |
| Coupled prime oscillators | One-period output or reversible three-stage in-place correction with an error record | [Resonance model](Resonance.md), [Lean](Resonance.lean) and [ODE tests](resonance_flow.py) |
| Prime harmonic correction | Seven periodic tests replace 69 stored centers. Compare exact and smooth correction with reciprocal feedback | [Harmonic design](Harmonics.md), [Lean](Harmonics.lean) and [simulation](harmonic_flow.py) |
| Multiple faulty rings | Exact capacity and precision limits, product harmonics and a reversible multiscale decoder | [Scaling law](Scaling.md), [Lean](Scaling.lean) and [tests](check_scaling.py) |
| Local autonomous repair | A single trigger routes the phase through resonant neighbors, writes an error record and clears the bus | [Model and limitations](LocalChain.md), [Lean](LocalChain.lean) and [ODE](chain_flow.py) |
| Coupling errors | Odd-period readings cancel static exchange errors before correction. Cleanup alone preserves the mistakes. | [Derivation and tests](Echo.md), [Lean](Echo.lean) and [simulator](echo_flow.py) |
| Time-varying coupling | A simultaneous reference cancels common drift. Exchanging roles suppresses differential error. | [Reference model](Reference.md), [Lean](Reference.lean) and [equations](reference_flow.py) |
| Dynamic environment | Shaped exchange restores the data while the environment advances. Frequency error leaves a measurable trace. | [Equations and limits](Environment.md), [Lean](Environment.lean) and [tests](environment_flow.py) |
| Unknown link frequency | Reversible phase sensing, paired exchange and cleanup with a frequency that can change between transfers | [Calibration](Calibration.md), [Lean](Calibration.lean) and [simulation](calibration_flow.py) |
| Drift during an exchange | A matched oscillator cancels shared frequency drift continuously. Repeated loops reduce sensitivity to mismatch, with limits on clock cleanup. | [Derivation](Tracking.md), [Lean](Tracking.lean) and [simulation](tracking_flow.py) |
| Independent angular drift | Varying the clock speed produces a reversible swap and clears clock momentum. The direct swap tolerates larger gain errors in the sweep. | [Derivation](PacedClock.md), [Lean](PacedClock.lean) and [simulation](paced_flow.py) |
| Coupling strength | Five rotations with inverse routing give a 4.48% static gain guarantee across the nine-ring input set. Uniform timing also works. | [Derivation](Composite.md), [Lean](Composite.lean) and [tests](composite_chain.py) |
| Other choices of a distance bit | Necessary diameter conditions and a construction with arbitrarily sparse allowed gaps | [Diameter proof](Diameter.md) |

The amount of information retained differs from the cost of acquiring it. The [raw-query obstruction](OneBit.md#different-costs-and-different-questions) explains why a finite number of individual layer queries cannot always decide even a specified sum on the unbounded line.

The earlier work on the eight announced groups of problems remains below for reference. **None of those groups is reproduced here in full.** No historical priority is claimed.

## What the tensor and Witt constructions have in common

[Follow the four-cycle into arithmetic](Crossing.md) traces the common starting point of the rational $abc$ and ERH constructions. On integral inputs the unrestricted signed test agrees with the dyadic modular test. Applying the modular-flat and shared-label results of *Arithmetic tensor geometry* gives an explicit lower bound for both crossing tests. The proof is written and takes those external theorems as inputs.

[Which Witt digits survive in the flags?](WittPaths.md) derives a single limiting intersection rank for the first differing digit of two truncated Witt vectors. For a triple packed into one line, a fixed shear gives an exact midpoint test at threshold zero. The rank alone preserves extra symmetries. Labeled shears recover addition and multiplication on encoded classes. [WittKernel.lean](WittKernel.lean) checks the abstract scalar separation argument with explicit hypotheses. [Finite checks](check_witt_paths.py) exercise carries and shears. Neither result identifies the unpublished definition of absolute shtukas.

## The shared Gaussian and the OpenAI comparison

[From displacement to a finite abelian code](ResidueCode.md) records the earlier one-geodesic formula and gives a finite code whose collinear cut price recovers it after normalization. It works even at primes dividing a nonzero minor. The distinction between **one shared Gaussian** and **unrelated labels** is essential. The score translation uses OpenAI's Gaussian cut formula. The identification with the local lattice model uses additional hypotheses listed in the note.

### Midpoints and exact tensor conversion

[Two cuts determine the cost of changing a congruence](MidpointTensor.md). For a four-party graph tensor that retains the input, the anchor rank and one two-leaf rank characterize conversion between arbitrary powers, including the exact number of direct summands and the best relative Frobenius error. At depth 65, changing an exact midpoint into a last-digit mismatch costs 131 input factors for 130 outputs. The reverse works one for one.

[What survives a common threshold?](MidpointFrame.md) proves a limit on extracting this information from the restricted tests. With three equidistant labels at one threshold, even arbitrary meet/join words have permutation-invariant ranks. A measurement using full filtrations and an extra independent slot distinguishes the middle label. [What the transfer list sees](TransferSymmetry.md) gives a family at the intermediate prime-avoidance step with $2^{32420}$ midpoint patterns and the same eight residue ranks. Adding a named singleton intersection per bit recovers the pattern within the original transfer budget. The specialized rational $abc$ inputs remain a separate question.

[Can weighted incidences recover the joint rank?](WeightedIncidence.md) Two reflected stage columns give joint ranks $m$ and $m^2$ with identical transfer data. A comparison that keeps both possibilities forces its lifted norm to vanish. The [finite tests](check_weighted_incidence.py) include a one-choice control where the norm condition succeeds.

[MidpointImage.lean](MidpointImage.lean) proves the congruence image criterion and [MidpointDigits.lean](MidpointDigits.lean) proves the digit reconstruction used in the conversions. [TransferSymmetry.lean](TransferSymmetry.lean) checks grid reindexing, recursive transport given atom transport, and the scalar midpoint test. The tensor theorem, filtration arguments and application to the arithmetic source are written proofs.

## What changes with three labels

The [mixed-label argument](MixedLabels.md) separates three independent bits from two independent bits and their XOR. The pairs look identical. The three-way measurements differ, and in the XOR case even an arbitrary shared vector of random offsets cannot reproduce the five scores. In the strengthened model the obstruction holds at every prime. The proof uses the stated filtration identities. [The finite parity example](ParityMax.md) isolates a simpler ambiguity in the pair data.

The [common-frame calculation for rational abc](CommonFrame.md) shows where a simultaneous Gaussian law **is** justified by extra source structure. It gives the exact rank of a large intersection and a residue criterion allowing several shears to be handled together.

[Two conflicting residues](Sector.md) produce a rank discrepancy above 49% of the common meet at depth zero. The next restriction in the source erases this example. [After restriction](Quotient.md), affine symmetry reduces the two-integer measurement to a table indexed by valuation depth. It also gives a bound on the error of [replacing many labels by one](Quotient.md#replacing-many-labels-at-once).

## Local formulas and their scope

1. [Four rules force the local score](Rigidity.md). With one common label, normalization, monotonicity, translation and prime scaling determine the answer for every integral matrix containing the identity, even with real offsets. The proof reduces to Smith normal form and a flag over a finite field. This supplies the equal-label local formula that the Lean decoder takes as input.
2. [A sharp half-entropy bound](Entropy.md). For these minor scores, also allowing a shared random perturbation of offsets, the entropy coefficient in the weighted comparison can be reduced from one to one half. A two-row example proves sharpness. The argument uses classical matrix scaling. The XOR example above excludes this representation in general. The half-entropy argument remains valid within its stated class.

Both are written proofs with exact test programs. [Source evidence](traces/README.md) separates imports across 56 proof modules from paths through four exported proof values. [The 41-statement index](sources/README.md) gives the exact scope of the targets.

## Progress by problem

| Group | Result here | Work still required |
|---|---|---|
| 1. abc and Szpiro | [Rational abc](Abc.md) for cube-free larger terms, two failed shortcuts and [sharp estimates for grouping prime powers](Compression.md) | Control the height for unrestricted sums, then the number-field and discriminant statements |
| 2. Effective Roth and subspace theorem | [Effective separation for irreducible quadratics](Roth.md), including a discriminant test using incidence | Approximation in degree at least three and the subspace estimates |
| 3. Effective Mordell and Shafarevich | [All rational points on an explicit genus-two family](Mordell.md) by quartic descent, with the cleared equations in Lean | General curves, number fields and bounds on models |
| 4. Vojta and Bombieri–Lang | [Three marked points on the rational line](Abc.md#the-link-with-vojta) on a restricted set of inputs. The [genus-two family](Mordell.md) also gives explicit non-density there | General exceptional sets, heights and truncation estimates |
| 5. Zilber–Pink | [A torus calculation](Toric.md) with exact torsion counts for a monomial family, plus [a fixed height model](ToricHeights.md). The adjugate certificate is in Lean | General mixed data and effective model bounds |
| 6. Candidate absolute shtuki | [A shared filtered object and local laws](traces/README.md) traced in the source | No separate target among the 41 identifies this term. A complete construction and author identification are absent |
| 7. ERH, Artin and Dedekind | [Two zeta identities conditional on Artin holomorphy](Analytic.md), with an unconditional cubic example and the partition kernel in Lean | Analytic continuation in general and the zero-location estimate |
| 8. Skolem and other applications | [Modular certificates](Skolem.md) and [exact affine tails](AffineSkolem.md), including a zero at index one million and limitations of modular testing | Guaranteed decisions and output bounds for every recurrence, plus the other corollaries |

## The original full-table decoder

[Arithmetic.lean](Arithmetic.lean) defines addition and multiplication from a family of binary observations with two marked points. In `PartitionGeometry.hidden_ring`, point identifiers cover all integer values and layer identifiers cover all prime powers. Both maps may have repetitions. One bit for each pair and layer says whether the loss reaches the full cutoff. The decoder compares rows to recover equality and uses unions of layers to recognize squares. It uses two squares to recognize a product.

These are definitions on the full integer line. The [offline experiment](experiments/Arithmetic-Lab.html) and [Python decoder](experiments/blind.py) test finite tables with scrambled identifiers. Download the HTML to run it locally. Julia Robinson's [Theorem 1.2](https://www.math.umd.edu/~laskow/713/Spring17/juliarobinson.pdf#page=4) is a classical antecedent on definability from successor and divisibility.

## Reproduction

Use Lean 4.32.1 with Std and Python 3.10 or later. Run from this directory.

~~~sh
python3 verify.py
~~~

This compiles 44 modules into a fresh temporary directory with warnings as errors, checks 290 named axiom reports against the standard allowlist `propext`, `Classical.choice`, `Quot.sound`, and runs thirty-two offline scripts. `lake build` is also supported. The scope of the formal proofs is given in each note. The real and complex analysis, geometry and matrix arguments in the notes are separate written deductions.

The [source crosswalk](sources/README.md#reproduce-the-crosswalk) and [export reconstruction](traces/README.md#reproduction) have additional checks requiring the external snapshots. The scripts trace references and compare hashes. They do not certify the external Lean developments.

## Earlier application questions

The power-of-two example in [Abc.md](Abc.md) rules out a general bound that discards the primes occurring once. Single-prime assignments also hit exact limits in [Compression.md](Compression.md). The [simultaneous calculation](CommonFrame.md) now handles compatible residues. The first unknown distance after restriction is between labels zero and one on one depth-zero block at an interior threshold. In the rational abc source, the concrete step to isolate is the simultaneous vanishing and prime avoidance argument in `project-11/src/P/M56484.lean`, lines 90–101, used in `M03901.lean`. A bound that requires knowing the answer to abc beforehand would be circular.
