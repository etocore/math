# Frequency quantization: exact robust horizon and sensitivity floor

November 25, 2026. Follow-up to the harmonic guard for the centered two-versus-two Fourier chord with a calibrated linear phase nuisance. Here only the fourth frequency is rounded; the harmonic triple must stay exact. Set y=t/3=hΩ/6 and take absolute frequencies x=(1/3,2/3,1,α/3) with 1≤α≤2. Use the respective pair masses ((10+α²)/32,1/4,(6−α²)/32,1/4), keeping E[x²]=1/3 without changing bandwidth. Let E(t)=min_λ E[(sin³(tx)−λx)^2]; the chord energy is 4E(t).

**Uniform comparison.** For M=max(|sin y|,|sin αy|), M⁶/3600≤E(t)≤729M⁶. With w_i=p_i x_i² the three pair coefficients w_1 w_i/(1/3) are ≥1/324. The same harmonic identity as before gives sqrt(E)≥|sin y|³/24. The fourth pair gives |sin(αy)|³ ≤ α(6+24)sqrt(E) ≤60sqrt(E). The upper bound follows by choosing λ=0 and |sin(ky)|≤k|sin y|. This includes the complete finite-precision family.

**Exactly programmed rational ratio α=p/q (reduced, 1<p/q<2).** The first positive exact blind spot is y=πq, or t=3πq. Away from its origin/end collars, define
```
D(y)=max(dist(y,πZ),dist(p y/q,πZ)).
min_{π/2≤y≤π(q−1/2)} D(y)=π/(p+q).
```
For nearest integers k to y/π and l to p y/(πq), choose 1≤k≤q−1 even at ties. Then |pk−ql|≥1, while |pk−ql|≤(p+q)D/π. Conversely take 1≤k<q with pk≡1 mod q and let l=(pk−1)/q. At y=π(k−1/(p+q)), the two phase deviations are opposite and have magnitude exactly π/(p+q). This point lies in the strip and both are the nearest deviations. Since M=sin D with D∈[0,π/2], the energy's worst-case interior order is tightly Θ(q^−6) uniformly for 1<p/q<2. The constant in the phase margin is exact, not a claim of the exact minimizing energy.

**Guard uncertainty.** Perturbing α by ≤η changes D by at most η y, so before y=π/[2η(p+q)] the same strip retains at least half its phase margin, provided α stays in [1,2]. In particular choosing η≤1/[2q(p+q)] protects that margin all the way through the interior of the nominal first period. This is a frequency error model, not a phase-noise or measurement-error tolerance estimate.

For the intended α₀=√2 and worst-case absolute error δ≤0.1, the first possible positive exact blind spot over admissible realizations is t=3πQ(δ), where Q(δ) is the least denominator of a rational in [√2−δ,√2+δ]. It obeys
```
1/sqrt((2+sqrt(2))δ) ≤ Q(δ) ≤ 3/sqrt(δ).
```
Indeed any such rational has |p/q−√2|=|p²−2q²|/[q²(p/q+√2)]≥1/[(2+√2)q²]. Pell fractions from (1+√2)^n have error at most q^−2 and denominator growth below 3; choose the first with q≥δ^−1/2. Bandwidth and RMS are unchanged using the weights for the realized ratio. Even with fixed nominal masses, exact zero locations do not change because every weight remains positive. This is sharp scaling in this model: improving guaranteed separation range by a factor ten requires about a factor 100 in absolute ratio precision.

Checked 7,805 exact integer contact and RMS cases. For δ=10^−6 the least denominator is 985 (ratio 1393/985), so the earliest possible t is 2955π≈9,283.4. For δ=10^−8 it is 13,860. These are dimensionless separations and exact-zero horizons, not near-blind detection guarantees in real equipment. The model requires known center and undisturbed harmonic triple. Next: test jointly rounded harmonics or uncertainty in center; neither is covered.

Co-prime periods and remainder gaps already appear in [Xia–Wang, Phase Unwrapping and a Robust Chinese Remainder Theorem](https://www.eecis.udel.edu/~xxia/phase_unwrapping1.pdf), which estimates an unknown from wrapped phase observations. Here the CRT-style calculation is used only after the previous harmonic guard converts low profiled collision energy into simultaneous phase near-zeros. The arithmetic tools themselves are classical; this is a calibration result for the stated collision model.
