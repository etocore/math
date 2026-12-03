# Independent frequency drift keeps the sharp square-root horizon

November 25, 2026. Same centered two-versus-two Fourier chord and calibrated linear nuisance as the preceding notes. Let nominal radii a=(1/3,2/3,1,sqrt(2)/3), with pair masses p=(3/8,1/4,1/8,1/4). Each realized radius x_i is in [0,1] and independently satisfies |x_i−a_i|≤δ. Assume 0<δ≤1/384. For normalized separation t=hΩ/2 and actual frequency weights let E(t)=min_λ Σ p_i (sin³(tx_i)−λx_i)².

**Result.** For every allowed joint drift, there is no exact blind spot at any 0<t≤(384δ)^(-1/2). Conversely, there is an allowed perturbation with a blind spot by t=9π δ^(-1/2). Thus the exponent 1/2 is sharp even when all four frequencies can drift independently. The constants are conservative; neither an optimal constant nor measurement-noise robustness is claimed. The proof allows recalibrating the weights to keep RMS exactly at 1/3.

## Work before cubing

Put y=t/3, M=max(|sin y|,|sin(sqrt(2)y)|), and let v_i=sin(tx_i)/x_i^(1/3). The regression levels are g_i=v_i³. At the nominal radii the first three v's, with S=sin y and c=cos y, are 3^(1/3) S times
```
1, 2^(2/3)c, (4c²−1)/3^(1/3).
```
At least one of the last two differs from 1 by ≥1/6. Otherwise c is positive and c≤14/19, since 2^(2/3)>19/12. Then the last multiplier is at most (423/361)/(10/7)<5/6, using 3^(1/3)>10/7. It follows that the nominal diameter B=max |v_i−v_j| is ≥|S|/5. Also |sin(sqrt(2)y)| ≤ |v_4| ≤ B+3^(1/3)|S|≤9B. Thus B≥M/9.

For t≥1, the derivative in x of x^(-1/3)sin(tx) has magnitude ≤4t on [1/4,1]. (Use x^(-1/3)≤4^(1/3)<8/5 and x^(-4/3)≤4^(4/3)<32/5.) The perturbed diameter is at least M/9−8tδ, hence ≥M/18 if tδ≤M/144.

The previous Diophantine phase proof gives the slightly sharpened M≥1/(8y) for y≥1/3. In detail, take nearest integers k,l to y/π,sqrt(2)y/π. If not both zero, their quadratic norm gives M≥2/[5(1+sqrt(2))y]>1/(8y), using sqrt(2)|k|+|l|≤5y. If k=l=0, then sqrt(2)y≤π/2 and y sin(sqrt(2)y) increases with y in this interval. At y=1/3 the estimate sin u≥u−u³/6 gives y sin(sqrt(2)y)>1/8. Thus M≥3/(8t) and t≤(384δ)^(-1/2) suffices.

For real u,v, |u³−v³|≥|u−v|³/4. So the diameter estimate gives a strictly separated pair of regression levels. With w_i=p_i x_i² and r=Σ w_i, the variance identity yields E≥M⁶/(2^20·18⁶), since each w_i≥1/256 and r≤1. For 0<t≤1, monotonicity instead applies directly: g(x)=sin³(tx)/x has derivative t³ x sinc³(tx)[3tx cot(tx)−1]>t³/16 on [1/4,1], from sinc≥5/6 and u cot u≥cos u≥1/2. The first and third radii differ by at least 1/2, giving E≥t⁶/2^26.

The estimates hold for any probability weights p_i≥1/16. To restore exact RMS, transfer mass s=(1/3−Σ p_i x_i²)/(x_3²−x_1²) from the first nominal pair to the third, with sign allowed. Here |s|≤4δ, so all weights stay ≥1/16. The converse uses the subset of allowed errors with the triple untouched: replace a_4 by p/(3q) from a Pell convergent, choosing the first q≥δ^(-1/2). Its error is ≤δ and q<3δ^(-1/2); all phases are then integer multiples of π at t=3πq.

Tested the bound at 10,000 floating-point joint perturbations, recalibrating RMS in each. The pointwise proof, not this test, certifies the horizon. Prior uses of irrational ratios and CRT in deconvolution and phase unwrapping are cited in the two linked preceding research notes; they do not supply the calibrated regression argument. The useful step here is bounding in signed cube-root coordinates first: treating energy itself as globally Lipschitz loses the sharp exponent. No claim that this family identifies arbitrary pairs of sources or that the bound survives unmodeled nuisance directions.
