# An unconditional bulk term in the sphere-energy locality assumption

This note follows the independent November [TerracedZonal paper](https://arxiv.org/html/2611.15783v1), not the different whole-osculating-block route in the [ProofAtlas Smale packet](https://www.proofatlas.ai/collaboration/smales-seventh-problem/). Lemma 4.1 gives the exact cyclotomic pair formula. Theorem 4.3 gives a scale relative to a conjecturally sharp benchmark only after assuming locality (A); it is not a polynomial-time construction proved to achieve the O(log N) true-optimum error asked in Smale's problem. Appendix F.2 separately identifies the rotation terms between terraces as one neglected component.

## Uniform unequal-population estimate
Restrict to a fixed bulk polar-angle band bounded away from both poles, and to pairs whose intervening rings are in that band. Assume the positive populations m_i chosen on that band satisfy m_i=Θ(√N), and |m_i−y_i|≤w with w=O(N^(1/3)), where |y_{i+1}−y_i|≤L=O(1). Use actual unrelaxed zonal heights (Eq. 9), and arbitrary phases. These bounds hold for the paper's Stage 1 candidate window before count repair in a fixed band: ideal population is proportional to the integral of sin(theta) over each strip, strip width Θ(N^(-1/2)), and shifting one strip changes the count by O(1). The estimate also holds for repaired populations wherever the same width bound is verified, without assuming the repair proof bounds the largest perturbation.

For two indices a<b, put d=b−a. The zonal identity telescopes exactly as
```
z_a−z_b = [m_a+2 sum_{a<i<b} m_i+m_b]/(N−1) ≥ c d/√N.
```
Since log ζ(z) = −atanh(z), we get log(ζ_b/ζ_a)≥z_a−z_b. If m_a≠m_b, their gcd divides the nonzero difference and is at most Ld+2w. Hence the exponent in the rotation coupling satisfies
```
lcm(m_a,m_b) log(ζ_b/ζ_a)
   ≥ c' √N · d/(Ld+2w)
   ≥ c'' √N/(1+w)
   ≥ c''' N^(1/6).
```
For any phase, |log|1−ρe^(iφ)||≤ρ/(1−ρ), with ρ the exponential of minus that exponent. The pair coefficient gcd(m_a,m_b) is O(√N). There are at most O(N) bulk pairs because each bulk ring contains Θ(√N) points. Thus the **total absolute rotation interaction of all unequal-population bulk pairs** is O(N^(3/2) exp(−c N^(1/6))), uniformly in phases. This isolates the term without locality (A), stochastic phases, or numerical extrapolation. It does not remove cross-terrace interactions between rings whose populations happen to be exactly equal.

## A certified far tail for all bulk populations
Even without m_a≠m_b, lcm(m_a,m_b)≥max(m_a,m_b)≥c√N. Therefore the same argument gives ρ≤exp(−c_0 d). Sum the convergent geometric series per row and use the O(√N) pair coefficient. The total absolute contribution from *all* bulk pairs at distance >D is O(N exp(−c_0 D)), so a logarithmic band gives any prescribed inverse-polynomial absolute error for this part, using O(√N log N) pair evaluations. For an individual actual height system one can compute a directly certified tail bound: after a first omitted ring b0, every later ρ≤(ζ_a/ζ_b0)^m_a and gcd≤m_a. Sum m_a q_a/(1−q_a) times the number of omitted rings with q_a=(ζ_a/ζ_b0)^m_a. That finite bound needs no bulk hypothesis. A fixed-width numerically accurate sum is not by itself an asymptotic absolute error bound.

## Remaining proof boundary
The closest precedents are the paper's Eq. 12 and qualitative localization discussion, and the [Diamond ensemble](https://arxiv.org/abs/1809.09416), whose expected-energy analysis uses independently phased coaxial rings. The calculation above is a direct consequence of the cyclotomic formula, but its uniform bound explicitly controls one of the pieces the locality assumption omits. To justify the full leading-order seam coefficient one must still control polar caps, repeated populations across terraces, and variation of the local aspect ratio. Neither the leading energy asymptotic nor a claimed improvement over the true optimum follows here.
