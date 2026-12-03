# Does a critical quartic probe beat the two-source collision law?

The private Math work asks about phase-preserving Fourier measurements of near-colliding sources, not scalar intensity-only recovery. [Liu–Ammari](https://arxiv.org/abs/2212.00536) already establishes the two-positive-source cubic detectability law in the usual band-limited model. This note changes the observation contract and asks what happens if a *normalized frequency weight* is widened in the critical superoscillation profile. Treating a spatial intensity profile as an available frequency weight is a mathematical experiment, not a hardware assumption or a way to evade a fixed-bandwidth theorem.

[Bhat–Ghosh–Swain, §5, Theorem 5.2 and Proposition 5.3](https://arxiv.org/html/2611.24336v1#S5) derives the critical longitudinal N^(3/4) and transverse N^(1/2) scales with global intensity convergence and compares with [Berry–Shukla's earlier quartic transition](https://michaelberryphysics.wordpress.com/wp-content/uploads/2013/06/berry445.pdf), §6. We use only the exact Aharonov–Berry modulus and Gaussian envelope. Quartic criticality is not new here.

## A critical detuning window with weighted convergence

Fix b>0 and real κ. Define a probability probe w_N(t) by normalizing the density
```
exp[−(b+κ/sqrt(N)) t²/N] (1+b sin²(t/N))^N ,
```
for large enough N that the quadratic Gaussian coefficient is positive. If Y_N=t/N^(3/4), its density converges, also in every polynomial-weighted L¹ norm, to normalized exp(−β y⁴−κ y²), with β=b/3+b²/2.

Proof: D(s)=b s²−log(1+b sin² s)=β s⁴+O(s⁶). It is strictly positive off zero by sin²s≤s² and log(1+x)<x for x>0, and has quadratic growth at infinity since the logarithm is bounded. Compactness and the Taylor coefficient give D(s)≥c min(s⁴,s²) for some c>0. The scaled exponent is exactly −N D(N^(−1/4)y)−κ y²; on the tails it is bounded by −c min(y⁴,sqrt(N)y²)+|κ|y². Outside a sufficiently large fixed interval, for all sufficiently large N, this is at most −c' y² even for negative κ. The same bound handles all polynomial weights. Dominated convergence gives the result and the limiting normalizer. For fixed κ a rate O(N^(−1/2)) also follows in each polynomial-weighted norm: on |y|≤N^(1/24), the exponent remainder is O(N^(−1/2)|y|⁶) with uniformly bounded magnitude; outside that interval both normalized tails decay faster than every power using the preceding Gaussian domination.

## Three exact regimes for any fixed atomic collision

Let δμ=Σ_j c_j δ_{z_j} with distinct real z_j, nonzero real coefficient vector c, and moments M_k=Σ_j c_j z_j^k. Suppose first nonvanishing moment is m, so φ(s)=Σ c_j exp(i s z_j) has leading coefficient i^m M_m/m!. This m is finite by Vandermonde. Scaling all source positions by h_N multiplies the phase argument from t to h_N t. Define E_N=∫|φ(h_N t)|² w_N(t)dt and ρ_N=h_N N^(3/4), h_N>0. Then:
```
ρ_N→0: E_N / ρ_N^(2m) → |M_m|² E(Y^(2m))/(m!)²;
ρ_N→ρ in (0,∞): E_N → E|φ(ρY)|²;
ρ_N→∞: E_N → Σ_j |c_j|² .
```
The first uses the real Taylor remainder bound |φ(s)|≤C|s|^m for all s and the weighted domination above. The middle is bounded convergence. In the last case replace Y_N with Y using unweighted L¹ convergence and expand φ times its conjugate; the mixed oscillatory integrals vanish by Riemann–Lebesgue. None of these regimes falsely requires knowing the phase of the source model from intensity measurements: φ is already the *difference of complex Fourier observations*, and E_N is its squared norm.

For the positive two-versus-two example μ=(δ_0+3δ_2)/4 and ν=(3δ_1+δ_3)/4, the difference has coefficients (1,−3,3,−1)/4 and φ(s)=(1−exp(is))³/4. The signal energy is 4 sin⁶(s/2). Its low-scale constant is E Y⁶/16; the high-scale limit is 5/4. The norm, rather than the squared norm, is still cubic in effective separation. The N^(3/4) scale reflects access to larger frequencies, not replacement of the h³ law.

Black-box observation budget check: at κ=0, unit RMS normalization makes the quartic sixth moment (3/4)[Γ(1/4)/Γ(3/4)]², about 6.565, versus 15 for the unit-variance Gaussian. There is a rigorous strict comparison without special-function numerics: strict log-convexity gives Γ(5/4)²<Γ(3/4)Γ(7/4)=(3/4)Γ(3/4)², and Γ(1/4)=4Γ(5/4), hence the quartic moment is <9<15. For this matched RMS cost, tuning to the quartic boundary **worsens** the leading cubic collision constant relative to Gaussian weighting. This does not claim that a Gaussian is the optimum over arbitrary distributions with a second moment.

In the product case of a critical axis and a transverse fixed quadratic form, the rescaled law factors into Y_N and a fixed Gaussian Z. For a collision direction with longitudinal cosine u_∥ and transverse component u_⊥, its phase is h_N[N^(3/4)u_∥Y_N+N^(1/2)u_⊥·Z]. For near-transverse directions the two terms have comparable scaling only at |u_∥| of order N^(−1/4). This is a model-specific orientation discriminator, not recovery of an arbitrary vector source.

## Checks and next question

The code checks the moment cancellations exactly and runs noncertified Simpson controls for κ∈{−1,0,1}, N∈{64,256,1024,4096}, and low, transition and high regimes. At ρ=32 the computed energies are all close to 1.25. The theorem rather than the simulation supplies convergence. No global novelty claim. Next test if any weighted-probe gain survives a matched finite bandwidth or an explicit channel/noise model, rather than treating greater sampled frequencies as free.

```js
const cs=[1n,-3n,3n,-1n],mom=k=>cs.reduce((a,c,j)=>a+c*BigInt(j)**BigInt(k),0n);
if([0,1,2].some(k=>mom(k)!==0n)||mom(3)!==-6n)throw "cubic";
const signal=t=>4*Math.sin(t/2)**6;
function measure(base,kap,N,mode,rho){
 const s=mode==="finite"?N**.25:1,B=base/3+base*base/2,S=16000,h=16/S;let Z=0,M2=0,M6=0,E=0;
 for(let k=0;k<=S;k++){
  const y=-8+k*h,u=y/s,w=k===0||k===S?1:k%2?4:2;
  const q=(mode==="finite"?N*(Math.log1p(base*Math.sin(u)**2)-base*u*u): -(B*y**4))-kap*y*y;
  const m=w*Math.exp(q),z=y*y;Z+=m;M2+=m*z;M6+=m*z*z*z;E+=m*signal(rho*y);
 }
 return {M2:M2/Z,M6:M6/Z,signal:E/Z,gain:(E/Z)/(rho**6/16),normalizedSixth:(M6/Z)/(M2/Z)**3};
}
const a=[-1,0,1].map(kap=>{
 const lim=measure(1,kap,1,"limit",1), n=[64,256,1024,4096].map(N=>[N,measure(1,kap,N,"finite",1).signal]);
 const small=measure(1,kap,4096,"finite",1/64),large=measure(1,kap,4096,"finite",32);
 return {kap,limit:lim,n,small,large};
});
console.log(a);
```
