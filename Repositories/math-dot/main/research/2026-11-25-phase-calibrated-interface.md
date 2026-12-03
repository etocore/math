# Cancel inherited pole error with calibrated spectral phase

2026-11-25. Follow-up to [linked moment inversion](2026-11-25-linked-moment-inversion.md). Same dimension-minimal number of real scalar readings, now with independently known phase labels and ability to measure one prescribed real linear combination directly. Within this model the modification stabilizes even the weight ratios that made the three normal moments exponentially ill-conditioned. Not a statement about uncalibrated spectra, physical access to EFT coefficients, or literature priority.

## Design
In each child channel there are exactly two positive atoms at incoming x and outgoing y, in known alternating windows inside [η,1], η>0. Weights a,b∈[w,W], w>0. The known unit complex directions p,q satisfy |Im(conj(p)q)|≥σ>0. Let κ be the center of the incoming window, |x−κ|≤r, and |y−κ|≥d>0 throughout the outgoing window. Measure the real and imaginary parts of A1=p*a√x+q*b√y and the scalar R=B1+κ B0=a(x+κ)+b(y+κ). Do not count two separately acquired B readings as one. The first channel retains four normal moments. The design still has 3L+1 scalar observations, dimension-minimal when phases are external calibration rather than fitted degrees of freedom.

Solve the real 2×2 phase system for U=a√x and V=b√y. Define f(z)=(z+κ)/√z. For incoming estimate t clipped to its window, compute f(y_est)=(R−U f(t))/V, clipping that right side to f(outgoing window) before inversion. It is strictly monotone there, with |f'(z)|=|z−κ|/(2 z^(3/2))≥d/2. Divide U,V by the respective estimated square roots for weights. Exact data at t=x recover y and both weights.

## Proof of contraction and sharp controls
On the incoming window |f'|≤r/(2η^(3/2)); U/V≤W/(w√η). Therefore the noiseless interface map has Lipschitz constant at most λ=W*r/(w*η²*d), and λ<1 can be achieved by a narrow enough calibration window even when a/b>1. The interface derivative at truth, before clipping, is
```
dy_est/dt = −(a/b)*(y/x)*(x−κ)/(y−κ).
```
At x=κ, the exact identity f(t)−2√κ=(√t−√κ)²/√t yields quadratic inherited error, with nonzero quadratic coefficient at interior y. In contrast, taking R=B1 with the same known-phase A1 gives interface derivative −a/b, so phase separation alone does not rescue leftward or rightward propagation. Collinear phases (equal OR opposite) reduce A1 to one real coordinate, giving only two local scalars for a,b,y when x is exact; this acquisition then cannot be injective on an open local parameter box.

## Data and calibration error
Let |R error|≤ε and the complex A1 error have modulus ≤ε_A. If the true unit directions differ from the calibrated ones by at most δ in chord distance, their contribution to complex data mismatch is ≤2Wδ. Cramer's rule gives coordinate errors in U,V bounded by β=(ε_A+2Wδ)/σ. Put M=2/√η. The noisy inverse is the same projected one-dimensional inverse. Since f(t),f(y)≤M, its outgoing error is bounded by
```
[V/(V−β)] λ |t−x| + [2/d]*(ε+2Mβ)/(V−β).
```
This follows by subtracting f(y) at the input of the inverse and using nonexpansive clipping. If β≤w√η(1−λ)/2, the first coefficient is at most 2λ/(1+λ)<1. Iteration bounds all errors by a length-independent constant times ε+β, plus the geometrically attenuated initial error. Weight recovery is also uniformly Lipschitz on the fixed compact window box. Actual uncalibrated directions are not recoverable by counting them as free knowns.

## Checks and overlap
361 exact integer checks of the squared residual numerator for rational square roots. 50,000 noisy links with drift, nominal phase determinant .8 and weight ratios above 8, in alternating windows centered .25/.81 with radius .0002. The sufficient noiseless bound λ is .0621; max observed absolute node error below 8.7e−9 at component noise ≤1e−9 and angular drift ≤2e−10. At a=10,b=1, shrinking the seed error from .001 to .000125 made outgoing error divided by squared seed error approach 28.93 at x=.25,y=.81. Regression checks are not the proof.

This instantiates first-order nuisance orthogonality, a known principle ([Chernozhukov et al., §2](https://arxiv.org/abs/1608.00060)). Joint normal/anomalous seesaw identifiability is also established in other settings ([Broncano–Gavela–Jenkins](https://arxiv.org/abs/hep-ph/0210271)). Existing phase-linked support work allows arbitrary phases and finite positive competitors and does not require these windows or external calibration. The narrower contribution here is the explicit fixed-count design that cancels, rather than merely attenuates, inherited coordinate error.