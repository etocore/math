# Self-calibrating spectral chain at the dimension limit

2026-11-25. The phases need not be supplied. In a chain of L channels, each a positive two-pole spectrum, consecutive channels share the pole **and its phase**, but both weights in each channel vary independently. The poles alternate between two known sufficiently narrow windows inside [η,1] with distinct fixed centers. Weights are in [w,W], 0<w≤W<∞; each channel's phase pair has |Im(conj(p)q)|≥σ>0. The fixed design below uses 4L+2 real scalars, exactly the dimension: L+1 poles, L+1 phases, 2L weights. It is globally injective on this box and locally noise-stable with constants independent of L. The windows can depend on η,w,W,σ and the center separation. No known phases, chirality bit, or adaptive readings. Assumes direct access to the specified moment combinations.

Write u=a*p/√x, v=b*q/√y. A real kernel g applied to anomalous moments gives C_g=u*g(x)+v*g(y); C_0 below is C for kernel 1. Two real scalar quadratures per complex reading.

## Root: six scalars, both phase orientations
Read B0=a+b, B1=ax+by, C_0 and C_H. For x and y centers κ and ν, set H(z)=3s²−2s³, s=(z−κ)/(ν−κ). H takes values 0,1 at the two centers and both derivatives vanish. On sufficiently small windows H(y)−H(x)≥1/2. Given x,y, the two complex readings uniquely give u,v by a 2×2 linear solve.

Proof of global injectivity and stability: compare any two admissible tuples. Denote maximum displacement of the pole pair by d_x, the complex amplitude pair by d_u, the readings by e, and window radius by r. Subtract the two complex data systems, evaluating the coefficient matrix at the first node pair. Its bounded inverse, the upper amplitude bound, and the O(r) derivative of H give d_u≤C(e+r d_x), uniformly on the box. Hold the first tuple's positive |u|,|v| fixed. The map from (x,y) to normals is (|u|√x+|v|√y, |u|x^(3/2)+|v|y^(3/2)). Its center Jacobian has determinant 3|u||v|(ν−κ)/(4√(κν)), bounded away from zero in magnitude. The segment-averaged Jacobian differs from that center matrix by O(r), so its inverse is uniformly bounded. Changing amplitude moduli changes normals by O(d_u). Thus d_x≤C'(e+d_u); absorb r d_x for small r. This proves a uniformly Lipschitz inverse on the image, no phase branch. For noisy root data select a nearest model point on the compact admissible root box, incurring at most twice the input error in data distance. Amplitudes give unit phases and weights with bounded error since |u|,|v|≥w.

## Child: four scalars and crossed error propagation
With κ the incoming center, read C_0 and C_g for g(z)=(z−κ)^2. Put L_p(z)=Im(conj(p)z). From incoming pole t and phase p_hat, set
```
g(y_est) = L_p_hat(C_g)/L_p_hat(C_0), projected onto g(outgoing window).
q_est = unit(C_g−g(t)*C_0).
v_est = (C_g−g(t)*C_0)/(g(y_est)−g(t)),  u_est = C_0−v_est.
```
Invert g on the single outgoing branch; clip t to its own window. Recover weights using |u_est|√t and |v_est|√y_est. Denominators and phase numerator are bounded away from zero at true data: |L_p(C_0)|≥wσ and C_g−g(x)C_0=(g(y)−g(x))*v. With sufficiently small noise/input errors the same holds uniformly, and g(y_est)−g(t)>0 by window separation.

Let pole and phase errors be absolute difference and chord distance, respectively. With data error ε, the two outputs satisfy
```
e_pole,next ≤ A e_phase + C ε
e_phase,next ≤ B r e_pole + C ε.
```
Indeed the first output ignores t exactly; subtract g(y) in the ratio, leaving (g(x)−g(y))*L_p_hat(u) in its numerator at exact data. The second output ignores p_hat exactly; its complex numerator moves from (g(y)−g(x))*v by (g(x)−g(t))*C_0, bounded by 2r|t−x|*|C_0|. Normalization is Lipschitz on this neighborhood. Constants can be fixed independently of r below a small initial bound. In the norm max(e_pole, 2A e_phase), the homogeneous gain is ≤1/2 if 2ABr≤1/2. Small enough ε keeps estimates inside the valid neighborhood indefinitely. At x=κ the latter drift is exactly quadratic in t−x, not just first-order small. Weight estimates are likewise uniformly stable. Total 6+4(L−1) readings; invariance of domain gives the matching lower bound on any fixed continuous design.

360 exact integer identity checks, 40 noisy roots with both phase orientations, 50,000 noisy links at weight ratios >7, max pole and chord errors 1.07e−8 and 3.92e−9 with scalar noise ≤1e−9. This uses complex linear observations, not phaseless retrieval. If a child has equal/opposite phases, its two complex readings reduce to two real equations along the common phase (known when entering exactly), insufficient for its three free weight/pole coordinates. [Generalized Prony](https://link.springer.com/article/10.1007/s00365-020-09501-6) is prior; no priority or physical EFT implementation asserted. What transfers from the electrical case is the reuse of an interface at the dimension limit; here the interface is two-dimensional and its two errors can be routed into one another so their product contracts.