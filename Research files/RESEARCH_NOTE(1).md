# The price of an assumed particle count
## A research direction and an elementary four-moment precursor

Date: 8 September 2026.

Status: independent written derivations and exact-rational finite checks. Not peer reviewed, not a claim of worldwide novelty, not a Lean proof, and not a result from collider measurements. Nothing here changes Spectral Witness's existing two-state certificate schema or its theorem assumptions.

## 1. The baseline we should preserve

The original project artifact `eft_resolution_stage1/THEOREM_NOTE.md`, *Joint mass-channel resolution in a two-state EFT exchange model*, already gives a matched local estimate. In its stated family, with Q=h^2+kappa^2 and sufficiently small noise,

    epsilon/(6 Q) <= R_(h,kappa)(epsilon) <= 16 epsilon/Q.

This is a written local minimax derivation, not a newly established conclusion of this note. Its lower construction varies both spectra and nuisance residues within a positive two-state family. The separate Spectral Witness Lean development proves the conditional enclosure theorem; it does not thereby prove every research claim in the original note.

The existing contract assumes exactly two visible states, complete coefficient matrices, a support bound, and valid coefficient-error budgets. Its verified metric floor removes a hidden invertibility hypothesis within that model. It does not infer an exact state count or establish a general QFT representation.

The next research question is what spectral information is forced when the exact state-count assumption is removed.

## 2. Define the larger model class before proving anything

Let Sigma be a finite, real-symmetric positive-semidefinite 2-by-2 matrix-valued measure supported on [0,1]. It may have any number of atoms, a continuous part, or both. Write

    C_r = integral x^r dSigma(x).

For observations Y_r and nonnegative error budgets e_r, compatibility means

    ||C_r - Y_r||_2 <= e_r

at each measured order. A band J has projected weight

    nu_u(J) = u^T Sigma(J) u >= 0.

The target is a lower bound on this weight, valid for every compatible Sigma, rather than an estimated number of poles. Positive weight in two disjoint bands does not prove exactly two particles, two isolated resonances, or absence of spectral weight between those bands. A compatible measure must also exist to avoid vacuous conclusions; all examples here have an explicit compatible generating measure.

A measurement-specific QFT application still needs an independently justified positive spectral representation, normalization, and uncertainty map. Arbitrary Wilson coefficients and decay signal strengths are not automatically these moments.

## 3. Why exact state count matters: an exact scalar counterexample

Consider the scalar probability measures

    mu_2 = (1/2) delta_(2/5) + (1/2) delta_(3/5),
    mu_3 = (1/8) delta_(3/10) + (3/4) delta_(1/2) + (1/8) delta_(7/10).

Both have moments of orders 0,1,2,3 equal to

    1, 1/2, 13/50, 7/50.

The second measure has no mass in either [7/20,9/20] or [11/20,13/20], the radius-1/20 windows around the first measure's atoms. Thus even noiseless four-scalar-moment data do not, without a model-order restriction, force support near the two generating atoms.

Their order-4 moments differ by 3/10000. More generally, replace the two nodes c+-h by c+-2h and c with weights 1/8,3/4,1/8. The first four scalar moments coincide and the fifth differs by 3 h^4.

This is an elementary moment ambiguity, not a novelty claim. It is a concrete test that any purported order-free certificate must respect.

## 4. A general quadratic band certificate

Choose any nonzero real direction u, center a and half-width d>0. Put J=[a-d,a+d] and

    p(x) = 1 - (x-a)^2/d^2 = q_0 + q_1 x + q_2 x^2,
    q_0 = 1-a^2/d^2, q_1=2a/d^2, q_2=-1/d^2.

Pointwise, p(x)<=1_J(x): inside J it is at most one; outside J it is nonpositive. Positivity of nu_u gives

    nu_u(J) >= integral p(x) dnu_u(x)
            = sum_(r=0)^2 q_r u^T C_r u.

Since |u^T(C_r-Y_r)u|<=||u||^2 e_r, it follows that

    nu_u(J) >= L(u,a,d),
    L(u,a,d) := sum_(r=0)^2 q_r u^T Y_r u
                - ||u||^2 sum_(r=0)^2 |q_r| e_r.

This is a universal conditional inequality, including continuous measures. All arithmetic in L is rational for rational inputs. The code evaluates L; the argument above proves its meaning. A nonpositive L is inconclusive, not a certificate that J is empty.

The direction and center may be proposed by an untrusted optimizer using the observations. Validity does not depend on the proposal resembling the generating model. With deterministic simultaneous input bounds there is no additional independence requirement between the proposal and the data. For statistical data, establishing the simultaneous coverage event is a separate task.

This construction is a simple moment-duality/Chebyshev-style certificate. Such methodology is established; the research target is the sharp joint collision/observation/assumption dependence, not the existence of moment duality.

## 5. A matched precursor for the original four-matrix-moment setup

### 5.1 Fixed baseline and precisely defined question

Use the t=0 baseline of the original note:

    c=1/2, 0<h<=1/4, 0<kappa<=1/4,
    v_-=(1,-kappa)^T/sqrt(2), v_+=(1,kappa)^T/sqrt(2),
    Sigma_0 = v_- v_-^T delta_(c-h) + v_+ v_+^T delta_(c+h),
    Y_r = integral x^r dSigma_0(x), r=0,1,2,3.

The channel angle is 2 arctan(kappa), following the original note's convention. Define the disjoint windows

    J_-=[c-3h/2,c-h/2], J_+=[c+h/2,c+3h/2].

The compatibility set U_epsilon consists of all PSD matrix measures on [0,1] whose four moments differ from these baseline Y_r by at most epsilon per order in operator norm. Define epsilon_band as the supremum of the epsilon for which every measure in U_epsilon has positive trace weight in both J_- and J_+.

This is a baseline-centered robust support question. It is not a worst-case theorem for every possible central observation, and its positive-weight target is not a uniform order-one trace fraction as kappa tends to zero.

### 5.2 Sufficient bound: the two bands must contain weight

Choose u_-=(kappa,-1)^T and u_+=(kappa,1)^T. Each annihilates the other baseline residue and has squared overlap 2 kappa^2 with its selected residue. Therefore, for a=c+-h and d=h/2,

    integral p(x) dnu_u^0(x) = 2 kappa^2.

In this parameter box a is in [1/4,3/4] and d<=1/8<a. Thus

    sum |q_r| = ((a+1)^2/d^2)-1 < 49/(4 h^2),
    ||u||^2 = 1+kappa^2 <= 17/16,
    ||u||^2 sum |q_r| < 833/(64 h^2) < 14/h^2.

It follows that every compatible measure obeys

    nu_(u_+-)(J_+-) >= 2 kappa^2 - 14 epsilon/h^2.

In particular, epsilon<=h^2 kappa^2/16 yields projected weight greater than kappa^2 in each band. Since trace Sigma(J)>=nu_u(J)/||u||^2, both trace weights are positive. This proof uses just orders 0,1,2, so is valid with all four orders available as well.

### 5.3 Countermodel: three positive states outside both bands

Define a second PSD measure at c-2h, c, c+2h by the residues

    W_-=(1/8)(1,-2kappa)^T(1,-2kappa),
    W_0=(3/4)(1,0)^T(1,0),
    W_+=(1/8)(1,2kappa)^T(1,2kappa).

All three nodes lie in [0,1] and outside J_- union J_+. Every residue is PSD and rank one. Denote its moments by C'_r. Direct binomial expansion gives

    C'_0-Y_0=0,
    C'_1-Y_1=0,
    C'_2-Y_2 = [[0,0],[0,3 kappa^2 h^2]],
    C'_3-Y_3 = [[0,3 kappa h^3],
                [3 kappa h^3,(9/2) kappa^2 h^2]].

The maximum absolute row sum bounds the operator norm of each symmetric matrix. Hence this empty-band countermodel is compatible whenever

    epsilon >= (9/2) kappa^2 h^2 + 3 kappa h^3.

In the channel-dominated regime 0<h<=kappa<=1/4, that budget is at most (15/2)h^2 kappa^2. Consequently

    h^2 kappa^2/16 <= epsilon_band(h,kappa) <= (15/2) h^2 kappa^2.

Thus epsilon_band is comparable to h^2 kappa^2 in this explicitly defined regime. The constants are conservative. This is a written elementary proof with exact finite checks, not a Lean-checked or peer-reviewed theorem, and its exact literature novelty has not been established.

### 5.4 What this comparison means

The old local two-state mass-reconstruction result has a separation-scale precision of order h kappa^2 when h is no larger than kappa. The enlarged positive-measure class above instead has an order h^2 kappa^2 threshold for compelling both fixed target bands to contain spectral weight.

The questions and model classes are different; the latter is not a contradiction of the former. It quantifies one way an assumed finite model order can buy apparent resolving power. We should not present the original rate as an unrestricted conclusion about arbitrary UV spectra.

### 5.5 The unresolved part is concrete

For 0<kappa<h, the present bounds leave a gap:

    sufficient: epsilon <= h^2 kappa^2/16,
    explicit empty-band model: epsilon >= (9/2)h^2 kappa^2+3h^3 kappa.

We have not proved which joint scale is optimal in that regime. Better matrix-polynomial certificates, better positive countermodels, or both may close it. At kappa=0 the scalar countermodel agrees exactly through order 3, so no positive robustness threshold exists for these bands with those observations. An additional order-4 moment distinguishes this particular countermodel at order h^4, but that fact alone is not a sharp general five-moment stability theorem.

This is a falsifiable research target, not a prespecified formula to fit to a plot.

## 6. An explicit rational certificate without a state-count assumption

For a separate, easily inspectable synthetic example, let

    x_1=2/5, v_1=(1,0)^T,
    x_2=3/5, v_2=(3/5,4/5)^T.

The three observed matrices are

    Y_0 = [[34/25,12/25],[12/25,16/25]],
    Y_1 = [[77/125,36/125],[36/125,48/125]],
    Y_2 = [[181/625,108/625],[108/625,144/625]].

Use e_0=e_1=e_2=1/10000. The general inequality of Section 4 produces:

| Band | Unit direction | Projected weight lower bound |
|---|---|---|
| [7/20,9/20] | (4/5,-3/5) | 5617/10000 |
| [11/20,13/20] | (0,1) | 5377/10000 |

These statements concern every compatible positive matrix measure, not just the two atoms used to construct the example. Total trace weight is at most tr(Y_0)+2e_0=10001/5000. Thus trace-weight fractions in the two bands are at least 41/146 and 5377/20002, respectively. These are spectral-weight fractions, not confidence levels or numbers of particles.

The two projection directions are proposals. The certificate function receives only observations, budgets, a band, and a direction; it does not receive any generating atoms or couplings. This example does not establish a uniformly successful blind proposal algorithm.

## 7. Another elementary obstruction: symmetric broadening

Replacing each atom W_j delta_(x_j) by half-residue atoms at x_j+-s changes moments exactly as

    Delta C_0=0, Delta C_1=0,
    Delta C_2=s^2 C_0, Delta C_3=3s^2 C_1.

If these new locations lie outside the proposed narrow bands but inside the allowed support, the broadened model is another empty-band competitor. It gives a square-root-in-noise obstruction to arbitrarily sharp localization when extra states are allowed and the residue norms stay bounded. It is not by itself the sharp joint h,kappa result; the three-state construction above is stronger for the weak-channel family.

## 8. What is already known; where novelty would have to reside

Relevant inspected primary sources:

1. S.-L. Wan and S.-Y. Zhou, *Matrix moment approach to positivity bounds and UV reconstruction from IR*, JHEP 02 (2025) 168, arXiv:2411.11964. Matrix moments, positivity and reconstruction are established ingredients.
   https://arxiv.org/html/2411.11964v1
2. F. Calisto, C. Cheung, G. N. Remmen, F. Sciotti, M. Tarquini, *Inverse Problem in Effective Field Theory*, arXiv:2604.15423v2 (2026). Tree-level meromorphic reconstruction via matrix-pencil machinery is relevant prior work; its logarithmic derivative introduces signed pole/zero information and must not be confused with our PSD measure.
   https://arxiv.org/html/2604.15423v2
3. S. Lawrence, *Model-free spectral reconstruction via Lagrange duality*, arXiv:2408.11766. Bounding spectral functionals across all positive spectra compatible with observations is already an established research approach.
   https://arxiv.org/html/2408.11766
4. S. Mutzel and A. Tilloy, *Certified spectral functions from lattice Monte Carlo data*, arXiv:2606.09791v1 (first submitted June 2026). Gives rigorous finite SDP relaxations for spectral functional bounds and explicitly includes interval-window weight. Generic model-free window certification is therefore not an originality claim available to us.
   https://arxiv.org/html/2606.09791v1
5. D. Bertsimas and I. Popescu, *Optimal inequalities in probability theory: A convex optimization approach*, SIAM Journal on Optimization (2005), DOI:10.1137/S1052623401399903. Background on sharp moment-constrained inequalities.

None of these brief comparisons establishes absence of the exact local result in the literature. Before a novelty claim, compare hypotheses, measurement kernels, matrix-channel structure, coefficient order, support targets, and perturbation metrics theorem by theorem, including system-identification and truncated matrix-moment literature.

The plausible original contribution is a sharp channel/rank/order-dependent account of how model assumptions change the information that finite uncertain measurements force, with constructive matching ambiguity examples and independently checkable finite witnesses. It is not a claim to invent moment duality, matrix pencils, flatness, or spectral inference.

## 9. A bounded research program

1. Keep existing Lean/parser work isolated. Preserve the compiled conditional theorem and current certificate tests; do not make this research depend on completing whole-JSON kernel replay.
2. Start from the already specified full four-matrix-coefficient observation model. Implement a positive-measure countermodel search and a matrix-polynomial dual witness search. Every reported success must have exact or outward-certified checks.
3. Close the kappa<h gap in Section 5.5. Report three states of knowledge: certified band content; certified compatible empty-band competitor; undecided. Solver failure or a finite-grid absence of a model is not a theorem.
4. Add one coefficient order and remove selected cross-channel observations, one controlled change at a time. Determine which change repairs which ambiguity. Use the finite-Weil collision filtration to organize first nonvanishing moment differences and source-coordinate sensitivity, not as an automatic proof of a spectral-support exponent.
5. Introduce a specified measurement map and properly calibrated joint uncertainty. A covariance ellipsoid can be propagated through linear coefficient maps; systematic/model errors require separate allowances. Do not convert arbitrary signal strengths into moments.
6. Only after the theorem and independent controls are stable, formalize the small final witness implication in Lean. Reuse rational arithmetic, PSD checks, root intervals and proposal/checker separation; do not pretend the existing two-state theorem proves the enlarged-model result.

For EFT, start with an explicitly derived pole-exchange response and distinguish physical masses from normalized inverse-square coordinates: x=M_ref^2/M^2, so x in [a,b] with a>0 implies M in [M_ref/sqrt(b), M_ref/sqrt(a)]. Loops or continua may be handled only where the relevant positive representation and subtraction scheme are justified. No generic UV-completion or Standard Model extension is certified by positivity alone.

## 10. Reproduction and trust boundary

Run:

    python -S frontier_checks.py

The program uses only the Python standard library and Fraction arithmetic. It runs nine test methods, including 500 deterministic-seed exact-rational unknown-order noisy controls, writes results.json, and prints the exact numerical example. The polynomial test on a finite grid and the random controls are regression checks, not substitutes for the universal inequality proof. The h,kappa parameter-box estimates above are proved by the displayed algebra and inequalities, not by extrapolation from those tests.

No new Lean theorem was compiled in this work. No repository branch or certificate schema was modified. No experimental dataset was used.
