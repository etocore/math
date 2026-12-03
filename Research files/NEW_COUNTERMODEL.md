# A five-atom countermodel closes the nearly parallel-channel gap

Date: 8 September 2026.

**Status:** New derivation in this audit, not a theorem found in the old finite-Weil repository. The identities have been checked symbolically and with exact-rational regressions. The proof below is a written mathematical argument, not a Lean proof or independent peer review. Worldwide novelty is not established.

## 1. The question and its fixed observation model

This note extends Section 5 of `spectral_assumption_frontier/RESEARCH_NOTE.md` from the preceding conversation. It does not change the two-state certificate contract in Spectral Witness.

Fix
\[
c=\tfrac12,\qquad 0<h\le\tfrac1{16},\qquad 0<\kappa\le\tfrac14,
\]
and the baseline measure
\[
\Sigma_0=\frac12
\begin{pmatrix}1&-\kappa\\-\kappa&\kappa^2\end{pmatrix}\delta_{c-h}
+\frac12
\begin{pmatrix}1&\kappa\\\kappa&\kappa^2\end{pmatrix}\delta_{c+h}.
\]
Let \(Y_r=\int x^r\,d\Sigma_0(x)\), for \(r=0,1,2,3\). For a nonnegative number \(\epsilon\), let \(\mathcal U_\epsilon\) be **all finite real-symmetric PSD matrix measures** on \([0,1]\) satisfying
\[
\left\|\int x^r\,d\Sigma(x)-Y_r\right\|_2\le\epsilon,
\qquad r=0,1,2,3.
\]
There is no restriction on the number of atoms, and continuous parts are allowed. The four errors are absolute operator-norm bounds in these fixed raw moment coordinates. In particular, \(C_0\) is uncertain; it is not fixed exactly or silently whitened to the identity.

Define
\[
J_-=[c-3h/2,c-h/2],\qquad J_+=[c+h/2,c+3h/2].
\]
Let \(\epsilon_{\rm band}\) be the supremum of the error budgets for which every \(\Sigma\in\mathcal U_\epsilon\) has positive trace weight in both windows. This is a **baseline-centered robust support threshold**, not a reconstruction minimax theorem over arbitrary central observations. Positive weight does not mean an order-one fraction uniform in \(\kappa\), an isolated pole, an exact particle count, or an empty interval between the windows.

## 2. Result

In this parameter box,
\[
\boxed{\frac{h^2\kappa^2}{16}\le\epsilon_{\rm band}(h,\kappa)
\le320h^2\kappa^2.}
\]
Unlike the earlier three-atom upper construction, this upper bound does not require \(h\le\kappa\). The constants are not optimized. The upper bound holds already against a five-atom positive competitor whose support lies strictly inside \((0,1)\).

The restriction \(h\le1/16\) is narrower than the preceding note's \(h\le1/4\). No claim is made here about the optimal constant or the full earlier parameter box.

## 3. Retain the existing lower witness

Set \(u_-=(\kappa,-1)^T\), \(u_+=(\kappa,1)^T\). Each direction annihilates the other baseline residue. For a selected center \(a=c\pm h\), put \(d=h/2\) and
\[
p(x)=1-(x-a)^2/d^2=\sum_{r=0}^2q_rx^r.
\]
Since \(p\le\mathbf1_{[a-d,a+d]}\), positivity of \(\nu_u(E)=u^T\Sigma(E)u\) gives
\[
\nu_u([a-d,a+d])\ge
\sum_{r=0}^2q_ru^TY_ru-\|u\|^2\epsilon\sum_{r=0}^2|q_r|.
\]
The baseline term is \(2\kappa^2\). In the larger box \(h,\kappa\le1/4\), one has \(a\in[1/4,3/4]\), \(a>d\), and
\[
\sum|q_r|=4(a+1)^2/h^2-1<49/(4h^2),
\qquad \|u\|^2\le17/16.
\]
Thus
\[
\nu_u(J_\pm)\ge2\kappa^2-14\epsilon/h^2.
\]
For \(\epsilon\le h^2\kappa^2/16\), the right side is at least \(9\kappa^2/8>0\). Since
\(\nu_u(J)\le\|u\|^2\operatorname{tr}\Sigma(J)\), both trace weights are positive. The baseline itself belongs to the compatibility class, so the assertion is not vacuous.

## 4. The new five-atom construction

The previous local three-atom model left an off-diagonal error proportional to \(\kappa h^3\) in \(C_3\). We cancel it using a small pair of remote residues while keeping positivity.

Fix \(R=1/4\), and define
\[
q=\frac{3h^2}{R^2-4h^2},\qquad s=1+2q.
\]
The parameter box implies \(0<q\le1/4\), \(1<s\le3/2\), and \(R\ge4h\).

Use near residues at \(c\pm2h\):
\[
N_+=\begin{pmatrix}a&b\\b&d\end{pmatrix},\qquad
N_-=\begin{pmatrix}a&-b\\-b&d\end{pmatrix},
\]
where
\[
a=\frac{1+q}{8s},\qquad b=\frac{\kappa(1+q)}4,
\qquad d=\frac{\kappa^2s(1+q)}2.
\]
Use remote residues at \(c\pm R\):
\[
F_+=\begin{pmatrix}A&B\\B&D\end{pmatrix},\qquad
F_-=\begin{pmatrix}A&-B\\-B&D\end{pmatrix},
\]
where
\[
A=\frac{h^2q}{2sR^2},\qquad B=-\frac{\kappa hq}{2R},
\qquad D=\frac{\kappa^2sq}2.
\]
Finally use \(W_0=\operatorname{diag}(1-2a-2A,0)\) at \(c\). Set
\[
\Sigma_*=F_-\delta_{c-R}+N_-\delta_{c-2h}+W_0\delta_c
+N_+\delta_{c+2h}+F_+\delta_{c+R}.
\]

### Positivity and support

Both \(a,d,A,D\) are positive, and
\[
ad=b^2,\qquad AD=B^2.
\]
Thus the four paired residues are PSD and rank one. A negative off-diagonal entry in a PSD residue is permitted; it describes the relative sign of its coupling components, not negative spectral weight.

Also
\[
2a+2A=\frac{(1+q)/4+h^2q/R^2}{s}
\le\frac5{16}+\frac1{64}=\frac{21}{64}<1,
\]
using \(h^2/R^2\le1/16\), \(q\le1/4\), and \(s\ge1\). Hence the central residue is PSD and nonzero.

All support points are in \([1/4,3/4]\). Their distances from \(c\) are \(R,2h,0,2h,R\), none of which lies in \([h/2,3h/2]\). Therefore both target windows have zero weight.

## 5. Exact cancellation of the first-channel and cross-channel data

Write centered moments as \(M_j=\int (x-c)^j\,d\Sigma(x)\). The baseline centered moments through order 3 are
\[
M_0^0=\operatorname{diag}(1,\kappa^2),\quad
M_1^0=\begin{pmatrix}0&\kappa h\\\kappa h&0\end{pmatrix},
\]
\[
M_2^0=h^2M_0^0,\qquad M_3^0=h^2M_1^0.
\]
For the competitor, symmetry cancels every diagonal odd centered moment and every off-diagonal even centered moment.

The first-channel zeroth and second moments agree exactly by the choices of \(W_0,a,A\):
\[
(M_0^*)_{11}=1,\qquad
(M_2^*)_{11}=2(2h)^2a+2R^2A=h^2.
\]
The cross moments also agree exactly:
\[
(M_1^*)_{12}=2(2h)b+2RB=\kappa h[(1+q)-q]=\kappa h,
\]
\[
(M_3^*)_{12}=2(2h)^3b+2R^3B
=\kappa h[4h^2(1+q)-qR^2]=\kappa h^3.
\]
The final identity uses \(q(R^2-4h^2)=3h^2\).

Thus every discrepancy through raw order 3 is in the second-channel diagonal only. Let
\[
d_0=\frac{12\kappa^2h^2(R^2-h^2)}{(R^2-4h^2)^2},\qquad
e_2=\frac{R^2+4h^2}{2}d_0.
\]
Direct expansion gives the centered differences
\[
\Delta M_0=\operatorname{diag}(0,d_0),\quad\Delta M_1=0,
\quad\Delta M_2=\operatorname{diag}(0,e_2),\quad\Delta M_3=0.
\]
Returning to the **original raw moment coordinates**, not silently changing the error norm,
\[
\Delta C_0=\operatorname{diag}(0,d_0),
\]
\[
\Delta C_1=\operatorname{diag}(0,cd_0),
\]
\[
\Delta C_2=\operatorname{diag}(0,c^2d_0+e_2),
\]
\[
\Delta C_3=\operatorname{diag}(0,c^3d_0+3ce_2).
\]
For \(c=1/2,R=1/4,h\le1/16\), the multipliers of \(d_0\) are respectively
\[
1,\quad\frac12,\quad\frac14+\frac{R^2+4h^2}{2}\le\frac{37}{128},
\quad\frac18+\frac34(R^2+4h^2)\le\frac{47}{256}.
\]
All are nonnegative and at most one. Consequently
\[
\boxed{\max_{0\le r\le3}\|\Delta C_r\|_2=d_0.}
\]

## 6. Uniform upper bound and conclusion

Put \(z=h^2/R^2\in(0,1/16]\). Then
\[
\frac{d_0}{\kappa^2h^2}=\frac{12}{R^2}\frac{1-z}{(1-4z)^2}.
\]
The exact polynomial identity
\[
20(1-4z)^2-12(1-z)=(1-16z)(8-20z)\ge0
\]
implies
\[
d_0\le\frac{20}{R^2}\kappa^2h^2=320\kappa^2h^2.
\]
At error budget \(d_0\), the explicit empty-band measure \(\Sigma_*\) belongs to \(\mathcal U_{d_0}\). Hence \(\epsilon_{\rm band}\le d_0\le320h^2\kappa^2\). Combining with Section 3 proves the stated two-sided scaling.

No finite-dimensional Jacobian theorem was used to infer a claim about all positive measures. The lower bound is a pointwise polynomial inequality integrated against an arbitrary positive measure. The upper bound is an explicit positive measure satisfying the actual observation constraints.

## 7. What changes with one more measured coefficient?

The first-channel discrepancy at order 4 is
\[
\boxed{(C_4^*-Y_4)_{11}=\frac{6h^4(R^2-h^2)}{R^2+2h^2}.}
\]
It has order \(h^4\), even as \(\kappa\to0\). An extra fourth-order moment therefore exposes this particular countermodel. This calculation alone is not a sharp general five-moment theorem.

The new remote residues have total trace of order \(h^4+\kappa^2h^2\) at fixed \(R\). In the nearly parallel regime their first-channel contribution is small, but it cancels the decisive third-order cross moment. This is why restricting every alternative node to an order-\(h\) cluster missed the sharper counterexample.

## 8. Reproduction and limitations

Run `python -S exact_checks.py` for 10 standard-library test methods, including 500 exact-rational parameter checks. Run `python analytic_regressions.py` with SymPy and mpmath installed for symbolic identities and 100-digit controls of selected older finite-Weil formulas. The latter are not interval certificates.

The universal parameter-box bounds follow from the displayed algebra and inequalities, not from extrapolating a finite grid. The exact tests are additional error checks.

The construction allows uncertain \(C_0\), variable total spectral weight within its permitted error, and arbitrarily weak additional states. Extra constraints such as an exact \(C_0\), fixed known trace, a prohibited remote support region, or lower bounds on each state's coupling need a new analysis. No broad QFT, experimental, or worldwide novelty claim follows.
