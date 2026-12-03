# Exact five-observation compatibility on the singular mixed Gram boundary

This follows the [three-normal-moment anchored fit](./2026-11-25-anchored-three-moment-repair.md), but now both roots and phases can move. It uses the project source tower on x∈(0,1], |z|²=x and positive weights; it is an exact boundary test, not a noise or generic multiflavor result. The existing phase-linked baseline proof uses a known kernel/residual and the related Lean two-state certificate assumes additional hypotheses; this calculation starts with the five observation values and no candidate roots.

Normalize by B0>0. Put m=B1/B0, v=B2/B0−m², a=A1/B0, b=A2/B0, c=b−m a and D=m−|a|². Here Gram features are (1,x,z) up to order/conjugation. The determinant of the normalized mixed Gram is vD−|c|², by centering x,z.

For positive variance v>0:
- If a two-point positive fit exists, its mixed Gram is singular.
- On the singular boundary, compatibility with **any** positive physical spectrum is equivalent to 0<m<1, D>0, |c|²=vD and the following two rational sign tests (for exact rational input):
  Q(v/(1−m))≤0 and Q(m)>0,
  where Q(s)=(D/v)s²+(1−2 Re(a conj(c))/v)s−D.
- When compatible the weighted (x,z) measure is unique, with exactly two distinct locations. It is not uniqueness of independently labelled atoms at the same (x,z), or of a general multiflavor theory.

**Derivation.** For a representing spectrum, the regression residual has mean square
E|z−a−(c/v)(x−m)|² = D−|c|²/v.
On the singular boundary it vanishes, so every positive atom lies on z=a+(c/v)(x−m). If D=0 this forces z constant and then x=|z|² constant, contradicting v>0. Otherwise substitute |z|²=x to get a real quadratic for the deviation x−m. Substituting x=m−s gives Q(s), with one positive and one negative root, product −v. Thus the only possible nodes are x_-=m−s and x_+=m+v/s, and their weights are forced by the mean, respectively (v/s)/(s+v/s) and s/(s+v/s). Conversely if s lies in [v/(1−m),m), both nodes are physical and their forced z values lie on the required circles. The weights give mean m and variance v, and regression then gives complex A1,A2 exactly. Evaluating Q at the endpoints of that physical interval is the inclusive/strict sign test; no irrational root calculation is needed to decide feasibility. This is an elementary case of kernel varieties in the [truncated parabolic moment problem](https://cs.newpaltz.edu/~fialkowl/files/parabola.pdf), not a general complex moment theorem.

If v=0, all x coincide with m. Then physical compatibility just requires 0<m≤1, b=m a and |a|≤sqrt(m): an interior phasor mean can be represented by two phases at the same mass, so phase uniqueness fails. A positive determinant rules out a model with only two (x,z) atoms, but not a general positive physical spectrum. PSD alone on the singular boundary is insufficient: m=1/2,v=1/16,a=1/2,c=−1/8 has D=1/4, determinant zero and normal moments within the usual scalar bounds, but Q(v/(1−m))=3/16>0.

Exact rational controls recovered both nodes and both phasors for 468 physical unequal-location fixtures and correctly rejected 128 positive-variance two-circle constructions extending outside the physical interval. Verified the PSD singular impostor exactly. Next test finite-error margins on the two signs and how close a nonsingular observed Gram can come to a compatible singular face without changing the measured normal moments.
