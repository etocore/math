# From a quadrature noise budget to exact phase ambiguity

Use the small-angle setup of the [phase diameter theorem](2026-11-25-phase-diameter-shortcuts.md). Suppose a signed link h is implemented by a complex quadrature report, an estimate of A_h exp(iΔ_h) with independent Euclidean error ≤η_h and common known lower bound A_h≥g_h>0. Assume fixed amplitudes at g_h are admissible simultaneously (in particular this holds for known fixed A_h=g_h). Then the exact worst compatible pair ambiguity is again the augmented network diameter, now with chord length ε_h=arcsin(min(1,η_h/g_h)).

Indeed, for indistinguishable worlds, the two complex ideal readouts differ by ≤2η_h. If their principal angle separation is t<π (guaranteed by the small-angle base assumption), their squared Euclidean distance is (A−A')²+4AA' sin²(t/2)≥4g_h² sin²(t/2). Hence t≤2ε_h. For the lower bound use the same reflected distance-potential construction. On each chord its two ideal readouts have amplitudes g_h, phases ±δ with |δ|≤ε_h, and share the report g_h cos δ with error g_h|sin δ|≤η_h. This establishes equality even with exact unsigned measurements. If simultaneous amplitude floors are not feasible (for instance due to coupled signal weights), the expression is still an upper bound; exactness then needs a separate attainable witness. Two quadratures can require multiple real detector outputs; no assertion about one physical detector per chord follows.

## Exact break-even with the four-reading ring
Take the 20-vertex ring with uniform adjacent hard bound a>0 and 10a<π/2. Use four nonlocal chord readings along the natural order 0–5–10–15–0. Give each the same angular equivalent budget ε and allow any one erasure. Compared with the exact-local baseline (four neighbor readings and at most one lost, worst ambiguity 8a), the nonlocal layout is **strictly better exactly when ε<2a**. It ties at 2a and is worse above it. In particular, with common quadrature bounds g,η, the strict hardware target in this ideal observation model is η/g<sin(2a).

For a finite proof normalize by a. One lost chord suffices by monotonicity, and rotation equates all losses. At ε/a=2, all shortest path lengths are ≤8. For every pair at 8, some shortest path there uses at least one chord, so reducing ε/a strictly shortens that pair; pairs already below 8 remain below. At least one tight pair has no shortest path without a chord when ε/a=2. Its all-ring distance is therefore >8; increasing ε/a strictly increases every path that uses a chord with length previously at least 8. Thus its shortest distance becomes >8. The exact replay below uses lexicographic shortest paths at 2, breaking ties toward more and then fewer chords to verify both assertions.

## Practical precedent and limits
[Prost et al. (imec), Optics Letters 2022](https://doi.org/10.1364/OL.467779) demonstrated lab hardware: an integrated 32-channel array with local interferometric taps and on-chip photodiodes. Their Eq. (3) measures a neighboring-waveguide cosine fringe, and the calibration sweeps voltages and fits a physical model. This verifies the existence of a relevant hardware primitive, not commercial adoption of the model here. [Phase Retrieval with Polarization](https://epubs.siam.org/doi/10.1137/12089939X) established graph-based interferometric phase designs and robustness long before this project. The specific contribution here is an exact worst-case four-chord loss/noise budget and the quadrature-to-diameter equality under stated assumptions. Deployment still requires measuring contrast, routing insertion loss, taps, multiplexing, drift between reads, and comparing actual calibration time and optical performance to a conventional sweep. Neither product novelty nor ROI follows.

```python
from itertools import combinations
N=20
H=[(0,5),(5,10),(10,15),(15,0)]
def at_two(C, sign):
    d=[[(min((i-j)%N,(j-i)%N),0) for j in range(N)] for i in range(N)]
    for u,v in C: d[u][v]=d[v][u]=min(d[u][v],(2,sign))
    for k in range(N):
        for i in range(N):
            for j in range(N):
                p,q=d[i][k],d[k][j]
                d[i][j]=min(d[i][j],(p[0]+q[0],p[1]+q[1]))
    return d
for skip in range(4):
    C=H[:skip]+H[skip+1:]
    left,right=at_two(C,-1),at_two(C,1)
    assert max(w for row in left for w,s in row)==8
    tight=[(i,j) for i,j in combinations(range(N),2) if left[i][j][0]==8]
    assert all(left[i][j][1]<0 for i,j in tight)
    assert any(right[i][j][1]>0 for i,j in tight)
    print(skip,tight)
```
