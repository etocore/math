"""Exact synthetic research replay; no collider data or new Lean proof."""
from fractions import Fraction as Q
from pathlib import Path
import json
from matching import (angular_scalar_bounds, angular_witness, baseline, five_state,
                      moments, norm_at_most, plus, scale, witness_value_bound)


def run():
    alpha,beta=Q(20,29),Q(21,29)
    h=(beta*beta-alpha*alpha)/2;k=Q(1,10**6);e=Q(1,10**11)
    base=baseline(h,k);alt=five_state(h,k)
    C=moments(base,4);Cp=moments(alt,4)
    observed=[plus(x,(e/100,-e/100,e/100)) for x in C]
    angular=(alpha+beta)/2+e/100
    baseline_ok=all(norm_at_most(plus(a,scale(-1,b)),e) for a,b in zip(C,observed))
    alternative_ok=all(norm_at_most(plus(a,scale(-1,b)),e) for a,b in zip(Cp,observed))
    lo,hi=angular_scalar_bounds(alt)
    excluded=hi<angular-e or lo>angular+e
    out={'status':'synthetic tree-level benchmark; no CERN data or Lean proof',
      'h':str(h),'kappa':str(k),'per_coefficient_budget':str(e),
      'baseline_four_moments_compatible':baseline_ok,
      'five_state_four_moments_compatible':alternative_ok,
      'five_state_extra_angular_scalar_excluded':excluded,
      'baseline_x':[str(a.x) for a in base],
      'alternative_x':[str(a.x) for a in alt],
      'baseline_observed_angular_scalar':str(angular),
      'alternative_angular_scalar_enclosure':[str(lo),str(hi)],
      'angular_discrepancy_enclosure':[str(lo-angular),str(hi-angular)],
      'observed_matrices':[[str(a) for a in row] for row in observed],
      'bands':[]}
    for side in [-1,1]:
        q,g=angular_witness(alpha,beta,side)
        L=witness_value_bound(q,g,observed,angular,[e]*4,e)
        U=observed[0][0]+e
        band=(Q(1,2)+side*h-h/2,Q(1,2)+side*h+h/2)
        assert all(not band[0]<=a.x<=band[1] for a in alt)
        assert L/U>Q(49,100)
        out['bands'].append({'interval':list(map(str,band)),
          'polynomial_coefficients':list(map(str,q)),
          'sqrt_coefficient':str(g),'weight_lower':str(L),
          'total_weight_upper':str(U),'fraction_lower':str(L/U),
          'fraction_display':float(L/U)})
    assert baseline_ok and alternative_ok and excluded
    return out


if __name__=='__main__':
    r=run();p=Path(__file__).with_name('benchmark.json')
    p.write_text(json.dumps(r,indent=2)+'\n')
    for k in ['baseline_four_moments_compatible','five_state_four_moments_compatible','five_state_extra_angular_scalar_excluded']:
        print(k,r[k])
    for b in r['bands']:
        print('band',b['interval'],'fraction lower',b['fraction_display'])
    print('Wrote',p.name)
