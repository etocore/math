"""Calculate a physical leading cut and a NON-certifying tree-reference margin audit."""
from __future__ import annotations
import argparse
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from light_cut import (I, benchmark_model, integrate_cut, tree_moments,
                       real_amplitude_cap, residual_volume_bound)
from multistate_lower import Filter, localized, band_bound, mul


def ilist(x: I): return [str(x.lower()),str(x.upper())]


def quadratic_budget(a:F,d:F)->F:
    """Safe eta with eta^2+2*a*eta <= d, obtained by integer square-root flooring."""
    if a < 0 or d < 0: raise ValueError('nonnegative parameters required')
    v=a*a+d; bits=128
    eta=max(F(0),F(isqrt((v.numerator << (2*bits))//v.denominator),1<<bits)-a)
    if eta*eta+2*a*eta>d: raise AssertionError('quadratic budget verification failed')
    return eta


def calculate(alpha=F(1,10),kappa=F(1,8),n=12,panels=16):
    if kappa <= 0:
        raise ValueError('margin diagnostic requires kappa>0; integral supports zero')
    model=benchmark_model(alpha,kappa)
    cut=integrate_cut(model,n=n,panels=panels)
    tree=tree_moments(model)
    xx=[1/p.delta**2 for p in model.mediators]
    center=xx[1]; h=(xx[2]-xx[0])/4
    if xx[0]+xx[2] != 2*center: raise AssertionError('not an arithmetic progression')
    report={
      'status':'leading_two_light_particle_cut_calculated; full_QFT_margin_not_established',
      'model':{'m2':str(model.m2),'Omega':str(model.cutoff),'beta_max':str(model.beta_max),
               'alpha':str(alpha),'kappa':str(kappa),'K0':'0',
               'normalization':'Lambda^2 = Omega = 1; arbitrary fixed mass unit',
               'poles':[{'delta':str(p.delta),'M2':str(p.delta+2*model.m2),
                         'g_gram':[str(a) for a in p.gram],'x':str(1/p.delta**2)} for p in model.mediators]},
      'quadrature':{'n':n,'beta_panels':panels,'dyadic_bits':192,
                    'entry_enclosures':{str(r):[ilist(a)for a in row]for r,row in enumerate(cut.entries)},
                    'max_entry_radius':str(max(a.radius()for row in cut.entries for a in row)),
                    'Cauchy_Gauss_errors_before_pi2':[str(e) for e in cut.quadrature_errors]},
      'physical_status':{'cut_order':'alpha^4 (one-loop absorptive coefficient)',
                         'full_one_loop_amplitude':'not computed',
                         'exact_amplitude_remainder_bound':'not established',
                         'full_high_energy_coefficients':'not computed or measured',
                         'spectral_bands_from_actual_full_data':'not certified',
                         'real_CERN_data':False},
      'tree_reference_margins':[],
      'alpha_scaling_diagnostic':[]}
    cap=real_amplitude_cap(model)
    for kind in ('scalar','channel'):
        for i,x in enumerate(xx):
            j=max((j for j in range(3)if j!=i),key=lambda j:abs(j-i))
            zz=[F(-2),F(0),F(2)]
            direction=(F(1),F(0)) if kind=='scalar' else (kappa*zz[j]/(zz[j]-zz[i]),-1/(zz[j]-zz[i]))
            zeros=tuple(xx[l] for l in range(3) if l!=i and (kind=='scalar' or l!=j))
            proposal=Filter(x,h/2,zeros,direction);q,inband_cap=localized(x,h/2,zeros)
            u,v=direction;norm2=u*u+v*v
            bound=band_bound(tree,{r:F(0)for r in range(7)},proposal)
            ir=I.of(0);numerical=F(0)
            for r,qr in enumerate(q):
                row=cut.entries[r]
                ir += qr*(u*u*row[0]+2*u*v*row[1]+v*v*row[2])
                error=row[0].radius() if kind=='scalar' else max(row[0].radius()+row[1].radius(),row[1].radius()+row[2].radius())
                numerical+=abs(qr)*norm2*error
            variance_cap=norm2*sum(abs(qr)*residual_volume_bound(model,r)for r,qr in enumerate(q))
            reserve=max(F(0),bound.score/4-numerical)
            eta=quadratic_budget(cap,reserve/variance_cap)
            # Verify the conditional amplitude-envelope implication, not the envelope's truth.
            remaining=bound.score/4-numerical-variance_cap*(2*cap*eta+eta*eta)
            if reserve>0 and remaining<0: raise AssertionError('conditional remainder budget failed')
            record={'kind':kind,'band':[str(x-h/2),str(x+h/2)],'direction':[str(u),str(v)],
                    'raw_polynomial':[str(a)for a in q],'tree_numerator':str(bound.score),
                    'leading_low_cut_functional':ilist(ir),
                    'midpoint_magnitude_over_tree_score':str(abs(ir.mid())/bound.score),
                    'numerical_subtraction_penalty':str(numerical),
                    'uniform_coefficient_error_until_zero_margin':str(bound.score/(norm2*sum(map(abs,q)))),
                    'conditional_amplitude_eta_for_quarter_margin':str(eta),
                    'eta_is_proved_for_actual_QFT':False,
                    'quadrature_within_quarter_margin':numerical <= bound.score/4,
                    'normalizing_inband_cap_times_norm2':str(inband_cap*norm2)}
            report['tree_reference_margins'].append(record)
    ratios=[F(row['midpoint_magnitude_over_tree_score'])for row in report['tree_reference_margins']if row['kind']=='channel']
    for scale in (F(1),F(1,10),F(1,100)):
        report['alpha_scaling_diagnostic'].append({'alpha':str(alpha*scale),
           'worst_leading_cut_over_tree_channel_score':str(max(ratios)*scale**2),
           'meaning':'leading-cut scaling only, not a full all-orders perturbative bound'})
    # The tree measure is annihilated by P(x)^2, while the calculated low cut is not.
    p=[F(1)]
    for x in xx:p=mul(p,[-x,F(1)])
    p2=mul(p,p)
    defect=sum((qr*cut.entries[r][0] for r,qr in enumerate(p2)),I.of(0))
    exact_tree=sum((qr*tree[r,'11']for r,qr in enumerate(p2)),F(0))
    if exact_tree!=0:raise AssertionError('tree annihilator identity failed')
    report['radiative_annihilator']={'P_squared_coefficients':[str(a)for a in p2],
          'tree_functional':'0','leading_low_cut_functional':ilist(defect),
          'positive_sign_resolved':defect.lower()>0,
          'scope':'positive leading-cut moment defect; not a complete one-loop amplitude'}
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',default='light_cut_results.json')
    args=parser.parse_args()
    report=calculate();Path(args.out).write_text(json.dumps(report,indent=2)+'\n')
    for r,row in report['quadrature']['entry_enclosures'].items():
        vals=[float((F(a)+F(b))/2) for a,b in row]
        print('L_'+r,vals)
    for rec in report['tree_reference_margins']:
        print(rec['kind'],rec['band'],'leading_cut/tree',float(F(rec['midpoint_magnitude_over_tree_score'])),
              'numerical_penalty',float(F(rec['numerical_subtraction_penalty'])))
    print('Calculated leading cut only; no full-QFT spectral certificate or higher-loop bound.')
    print('Wrote',args.out)


if __name__=='__main__':main()
