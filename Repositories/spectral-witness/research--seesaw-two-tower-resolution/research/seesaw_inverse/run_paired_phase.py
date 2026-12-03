"""Reproduce exact paired-tower research examples; no experimental data."""
from dataclasses import asdict
from fractions import Fraction as F
import argparse
import json
from pathlib import Path
from paired_phase import *


def exact(obj):
    if isinstance(obj,F):return str(obj)
    if isinstance(obj,dict):return {str(k):exact(v)for k,v in obj.items()}
    if isinstance(obj,(tuple,list)):return [exact(v)for v in obj]
    return obj


def prepare_data(states,eps):
    B,A=moments(states)
    YB={n:B[n]+(-1)**n*eps/3 for n in B}
    YA={n:za(A[n],(eps/5,-eps/7))for n in A}
    return YB,YA


def report():
    out={'status':'written theorem and exact examples; not a full-QFT result',
         'experimental_data':False,'new_lean_theorem':False,'novelty_established':False}
    cases=[]
    families=[('coherent',baseline()),('small_phase',baseline(F(1,2048))),
              ('opposite',[State(F(20,29),F(1,2),(F(-1),F(0))),State(F(21,29),F(1,2),ONE)])]
    for label,ss in families:
        eps=scale_parameter(ss)/1728
        YB,YA=prepare_data(ss,eps/2)
        eB={n:eps/2 for n in range(3)};eA={1:eps/2,2:eps/2}
        w=propose(ss[0].root,ss[1].root,ss[0].phase,ss[1].phase)
        ans=[band_bound(YB,YA,eB,eA,w,i)for i in (0,1)]
        assert min(x.lower for x in ans)>=F(4,25)
        cases.append({'name':label,'theorem_baseline_budget':eps,
                      'observations_B':YB,'observations_A':YA,'error_B':eB,'error_A':eA,
                      'witness':asdict(w),'bounds':[asdict(x)for x in ans],
                      'display_only':{'budget':float(eps),'lower_weights':[float(x.lower)for x in ans]}})
    out['phase_law_cases']=cases
    ref,alt=old_prefix_alternative();B,A=moments(ref);BB,AA=moments(alt)
    assert BB==B and AA[1]==A[1]
    eps=F(1,10**12);fixed,t,cost=add_a0_repair(ref,alt,eps)
    fb,fa=moments(fixed);YB,YA=prepare_data(ref,eps);YA[0]=A[0]
    oldB=max(abs(fb[n]-YB[n])for n in range(4))
    oldA=max(norm2(za(fa[n],zs(-1,YA[n])))for n in(0,1))
    assert oldB<=eps and oldA<=eps**2
    w=propose(ref[0].root,ref[1].root,ref[0].phase,ref[1].phase)
    eB={n:eps for n in range(3)};eA={1:eps,2:eps}
    bounds=[band_bound(YB,YA,eB,eA,w,i)for i in(0,1)]
    assert all(all(not result.left<=st.root**2<=result.right for st in fixed)for result in bounds)
    fractions=[result.lower/(YB[0]+eps)for result in bounds]
    assert min(fractions)>F(3197,10000)
    gap=za(fa[2],zs(-1,YA[2]));assert norm2(gap)>eps**2
    out['observation_comparison']={
        'epsilon':eps,'same_shared_observations':True,'Y_B':YB,'Y_A':YA,
        'old_contract':'B0,B1,B2,B3,A0,A1',
        'old_countermodel_compatible':True,'old_countermodel_empty_in_both_bands':True,
        'countermodel_states':[asdict(x)for x in fixed],
        'A0_repaired_exactly_at_baseline':fa[0]==A[0],
        'max_normal_observation_error':oldB,'max_old_anomalous_error_squared':oldA,
        'tail_inverse_mass':t,'tail_total_yukawa_norm_squared':cost/t,
        'tail_is_uniformly_perturbative':False,
        'new_core_contract':'B0,B1,B2,A1,A2','witness':asdict(w),
        'new_bounds':[asdict(x)for x in bounds],'normal_weight_fraction_lower':fractions,
        'specific_old_countermodel_A2_error':gap,
        'display_only':{'fractions':[float(x)for x in fractions],
                        'tail_mass_in_reference_units':float(1/t),
                        'tail_total_yukawa_norm_squared':float(cost/t),
                        'A2_error_modulus':float(modulus_upper(gap))}}
    return exact(out)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--out',default='phase_results.json');args=parser.parse_args()
    data=report();Path(args.out).write_text(json.dumps(data,indent=2)+'\n')
    for row in data['phase_law_cases']:
        print(row['name'],row['display_only'])
    print('Old B0..B3,A0,A1 countermodel compatible; adding A2 gives universal bounds:')
    print(data['observation_comparison']['display_only'])
    print('Tree-kernel research only. No full-QFT, experimental, or novelty claim.')
