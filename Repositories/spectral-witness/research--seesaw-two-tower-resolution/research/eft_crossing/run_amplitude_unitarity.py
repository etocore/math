"""Reproduce absorptive-amplitude enclosures and a non-certifying EFT budget audit."""
from __future__ import annotations
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from amplitude_unitarity import (absorptive_amplitude, forward_gauss, unitary_distance_floor,
    phase_weights, joint_phase_penalty, sqrt_bounds)
from light_cut import benchmark_model
from multistate_lower import Filter
from run_light_cut import calculate as previous_calculation, quadratic_budget


def interval_record(interval):
    return {'lo':str(interval.lower()),'hi':str(interval.upper())}


def calculate():
    model=benchmark_model()
    previous=previous_calculation()
    xx=[model.cutoff**2/p.delta**2 for p in model.mediators]
    h=(xx[2]-xx[0])/4
    samples=[]
    for beta in (F(1,4),F(2,5),F(1,2)):
        for cosine in (F(-1),F(0),F(1)):
            result=absorptive_amplitude(model,beta,cosine,20)
            samples.append({'beta':str(beta),'cosine':str(cosine),
                'entries_11_12_22':[interval_record(a)for a in result.entries],
                'operator_truncation_bound':str(result.absorptive_tail)})
    end=absorptive_amplitude(model,model.beta_max,F(1),20)
    gauss=forward_gauss(model,model.beta_max)
    overlap=all(max(a.lower(),b.lower())<=min(a.upper(),b.upper())
                for a,b in zip(end.entries,gauss))
    if not overlap:raise AssertionError('independent forward evaluations disagree')
    floor=unitary_distance_floor(model,model.beta_max)
    channel_targets=[F(row['conditional_amplitude_eta_for_quarter_margin'])
                      for row in previous['tree_reference_margins']if row['kind']=='channel']
    old_target=min(channel_targets)
    if floor <= old_target: raise AssertionError('expected tree-target obstruction missing')
    record={'parent_commit':'7a63eebe3f0d90a5b65aa21adb261a82acd8b1ac',
        'status':'leading_imaginary_amplitude_computed; real_one_loop_and_exact_remainder_not_computed',
        'model':previous['model'],
        'absorptive_amplitude':{'formula':'beta/(16*pi) sum_l (2*l+1) B_l^2 P_l(cosine)',
            'order':'alpha^4; all open two-body intermediate channels',
            'degree':20,'samples':samples,
            'independent_forward_gauss':[interval_record(a)for a in gauss],
            'forward_independent_overlap':overlap},
        'exact_unitarity_audit':{'assumption':'an exact unitary amplitude with these stable equal-mass channels',
            'norm':'sup over physical angles at s=8/5; also lower-bounds the larger-rectangle supremum',
            'necessary_uniform_distance_from_fixed_real_tree_lower':str(floor),
            'prior_sufficient_uniform_distance_target':str(old_target),
            'floor_over_prior_target':str(floor/old_target),
            'prior_target_incompatible_with_unitarity':floor>old_target,
            'scope':'excludes this fixed-tree norm target, not spectral inference or all subtraction budgets'},
        'joint_phase_requirements':[],
        'physical_status':{'leading_imaginary_one_loop_amplitude_calculated':True,
            'real_one_loop_amplitude_calculated':False,
            'exact_real_remainder_bound_proved':False,
            'higher_imaginary_remainder_bound_proved':False,
            'full_QFT_band_certificate':False,'real_CERN_data':False}}
    for old in previous['tree_reference_margins']:
        band=list(map(F,old['band']));i=min(range(3),key=lambda i:abs(xx[i]-(band[0]+band[1])/2))
        j=max((j for j in range(3)if j!=i),key=lambda j:abs(j-i))
        zeros=tuple(xx[l]for l in range(3)if l!=i and(old['kind']=='scalar'or l!=j))
        proposal=Filter(xx[i],h/2,zeros,tuple(map(F,old['direction'])))
        weights=phase_weights(model,proposal,256)
        score=F(old['tree_numerator']);numerical=F(old['numerical_subtraction_penalty'])
        reserve=score/4-numerical
        available=reserve-weights.imaginary_squared
        real_slice=(quadratic_budget(weights.tree/weights.volume,available/weights.volume)
                    if available>0 else F(0))
        imag_slice=(quadratic_budget(weights.imaginary/weights.volume,available/weights.volume)
                    if available>0 else F(0))
        r,jj=F(1,10**6),F(1,10**5)
        penalty=joint_phase_penalty(weights,r,jj)
        row={'kind':old['kind'],'band':old['band'],'direction':old['direction'],
            'tree_reference_numerator':str(score),'numerical_subtraction_penalty':str(numerical),
            'joint_integral_upper_bounds':{key:str(getattr(weights,key))
                    for key in ('volume','tree','imaginary','imaginary_squared')},
            'panels':weights.panels,
            'leading_imaginary_squared_bound_over_quarter_margin':str(weights.imaginary_squared/(score/4)),
            'conditional_real_limit_if_higher_imaginary_error_zero':str(real_slice),
            'conditional_higher_imaginary_limit_if_real_error_zero':str(imag_slice),
            'old_uniform_complex_target':old['conditional_amplitude_eta_for_quarter_margin'],
            'conditional_real_slice_gain_over_old_complex_target':str(real_slice/F(old['conditional_amplitude_eta_for_quarter_margin'])),
            'illustrative_joint_requirement':{'real_operator_error_max':str(r),
                'higher_imaginary_operator_error_max':str(jj),'penalty_bound':str(penalty),
                'within_quarter_margin':penalty<=reserve,'bounds_proved_for_actual_QFT':False}}
        if old['kind']=='channel' and penalty>reserve:
            raise AssertionError('declared conditional channel rectangle does not fit')
        record['joint_phase_requirements'].append(row)
    return record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',default='amplitude_unitarity_results.json')
    args=parser.parse_args();report=calculate()
    Path(args.out).write_text(json.dumps(report,indent=2)+'\n')
    a=report['exact_unitarity_audit']
    print('Exact-unitarity lower bound on uniform tree distance:',float(F(a['necessary_uniform_distance_from_fixed_real_tree_lower'])))
    print('Previous sufficient target:',float(F(a['prior_sufficient_uniform_distance_target'])))
    print('The previous fixed-tree norm target is incompatible with unitarity:',a['prior_target_incompatible_with_unitarity'])
    for row in report['joint_phase_requirements']:
        print(row['kind'],row['band'],'conditional real-error slice:',
              float(F(row['conditional_real_limit_if_higher_imaginary_error_zero'])),
              'nonzero (real, higher-imaginary) budget fits:',row['illustrative_joint_requirement']['within_quarter_margin'])
    print('Imaginary one-loop part computed. Real part and actual remainder bounds NOT established.')
    print('Wrote',args.out)


if __name__=='__main__':main()
