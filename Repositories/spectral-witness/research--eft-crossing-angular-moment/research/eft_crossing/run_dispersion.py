"""Synthetic spectral-cut replay, not a measured or loop-computed QFT example."""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
from dispersion import uniform_continuum, subtract_ir, support_endpoint
from multistate_lower import interlacing, moment_entries, contract, filters, band_bound


def run() -> dict:
    k, h, kap = 3, Q(1,32), Q(1,1024)
    uv_truth = contract(moment_entries(interlacing(k,h,kap,1),6),k)
    # Lambda^2=1, m_light^2=1/4: omega_th=1/2; full x support reaches 4.
    continuum = uniform_continuum(1,4,Q(1,100),(1,Q(1,3)),6)
    ir_truth = {key:continuum[key] for key in uv_truth}
    e_meas, e_ir = Q(1,10**13), Q(1,10**13)
    # Deterministic nonzero perturbations in independent entry coordinates.
    # Each 2x2 error has max absolute row sum <= e/2, hence norm <= e.
    obs, ir_hat = {}, {}
    for index,key in enumerate(sorted(uv_truth)):
        obs[key] = uv_truth[key]+ir_truth[key]+(-1)**index * e_meas/4
        ir_hat[key] = ir_truth[key]+(-1)**(index+1) * e_ir/4
    orders = {r for r,_ in obs}
    residual, errors = subtract_ir(obs,ir_hat,{r:e_meas for r in orders},
                                   {r:e_ir for r in orders})
    ff = filters(k,h,kap,'scalar')
    before=[band_bound(obs,{r:e_meas for r in orders},f) for f in ff]
    after=[band_bound(residual,errors,f) for f in ff]
    if not all(b.trace_lower > 0 for b in after):
        raise AssertionError('residual certificates did not force all bands')
    return {
        'status':'synthetic_exact_replay_passed',
        'physical_status':'positive dispersive input, NOT verified exact QFT or computed loop density',
        'full_x_support_endpoint':str(support_endpoint(1,Q(1,2))),
        'uv_x_support_endpoint':str(support_endpoint(1,1)),
        'continuum_interval_x':['1','4'],
        'known_ir_trace_mass':str(Q(1,100)*3*(1+Q(1,9))),
        'measurement_error_per_order':str(e_meas),
        'ir_subtraction_error_per_order':str(e_ir),
        'combined_error_per_order':str(e_meas+e_ir),
        'unsubtracted_filter_bounds':[str(b.trace_lower) for b in before],
        'residual_filter_bounds':[str(b.trace_lower) for b in after],
        'residual_bounds_decimal_display':[float(b.trace_lower) for b in after],
        'bands_x':[[str(f.center-f.half_width),str(f.center+f.half_width)] for f in ff],
        'observed_entries':{f'{r}:{s}':str(v) for (r,s),v in obs.items()},
        'ir_estimated_entries':{f'{r}:{s}':str(v) for (r,s),v in ir_hat.items()},
        'residual_entries':{f'{r}:{s}':str(v) for (r,s),v in residual.items()},
        'claim':'Conditional lower bounds on high-energy trace spectral weight, not particle count.'
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('dispersion_results.json'))
    args=parser.parse_args()
    result=run()
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('all three residual bands certified:',result['residual_bounds_decimal_display'])
    print('full support endpoint:',result['full_x_support_endpoint'])
    print('synthetic spectral-cut replay only; not a loop or CERN calculation')
    print('wrote',args.out)
