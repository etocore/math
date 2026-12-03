"""Reproduce the new exact synthetic cases; no CERN data or confidence claims."""
from dataclasses import asdict
from fractions import Fraction as F
import argparse
import json
from pathlib import Path
import multistate_lower as m


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('multistate_results.json'))
    args=parser.parse_args()
    h=F(1,32)
    results={'status':'synthetic conditional exact-rational checks; not Lean or peer review',
             'h':str(h),'completed_contract':'C0..C4 full; C5_11 and C6_11 scalar', 'cases':[]}
    for kap in (F(0),F(1,1024),F(1,8)):
        baseline=m.interlacing(3,h,kap,1)
        eps=h**4*(h*h+kap*kap)/4096
        y=m.contract(m.moment_entries(baseline,6),3)
        for j,key in enumerate(y): y[key]+=((-1)**j)*eps/8
        budgets={r:eps for r,_ in y}
        if not m.compatible(y,budgets,baseline):raise AssertionError('baseline outside errors')
        kind='scalar'if h>=kap else 'channel'
        bounds=[]
        for f in m.filters(3,h,kap,kind):
            b=m.band_bound(y,budgets,f)
            if b.trace_lower<=0:raise AssertionError('nonpositive bound')
            bounds.append({'band':[str(f.center-f.half_width),str(f.center+f.half_width)],
                           'direction':list(map(str,f.direction)),
                           **{key:str(value)for key,value in asdict(b).items()}})
        results['cases'].append({'kappa':str(kap),'epsilon':str(eps),'kind':kind,'bounds':bounds})
        print('kappa',kap,'all three bands certified;',kind,'trace bounds',
              [float(F(b['trace_lower']))for b in bounds])
    baseline=m.interlacing(3,h,F(0),1);alternative=m.missing_fifth_model(h,F(0))
    allmom=m.moment_entries(baseline,6)
    missing=m.contract(allmom,3,completed=False)
    full=m.contract(allmom,3,completed=True)
    errors={r:F(0)for r in range(7)}
    accept=m.compatible(missing,errors,alternative)
    reject=not m.compatible(full,errors,alternative)
    empty=all(m.band_trace(alternative,F(1,2)+h*z,h/2)==0 for z in m.nodes(3))
    if not(accept and reject and empty):raise AssertionError('missing-data audit failed')
    results['missing_fifth_audit']={'zero_noise_compatible':accept,'avoids_all_bands':empty,
      'adding_fifth_excludes':reject,'atoms':[
          {'x':str(x),'weight':str(w),'coupling':list(map(str,v))}for x,w,v in alternative]}
    results['general_constants']={str(k):{'c_k':str(m.constants(k)[2]),'A_k':str(m.A(k))}
                                  for k in range(2,7)}
    args.out.write_text(json.dumps(results,indent=2)+'\n')
    print('missing-fifth exact countermodel verified; wrote',args.out)


if __name__=='__main__':main()
