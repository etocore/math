"""Independent interval propagation for every message and fault pattern."""
import json
import numpy as np
from check_chain import Chain, faults

SCALE = 1000
# 1 - t <= 382/10^10. Round every multiplication outwards.
NUM,DEN = 382,10**10


def pass_bounds(load):
    lo = np.empty_like(load)
    hi = np.empty_like(load)
    lo[0] = hi[0] = load[0]
    for k in range(1,len(load)):
        a,b = lo[k-1],hi[k-1]
        lo[k] = load[k]+a-(np.maximum(a,0)*NUM+(DEN-1))//DEN
        hi[k] = load[k]+b+(np.maximum(-b,0)*NUM+(DEN-1))//DEN
    return lo,hi


def run():
    c = Chain(2)
    shifts = np.array(list(faults(c.p,2)),dtype=np.int64).T[:,None,:]
    weights = [np.array([c.contribution(i,r)*SCALE for r in range(p)],dtype=np.int64)
               for i,p in enumerate(c.p)]
    # Nine bounded loads, rounding and both sides' additions fit int64.
    assert 10*c.M*SCALE*NUM+DEN<2**63
    slack = np.where(shifts==0,7507,7000)*SCALE
    best = c.M*SCALE
    count = 0
    for first in range(0,10921,12):
        x = np.arange(first,min(first+12,10921),dtype=np.int64)[:,None]
        load = np.array([weights[i][(x+shifts[i])%p] for i,p in enumerate(c.p)])
        lo,hi = pass_bounds(load)
        back_lo,back_hi = pass_bounds(load[::-1])
        # The center in integer grid units is the ideal sum minus x.
        center = load.sum(axis=0)+(5460-x)*SCALE
        lower = lo+back_lo[::-1]-load
        upper = hi+back_hi[::-1]-load
        best = min(best,int((slack+lower-center).min()),int((slack+center-upper).min()))
        count += x.size*shifts.shape[2]
    assert count==65602447 and best>0
    return dict(cases=count,loss_numerator=NUM,loss_denominator=DEN,
                grid_scale=SCALE,minimum_remaining_units=best)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
