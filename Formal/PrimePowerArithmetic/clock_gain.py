"""Forward gain sensitivity for two unitary exchanges on the same schedule."""
import json
from math import pi, sqrt
import numpy as np
from chain_flow import Flow
from check_chain import faults
from environment_chain import writes


def exchange(a,b,eps,mode):
    # a and b are q + i p. Hold the common free rotation fixed.
    if mode=='paced':
        d = np.exp(-1j*pi*eps)*(a-b)/2
        return (a+b)/2-d,(a+b)/2+d
    if mode=='direct':
        c,h = np.cos(pi*eps/2),-1j*np.sin(pi*eps/2)
        return c*b+h*a,c*a+h*b
    raise ValueError(mode)


def run():
    flow = Flow(2)
    c = flow.c
    primes = np.array(c.p)
    offsets = np.array(list(faults(c.p,2)))
    words = np.repeat([0,5460,10920],len(offsets))
    errors = np.tile(offsets,(3,1))
    received = (words[:,None]+errors)%primes
    loads = np.array([weights[received[:,i]] for i,(_,weights) in enumerate(flow.loads)])
    def trial(mode,ppm):
        # All nine marks precede the first repair. Positions suffice for
        # the forward answers. No cleanup claim is made by this sweep.
        bus = np.zeros_like(loads,dtype=complex)
        worst = np.zeros(len(words))
        delta_grid = 0.
        for op,i,k in c.gates:
            if op=='load':
                bus[i] += loads[i]
            elif op=='swap':
                j = i+k
                bus[i],bus[j] = exchange(bus[i],bus[j],ppm*1e-6,mode)
            elif op=='mark':
                delta_grid = max(delta_grid,float(c.M*np.max(abs(bus[i].real-loads.sum(axis=0)))))
                estimate = writes(flow,i,bus[i].real)
                miss = (estimate-errors[:,i]/primes[i]+.5)%1-.5
                worst = np.maximum(worst,abs(miss)*primes[i])
                if i==0:
                    break
        return dict(mode=mode,ppm=ppm,wrong=int(np.sum(worst>=.5)),
                    worst_sector=float(np.max(worst)),max_grid_displacement=delta_grid)
    bounds = {}
    for mode,norm in (('paced',pi),('direct',pi/2)):
        threshold = sqrt(4*1540/(c.M*sum(n*n for n in range(8,17))))/norm
        bounds[mode] = threshold*1e6
    rows = [trial(mode,ppm) for mode in bounds
            for ppm in (0,10,20,40,60,80,100,150,200,300,500,1000,10000)]
    for row in rows:
        if row['ppm']<=bounds[row['mode']]:
            assert row['max_grid_displacement']<1540 and row['wrong']==0
    assert next(r for r in rows if r['mode']=='paced' and r['ppm']==10000)['wrong']==17989
    return dict(cases=len(words),sufficient_ppm=bounds,rows=rows)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
