"""Nine rings. Physical mode frequencies are separate from the measured controls."""
from math import cos, sin, tau
import json
from functools import lru_cache
from calibration_reuse import acquire, release
import numpy as np
from scipy.integrate import solve_ivp
from calibration_flow import sense, erase, kick, run_gate, start, rot, T
from environment_flow import R, W, G, peak, rotate
from environment_chain import writes
from check_chain import faults
from chain_flow import Flow, switch


@lru_cache(maxsize=128)
def response(w):
    # Four cosine inputs to the physical mode, independent of pulse coefficients.
    # Columns of the response and integrals are reused across the test batch.
    def rhs(t,v):
        basis = np.cos(np.arange(4)*tau*t)
        return np.r_[w*v[4:8],-w*v[:4]-basis,basis*cos(w*t),basis*sin(w*t),
                     np.outer(basis,v[:4]).ravel()]
    sol = solve_ivp(rhs,(0.,1.),np.zeros(32),method='DOP853',rtol=2e-13,atol=3e-15)
    assert sol.success
    v = sol.y[:,-1]
    return v[:8].reshape(2,4),v[8:16].reshape(2,4),v[16:].reshape(4,4)


def two_pulses(z,w):
    # w affects the plant response only. Controller weights come from z[6].
    resp,free,forced = response(w)
    v = z[6]
    c = np.array([10.,-15.,6.,-1.])[:,None]/32
    d = (v/tau)**2-np.arange(4)[:,None]**2
    f = c*d*d
    dv = 4*v*c*d/tau**2
    x,p = (z[0]+z[1])/2,(z[2]+z[3])/2
    a,b = (z[0]-z[1])/2,(z[2]-z[3])/2
    j = R*a*a+b*b/R
    phase = np.zeros_like(j)
    q = z[4:6]
    q0 = q.copy()
    for F,der in ((np.cos(j),-np.sin(j)),(np.sin(j),np.cos(j))):
        moments = free.T@q+G*F*(forced@f)
        phase += G*der*np.sum(f*moments,axis=0)
        z[7] -= G*F*np.sum(dv*moments,axis=0)
        q[:] = rot(q,w)+G*F*(resp@f)
    z[7] -= kick(v)
    u,h = rotate(a,b/R,phase)
    z[0],z[1],z[2],z[3] = x-u,x+u,p-R*h,p+R*h
    z[12] += 2
    z[13] -= w*np.sum(q*q-q0*q0,axis=0)/2


def crosscheck():
    initial = start([.73,.1,-.25,.34],[.72,-.37])
    rows = []
    for w,delta in ((2.1,0.),(7.9,0.),(5.3,.01)):
        end,_ = run_gate(initial,w,rate=w*(1+delta))
        z = initial.copy()[:,None]
        sense(z,w)
        two_pulses(z,w*(1+delta))
        erase(z,w*(1+delta))
        rows.append(peak(z[:,0]-end))
    assert max(rows)<1e-9
    return rows


def experiment(adaptive,compact=False):
    get,clear = (acquire,release) if compact else (sense,erase)
    flow = Flow(2)
    p = np.array(flow.c.p)
    offsets = np.array(list(faults(p,2)))
    x = np.repeat([0,5460,10920],len(offsets))
    changes = np.tile(offsets,(3,1))
    y = ((x[:,None]+changes)%p)/p
    data = y.copy()
    q,r,tag = [np.zeros_like(y) for _ in range(3)]
    # One meter and mode per link. Reuse the returned meter as-is.
    links = [np.zeros((14,len(x))) for _ in range(8)]
    free = np.zeros((8,2))
    for i,z in enumerate(links):
        free[i] = (i/7)*np.array([cos(i),sin(i)])
        z[4:6] = free[i,:,None]
    # External test harness changes the plant only at slot boundaries.
    rng = np.random.default_rng(71029)
    result = dict(adaptive=adaptive,compact=compact,cases=len(x))
    used,errors = [],[]
    for inverse in (False,True):
        sign = -1 if inverse else 1
        for op,i,v in reversed(flow.c.gates) if inverse else flow.c.gates:
            rates = rng.uniform(2,8,8)
            active = min(i,i+v) if op=='swap' else None
            for idx,(z,w) in enumerate(zip(links,rates)):
                free[idx] = rot(free[idx],w*(2+4*T))
                if idx!=active:
                    z[4:6] = rot(z[4:6],w*(2+4*T))
            if op=='swap':
                j = i+v
                w,z = rates[active],links[active]
                used.append(float(w))
                z[0],z[1],z[2],z[3] = q[:,i],q[:,j],r[:,i],r[:,j]
                if adaptive:
                    get(z,w)
                    errors.append(peak(z[6]-w))
                else:
                    z[4:6] = rot(z[4:6],2*T*w)
                    z[6] = W  # externally fixed parameter for the comparison only
                two_pulses(z,w)
                if adaptive:
                    clear(z,w)
                else:
                    z[4:6] = rot(z[4:6],2*T*w)
                q[:,i],q[:,j],r[:,i],r[:,j] = z[:4]
            elif op=='load':
                centers,weights = flow.loads[i]
                g,dg = switch(data[:,i,None]-centers,.25/p[i],.5/p[i])
                assert not np.any(dg)
                q[:,i] += sign*v*(g@weights)
            elif op=='mark':
                tag[:,i] += sign*writes(flow,i,q[:,i])
            else:
                data[:,i] -= sign*tag[:,i]
        goal = y if inverse else (x[:,None]%p)/p
        error = abs(((data-goal+.5)%1-.5)*p)
        result['undo' if inverse else 'forward'] = dict(
            wrong_words=int(np.sum(np.max(error,axis=1)>=.5)),max_sector=peak(error),
            record=peak(tag*p if inverse else tag*p-changes),
            bus=max(peak(q),peak(r)),
            bath=max(peak(z[4:6]-free[i,:,None]) for i,z in enumerate(links)),
            meter=max(peak(z[6:12]) for z in links) if adaptive else None,
            clock_momentum=max(peak(z[13]) for z in links))
    result.update(exchanges=len(used),min_w=min(used),max_w=max(used),
                  estimate_error=max(errors) if adaptive else None)
    return result


def loaded(cycles=1024,count=256,seed=3852):
    # Reuse every physical coordinate, including all momenta and clocks.
    rng = np.random.default_rng(seed)
    z = np.zeros((14,count))
    z[:4] = rng.normal(size=(4,count))
    angle = rng.uniform(0,tau,count)
    z[4:6] = np.cos(angle),np.sin(angle)
    goal = z[:4].copy()
    free = z[4:6].copy()
    rates = rng.uniform(2.,8.,size=32)
    worst = np.zeros(5)
    samples = []
    for i in range(1,cycles+1):
        w = rng.choice(rates)
        acquire(z,w)
        err = peak(z[6]-w)
        two_pulses(z,w)
        release(z,w)
        free = rot(free,(2+4*T)*w)
        goal = goal[[1,0,3,2]]
        worst = np.maximum(worst,[err,peak(z[:4]-goal),peak(z[4:6]-free),
                                  peak(z[6:12]),peak(z[13])])
        if i in (1,8,64,256,1024):
            samples.append(dict(cycle=i,estimate=worst[0],data=worst[1],mode=worst[2],
                                meter=worst[3],clock_momentum=worst[4]))
    return dict(states=count,seed=seed,cycles=cycles,samples=samples)


if __name__=='__main__':
    out = dict(crosscheck=crosscheck(),rows=[experiment(True),experiment(False),
                                            experiment(True,True)],reuse=loaded())
    print(json.dumps(out,indent=2))
    for i in (0,2):
        for key in ('forward','undo'):
            assert max(out['rows'][i][key].values())<1e-7
    assert out['rows'][1]['forward']['wrong_words']>0
    assert out['reuse']['samples'][-1]['meter']<1e-7
