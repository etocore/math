"""Matched and mismatched dynamic transfers. No measured device parameters."""
import json
from math import tau
import numpy as np
from scipy.integrate import solve_ivp
from chain_flow import switch
from echo_sweep import flow,loads,changes,p,n,evaluate
from reference_flow import drift,read


def response(edge, mismatch, profile, tol=1e-12, swap=False, phase=0.):
    # Independent forward calculation on the blank momentum slice.
    # Integrate a unit source once. The data channel scales linearly.
    end = 5 if profile=='duration' else 1

    def field(t,v):
        if profile=='duration':
            e = .025 + (1e-6 if t>1 else 0.)
        else:
            e = drift(t+phase,edge)
        r = np.zeros(10)
        for i,eps in [(0,e if swap else e+mismatch),(4,e+mismatch if swap else e)]:
            force = .625*(1+eps)*(v[i]-v[i+1])
            r[i:i+2] = tau*v[i+2:i+4]
            r[i+2] = -tau*(v[i]+force)
            r[i+3] = -tau*(v[i+1]-force)
        if t>end-.1:
            a = 10*(t-end+.1)
            weight = 1400*(a*(1-a))**3
            r[8] = weight*read(v)[0]
            r[9] = weight*v[1]
        return r

    v = np.array([1.,0,0,0,1,0,0,0,0,0])
    cuts = [0,1,4.9,5] if end==5 else [0,.9,1]
    for i,j in zip(cuts,cuts[1:]):
        sol = solve_ivp(field,(i,j),v,method='DOP853',rtol=tol,atol=tol/30,
                        dense_output=True)
        assert sol.success
        v = sol.y[:,-1]
    sample = sol.sol(np.linspace(end-.1,end,101))
    return v[8],v[9],float(np.hypot(sample[5],sample[7]).min())


def score(gains):
    # Build all path products, then evaluate all 944 nonlinear windows.
    paths = np.eye(n)
    for i in range(1,n):
        paths[i,:i] = gains[i-1]*paths[i-1,:i]
    for i in reversed(range(n-1)):
        paths[i,i+1:] = gains[n-1+i]*paths[i+1,i+1:]
    bus = loads@paths.T
    errors = np.zeros(len(bus))
    for i,(m,centers,d) in enumerate(flow.banks):
        for start in range(0,len(bus),1024):
            s = slice(start,start+1024)
            v = bus[s,i,None,None]-5460/flow.c.M
            g,_ = switch(m*v-centers,7000*m/flow.c.M,7507.5*m/flow.c.M)
            digits = (1-np.prod(1-g,axis=1))@d*p[i]
            err = abs((digits-changes[s,i]+p[i]/2)%p[i]-p[i]/2)
            errors[s] = np.maximum(errors[s],err)
    return dict(cases=len(bus),wrong=int((errors>=.5).sum()),
                max_gain_error=float(np.max(abs(gains-1))),
                max_grid_shift=float(abs(loads@(paths-1).T).max()*flow.c.M))


def run():
    old = evaluate(3,.025,1e-6,'duration')
    assert old['wrong']==943
    rows = []
    for profile, mismatch in [('duration',0.),('sine',0.),('sine',2e-9),
                              ('sine',1e-7),('sine',1e-6),('sine',1e-5),
                              ('sine',2.5e-5),('sine',1e-4),('sine',1e-3)]:
        r = np.array([response(a,mismatch,profile) for a in range(16)])
        assert np.min(r[:,2])>.5
        row = dict(profile=profile,mismatch=mismatch,min_sampled_norm=float(min(r[:,2])),
                   paired=score(r[:,0]))
        if profile=='sine' and mismatch>=1e-6:
            back = np.array([response(a,mismatch,profile,swap=True)[0] for a in range(16)])
            row['swapped'] = score((r[:,0]+back)/2)
            if mismatch==1e-5:
                for extra in (1e-7,1e-6,1e-5):
                    changed = np.array([response(a,mismatch+extra,profile,swap=True)[0]
                                        for a in range(16)])
                    row['extra_'+str(extra)] = score((r[:,0]+changed)/2)
                for phase in (.001,.01,.25):
                    back = np.array([response(a,mismatch,profile,swap=True,phase=phase)[0]
                                     for a in range(16)])
                    row['phase_'+str(phase)] = score((r[:,0]+back)/2)
        if not mismatch:
            assert row['paired']['wrong']==0
            if profile=='sine':
                # Calibrate the fixed single-channel baseline at zero detuning.
                nominal = fixed_calibration()
                row['fixed']=score(r[:,1]/nominal)
        rows.append(row)
    assert rows[2]['paired']['wrong']==0 and rows[-1]['paired']['wrong']>0
    return dict(previous=old,tests=rows)


def fixed_calibration():
    from scipy.integrate import quad
    from math import cos
    return quad(lambda a: 140*(a*(1-a))**3*
                (cos(tau*(.9+.1*a))-cos(1.5*tau*(.9+.1*a)))/2,0,1)[0]


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
