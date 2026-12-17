"""Reduced propagator for repeated geometric exchanges on nine rings."""
import json
from math import atan2, cos, sin, tau
import numpy as np
from scipy.integrate import solve_ivp
from chain_flow import Flow, switch
from check_chain import faults
from environment_chain import writes
from tracking_flow import (SEED, SIGNS, PILOT, DURATION, path, scale, peak,
                           integrate, rotate)


def response(loops, bias=0., slope=0., wobble=0.,cosine=0.,second=0.,third=0.):
    # Three columns propagate the coefficients of u0, v0 and A respectively.
    # Time l is local to each loop. One factor m survives in the clock row.
    out = []
    for j,sign in enumerate(SIGNS[loops]):
        def rhs(l, y):
            t = (l+j)/loops
            d = DURATION*(bias+slope*(2*t-1)+wobble*sin(tau*t)
                          +cosine*cos(tau*t)+second*cos(2*tau*t)+third*cos(3*tau*t))/loops
            dx,dy,ddx,ddy = path(l,sign)
            u,v = y.reshape(4,3)[:2]
            du,dv = d*v,-d*u
            du[2] += dx
            dv[2] += dy
            return np.r_[du,dv,dx*v-dy*u,-loops*(ddx*v-ddy*u)]
        init = np.eye(4,3)
        init[2,2] = 0
        fit = solve_ivp(rhs,(0,1),init.ravel(),method='DOP853',
                        rtol=2e-13,atol=1e-14)
        assert fit.success
        out.append((sign,fit.y[:,-1].reshape(4,3)))
    return out


def gate(q0,q1,p0,p1,u,v,matrices):
    q,p = (q0+q1)/2,(p0+p1)/2
    d,b = (q0-q1)/2,(p0-p1)/2
    action = d*d+b*b
    angle = shift = 0.
    for sign,M in matrices:
        a,da = scale(action,len(matrices),sign)
        u,v,f,h = M @ np.array([u,v,a])
        angle += da*f
        shift += a*h
    x,y = rotate(d,b,angle)
    return q+x,q-x,p+y,p-y,u,v,shift


def crosscheck(settings):
    errors = []
    X,Y,U,V = SEED[4:8]
    u,v = (U*X+V*Y)/PILOT,(U*Y-V*X)/PILOT
    for args in settings:
        q0,q1,p0,p1,r,h,shift = gate(*SEED[:4],u,v,response(**args))
        beta = atan2(-V,U)+DURATION*(5.3-args.get('bias',0.))
        rho = np.sqrt(PILOT**2+X**2+Y**2-r**2-h**2)
        state = [q0,q1,p0,p1,*rotate(r,h,beta),*rotate(rho,0,beta),1.,shift]
        errors.append(peak(integrate(SEED,**args)[-1]-state))
    assert max(errors)<1e-8
    return errors


def experiment(loops=8,bias=0.,slope=0.,wobble=0.,cosine=0.,second=0.,third=0.):
    f = Flow(2)
    p = np.array(f.c.p)
    offsets = np.array(list(faults(p,2)))
    x = np.repeat([0,5460,10920],len(offsets))
    changes = np.tile(offsets,(3,1))
    y = ((x[:,None]+changes)%p)/p
    data = y.copy()
    tag,q,r = [np.zeros_like(y) for _ in range(3)]
    phases = np.arange(8)*.731+.19
    u,v = np.ones((len(y),1))*np.cos(phases),np.ones((len(y),1))*np.sin(phases)
    clock = np.zeros_like(u)
    co = response(loops,bias,slope,wobble,cosine,second,third)
    now = 0
    row = dict(loops=loops,bias=bias,slope=slope,wobble=wobble,cosine=cosine,second=second,third=third,cases=len(x))
    for inverse in (False,True):
        sign = -1 if inverse else 1
        for op,i,k in reversed(f.c.gates) if inverse else f.c.gates:
            # Rotate every idle link. Common motion drops out exactly.
            uf,vf = rotate(u,v,DURATION*bias)
            if op=='swap':
                j = i+k
                a = min(i,j)
                # Check chart safety via the exact rotating-frame integral bound.
                amp = peak(np.hypot(u[:,a],v[:,a]))
                delta = DURATION*(abs(bias)+abs(slope)+abs(wobble)+abs(cosine)+abs(second)+abs(third))
                assert amp+(1+delta)*20*np.sqrt(8/380) < PILOT
                end = gate(q[:,i],q[:,j],r[:,i],r[:,j],u[:,a],v[:,a],co)
                q[:,i],q[:,j],r[:,i],r[:,j],uf[:,a],vf[:,a],kick = end
                clock[:,a] += kick
            elif op=='load':
                centers,weights = f.loads[i]
                g,dg = switch(data[:,i,None]-centers,.25/p[i],.5/p[i])
                assert not np.any(dg)
                q[:,i] += sign*k*(g@weights)
            elif op=='mark':
                tag[:,i] += sign*writes(f,i,q[:,i])
            else:
                data[:,i] -= sign*tag[:,i]
            u,v = uf,vf
            now += 1
        du,dv = rotate(np.cos(phases),np.sin(phases),now*DURATION*bias)
        reference = np.sqrt(PILOT**2+1-u*u-v*v)
        goal = y if inverse else (x[:,None]%p)/p
        err = abs(((data-goal+.5)%1-.5)*p)
        record = tag*p if inverse else tag*p-changes
        row['undo' if inverse else 'forward'] = dict(
            wrong_words=int(np.sum(np.max(err,axis=1)>=.5)),
            max_sector=peak(err),max_record=peak(record),max_bus=max(peak(q),peak(r)),
            max_bath=peak(np.hypot(u-du,v-dv)),max_pilot=peak(reference-PILOT),
            max_clock_momentum=peak(clock))
    if not (bias or slope or wobble or cosine or second or third):
        for key in ('forward','undo'):
            assert max(row[key].values())<1e-8
    return row


if __name__=='__main__':
    settings = [dict(loops=m) for m in (4,8,12)] + [dict(loops=m,**mismatch) for m in SIGNS
                for mismatch in (dict(bias=.001),dict(bias=.01),dict(slope=.01),
                                 dict(wobble=.01),dict(cosine=.01),dict(second=.01),dict(third=.01))]
    print(json.dumps(dict(crosscheck=crosscheck(settings),
                          rows=[experiment(**args) for args in settings]),indent=2))
