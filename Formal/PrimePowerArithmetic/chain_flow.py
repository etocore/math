"""Autonomous local Hamiltonian. Full ODE checks including trigger momenta."""
from math import pi, tau
import json
import numpy as np
from scipy.integrate import solve_ivp
from check_chain import Chain, B


def switch(x,width,outer):
    # sin^2(pi*x) is a periodic raised-cosine distance.
    lo = np.sin(pi*width)**2
    gap = np.sin(pi*outer)**2-lo
    u = np.clip((np.sin(pi*outer)**2-np.sin(pi*x)**2)/gap,0.,1.)
    return u**3*(10+u*(-15+6*u)), -30*u**2*(1-u)**2*pi*np.sin(tau*x)/gap


class Flow:
    def __init__(self,t,detune=0.,cut=None):
        c = self.c = Chain(t)
        self.n = c.n
        self.size = 3*c.n+len(c.gates)
        self.end = 2.5*len(c.gates)
        self.k = 0.625*(1+detune)
        self.cut = cut
        self.loads = []
        self.banks = []
        for i,p in enumerate(c.p):
            self.loads.append((np.arange(p)/p,
                               np.array([c.contribution(i,r)/c.M for r in range(p)])))
            bank = c.banks[i]
            self.banks.append((np.array([m for m,_ in bank])[:,None],
                               np.array([v for _,v in bank])/c.M,np.arange(1,p)/p))

    def local(self,q,i):
        m,centers,d = self.banks[i]
        g,dg = switch(m*(q-B/(2*self.c.M))-centers,
                      7000*m/self.c.M,7507.5*m/self.c.M)
        # Smooth union across possible supports, including duplicate matches.
        rem = np.ones(len(d))
        deriv = np.zeros(len(d))
        for row,dr in zip(g,dg*m):
            deriv = deriv*(1-row)-rem*dr
            rem *= 1-row
        return (1-rem)@d, -deriv@d

    def rhs(self,_,state):
        # Canonical q = data angle, bus position, error position, trigger positions.
        # Input momenta are deviations from reference action in turn coordinates.
        n = self.n
        q,r = state.reshape(2,-1)
        out = np.zeros_like(state)
        dq,dr = out.reshape(2,-1)
        start = 3*n
        z,w = q[start:],r[start:]
        dq[start] = 1
        u = np.clip(z[:-1]-2,0.,1.)
        dq[start+1:] = u**3*(10+u*(-15+6*u))
        dr[start:-1] = -30*u**2*(1-u)**2*w[1:]
        for a in np.flatnonzero((z>1)&(z<2)):
            op,i,v = self.c.gates[a]
            b,e = i+n,i+2*n
            x = z[a]-1
            f = 140*(x*(1-x))**3
            df = 420*x*x*(1-x)**2*(1-2*x)
            if op=='swap':
                j = b+v
                k = 0 if min(i,i+v)==self.cut else self.k
                delta = q[b]-q[j]
                H = pi*(q[b]**2+q[j]**2+r[b]**2+r[j]**2+k*delta**2)
                dq[b] += tau*f*r[b]
                dq[j] += tau*f*r[j]
                dr[b] -= tau*f*(q[b]+k*delta)
                dr[j] -= tau*f*(q[j]-k*delta)
            elif op=='load':
                centers,weight = self.loads[i]
                p = self.c.p[i]
                s,ds = switch(q[i]-centers,.25/p,.5/p)
                value = v*(s@weight)
                H = r[b]*value
                dq[b] += f*value
                dr[i] -= f*r[b]*v*(ds@weight)
            elif op=='mark':
                value,deriv = self.local(q[b],i)
                H = r[e]*value
                dq[e] += f*value
                dr[b] -= f*r[e]*deriv
            else:
                H = -r[i]*q[e]
                dq[i] -= f*q[e]
                dr[e] += f*r[i]
            dr[start+a] -= df*H
        return out

    def evolve(self,state,reverse=False,tol=2e-11):
        interval = (self.end,0.) if reverse else (0.,self.end)
        sol = solve_ivp(self.rhs,interval,state,method='DOP853',rtol=tol,
                        atol=tol/30,max_step=.23,t_eval=[interval[1]])
        assert sol.success
        return sol.y[:,-1]

    def modal(self,x,errors):
        # Independent of the ODE time stepper. On this input slice the data
        # and record momenta vanish, and each load is on a flat sector.
        p = np.array(self.c.p)
        d = np.zeros(self.n,dtype=int)
        for prime,delta in errors:
            d[self.c.p.index(prime)] = delta
        raw = (x+d)%p
        q = np.zeros(self.n)
        r = np.zeros(self.n)
        tag = np.zeros(self.n)
        for op,i,v in self.c.gates:
            if op=='load':
                q[i] += v*self.c.contribution(i,int(raw[i]))/self.c.M
            elif op=='swap':
                j = i+v
                if min(i,j)==self.cut:
                    continue
                w = np.sqrt(1+2*self.k)
                c,s = np.cos(tau*w),np.sin(tau*w)
                a,b = (q[i]+q[j])/2,(r[i]+r[j])/2
                u,h = (q[i]-q[j])/2,(r[i]-r[j])/2
                u,h = c*u+s*h/w,c*h-s*u*w
                q[i],q[j],r[i],r[j] = a+u,a-u,b+h,b-h
            elif op=='mark':
                tag[i] = self.local(q[i],i)[0]
            # A repair only changes a site after its last load.
        return float(max(abs((d-p*tag+p/2)%p-p/2)))

    def trial(self,x,errors,tol=2e-11):
        p = np.array(self.c.p)
        n = self.n
        d = np.zeros(n)
        for prime,delta in errors:
            d[self.c.p.index(prime)] = delta
        raw = np.zeros(2*self.size)
        raw[:n] = ((x+d)%p)/p
        y = self.evolve(raw,tol=tol)
        back = self.evolve(y,True,tol)
        # Evaluate only after integration. No expected value enters rhs.
        sector = (y[:n]*p-x+p/2)%p-p/2
        clock = y[3*n:self.size] - (self.end-2.5*np.arange(len(self.c.gates)))
        peak = lambda a: float(max(abs(a)))
        return dict(rings=n,message=x,faults=errors,kappa=self.k,cut=self.cut,
                    first_sector=int(round(y[0]*p[0]))%3,
                    tolerance=tol,modal_sector_error=self.modal(x,errors),sector_error=peak(sector),record_error=peak(y[2*n:3*n]*p-d),
                    bus_error=peak(y[n:2*n]),momentum_error=peak(y[self.size:]),
                    trigger_error=peak(clock),reverse_error=peak(back-raw))


def run():
    cases = []
    for t in [1,2]:
        f = Flow(t)
        p = f.c.p
        for x,errors in [(0,[]),(10920,[(17,13)]),(5460,[(3,2)]),
                         (0,[(q,q-1) for q in p[-t:]]),
                         (10920,[(q,1) for q in p[:t]])]:
            cases.append(f.trial(x,errors))
        assert all(max(c[k] for k in c if k.endswith('_error'))<1e-5 for c in cases)
    edge = [(23,22),(29,28)]
    cases.append(Flow(2).trial(0,edge,tol=2e-12))
    assert cases[-1]['reverse_error']<1e-5
    pair = [(0,[(3,1),(17,7)]),(5005,[(19,11),(23,9)])]
    cases.extend(Flow(2).trial(x,e) for x,e in pair)
    assert [c['first_sector'] for c in cases[-2:]] == [0,1]
    assert all(max(c[k] for k in c if k.endswith('_error'))<1e-5 for c in cases)
    controls = [Flow(2,cut=3).trial(0,edge)]  # errors localized to one side
    controls.extend(Flow(2,cut=7).trial(x,e) for x,e in pair)
    for detune in (1e-5,1e-4,1e-3,.01):
        controls.append(Flow(2,detune=detune).trial(0,edge))
    controls.append(Flow(2,detune=.001).trial(0,edge,tol=3e-14))
    assert controls[1]['first_sector']==controls[2]['first_sector']
    assert max(c['sector_error'] for c in controls[1:3])>.5
    assert all((c['modal_sector_error']<.5)==(c['sector_error']<.5) for c in controls)
    return dict(nominal=cases,controls=controls)


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
