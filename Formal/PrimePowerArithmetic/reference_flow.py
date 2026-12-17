"""Reciprocal Hamilton equations, integrated gate by gate in pulse area."""
import json
from math import cos, pi, sin, tau
import numpy as np
from scipy.integrate import solve_ivp
from chain_flow import Flow, switch
from check_reference import schedule


def drift(s, edge):
    return .025*sin(tau*(s+.117*edge))


def read(v):
    # [signal q_left,q_right,p_left,p_right, reference q_left,...].
    x,y,u,w = v[1],v[3],v[5],v[7]
    dot, rho = x*u+y*w, u*u+w*w
    if rho >= .25:
        h,dh = 1/rho,-1/rho**2
    else:
        a = 1-4*rho
        h,dh = 4*(1+a+a*a), -16*(1+2*a)
    return dot*h, (u*h,w*h,x*h+2*u*dot*dh,y*h+2*w*dot*dh)


def gate(z, edge, backwards=False, replay=True, mismatch=0., tol=1e-12, swapped=False, weight=1.):
    # z[8:10] is the receiving partial sum and its momentum.
    # The last pair is a local internal clock and its conjugate momentum.
    # A negative gate runs the same Hamiltonian with the opposite sign.
    def field(_,v):
        s = v[10]
        t = s if replay else 1-s
        e = drift(t,edge)
        de = (.025*tau*cos(tau*(t+.117*edge)))*(1 if replay else -1)
        r = np.empty(12)
        r[10],r[11] = 1.,0.
        for j,eps in ((0,e if swapped else e+mismatch),(4,e+mismatch if swapped else e)):
            k = .625*(1+eps)
            delta = v[j]-v[j+1]
            f = k*delta
            r[j] = tau*v[j+2]
            r[j+1] = tau*v[j+3]
            r[j+2] = -tau*(v[j]+f)
            r[j+3] = -tau*(v[j+1]-f)
            r[11] -= pi*.625*de*delta**2
        r[8] = r[9] = 0.
        if .9 < s < 1.:
            a = 10*(s-.9)
            b = weight*1400*(a*(1-a))**3
            db = weight*42000*(a*(1-a))**2*(1-2*a)
            value,(dx,dy,du,dw) = read(v)
            r[8] = b*value
            kick = b*v[9]
            r[1] += kick*dy
            r[3] -= kick*dx
            r[5] += kick*dw
            r[7] -= kick*du
            r[11] -= db*v[9]*value
        return r
    cuts = [1.,.9,0.] if backwards else [0.,.9,1.]
    for i,j in zip(cuts,cuts[1:]):
        sol = solve_ivp(field,(i,j),z,method='DOP853',rtol=tol,atol=tol/30)
        assert sol.success
        z = sol.y[:,-1]
    return z


class Reference(Flow):
    def __init__(self, mismatch=0., double=False):
        super().__init__(2)
        self.mismatch = mismatch
        self.copies = 2 if double else 1
        self.steps = []
        for op,i,j,a,k in schedule(self.n):
            order = range(self.copies) if op in ('init','send') else range(1)
            for copy in order if k>0 else reversed(order):
                self.steps.append((op,i,j,a,k,copy))
        self.count = 4*self.n+10*(self.n-1)*self.copies

    def evolve_chain(self,state,reverse=False,replay=True,tol=1e-12):
        q,r = state.copy().reshape(2,-1)
        n = self.n
        for op,i,j,a,direction,copy in reversed(self.steps) if reverse else self.steps:
            k = -direction if reverse else direction
            src,dst = (n+i,n+j) if i<j else (2*n+i,2*n+j)
            b = 4*n+5*(self.copies*a+copy)
            if op=='init':
                q[b] += k*q[src]
                q[b+2] += k
                r[src] -= k*r[b]
            elif op=='send':
                z = np.r_[q[b:b+2],r[b:b+2],q[b+2:b+4],r[b+2:b+4],q[dst],r[dst],q[b+4],r[b+4]]
                z = gate(z,a,k<0,replay or direction>0,tol=tol,
                         mismatch=self.mismatch,swapped=bool(copy),weight=1/self.copies)
                q[b:b+2],r[b:b+2] = z[:2],z[2:4]
                q[b+2:b+4],r[b+2:b+4] = z[4:6],z[6:8]
                q[dst],r[dst],q[b+4],r[b+4] = z[8:]
            elif op=='repair':
                q[i] -= k*q[3*n+i]
                r[3*n+i] += k*r[i]
            else:
                centers,weights = self.loads[i]
                p = self.c.p[i]
                g,dg = switch(q[i]-centers,.25/p,.5/p)
                v,dv = g@weights,dg@weights
                l,h,e = n+i,2*n+i,3*n+i
                if op=='load':
                    q[l] += k*v
                    q[h] += k*v
                    r[i] -= k*(r[l]+r[h])*dv
                else:
                    assert op=='mark'
                    val,deriv = self.local(q[l]+q[h]-v,i)
                    q[e] += k*val
                    r[l] -= k*r[e]*deriv
                    r[h] -= k*r[e]*deriv
                    r[i] += k*r[e]*deriv*dv
        return np.r_[q,r]

    def test(self,x,errors,replay=True,tol=1e-12):
        p = np.array(self.c.p)
        n = self.n
        raw = np.zeros(2*self.count)
        raw[:n] = (x+np.array(errors))%p/p
        y = self.evolve_chain(raw,False,replay,tol)
        z = self.evolve_chain(y,True,replay,tol)
        peak = lambda a:float(np.max(np.abs(a)))
        return dict(x=x,changes=errors,replay=replay,tol=tol,
                    sector=peak((y[:n]*p-x+p/2)%p-p/2),
                    record=peak(y[3*n:4*n]*p-errors),
                    scratch=peak(np.r_[y[n:3*n],y[4*n:]]),reverse=peak(z-raw))


def run():
    m = Reference()
    edge = [0]*7+[22,28]
    trials = [m.test(0,edge),m.test(5005,[0]*6+[11,9,0]),
              m.test(10920,[2,4]+[0]*7),m.test(10920,[2,4]+[0]*7,tol=1e-13),
              m.test(0,edge,False)]
    # Stress reciprocal derivatives with nonzero receiver momentum.
    z = np.array([.7,.04,.03,.02,1.,.01,-.02,.03,-.5,.01,0.,0.])
    err = float(np.max(abs(gate(gate(z,3),3,True)-z)))
    assert err < 1e-8
    for row in trials:
        assert max(row['sector'],row['record'],row['reverse']) < 1e-6
        assert (row['scratch']<1e-6) == row['replay']
    # Compare a single transfer and role exchange on the same perturbed word.
    pair = [Reference(1e-5,double).test(10920,[2,4]+[0]*7) for double in (False,True)]
    assert max(pair[1][k] for k in ('sector','record','scratch','reverse'))<1e-6
    return dict(trials=trials,loaded_gate_roundtrip=err,single_and_swapped=pair)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
