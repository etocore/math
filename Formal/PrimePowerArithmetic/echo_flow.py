"""Full reciprocal equations for the compensated program on nine rings."""
import json
from math import pi,tau
import numpy as np
from chain_flow import Flow,switch
from check_echo import program


class Echo(Flow):
    def __init__(self,detune,order=3):
        super().__init__(2)
        n=self.n
        self.order=order
        self.g=program(n,order)
        self.size=5*n+len(self.g)
        self.end=2.5*len(self.g)
        self.links=.625*(1+np.broadcast_to(detune,(n-1,)))

    def rhs(self,_,state):
        n=self.n
        q,r=state.reshape(2,-1)
        out=np.zeros_like(state)
        dq,dr=out.reshape(2,-1)
        start=5*n
        z,w=q[start:],r[start:]
        dq[start]=1
        u=np.clip(z[:-1]-2,0.,1.)
        dq[start+1:]=u**3*(10+u*(-15+6*u))
        dr[start:-1]=-30*u**2*(1-u)**2*w[1:]
        for a in np.flatnonzero((z>1)&(z<2)):
            op,s,i,j,k=self.g[a]
            x=z[a]-1
            f=140*(x*(1-x))**3
            df=420*x*x*(1-x)**2*(1-2*x)
            if op=='pair':
                strength=self.links[min(i,j)-3*n]
                delta=q[i]-q[j]
                H=pi*k*(q[i]**2+q[j]**2+r[i]**2+r[j]**2+strength*delta**2)
                dq[i]+=tau*k*f*r[i]
                dq[j]+=tau*k*f*r[j]
                dr[i]-=tau*k*f*(q[i]+strength*delta)
                dr[j]-=tau*k*f*(q[j]-strength*delta)
            elif op=='add':
                H=k*q[i]*r[j]
                dq[j]+=f*k*q[i]
                dr[i]-=f*k*r[j]
            elif op=='repair':
                H=-r[s]*q[4*n+s]
                dq[s]-=f*q[4*n+s]
                dr[4*n+s]+=f*r[s]
            else:
                centers,weights=self.loads[s]
                p=self.c.p[s]
                g,dg=switch(q[s]-centers,.25/p,.5/p)
                v,dv=g@weights,dg@weights
                left,right,e=n+s,2*n+s,4*n+s
                if op=='load':
                    H=k*(r[left]+r[right])*v
                    dq[left]+=f*k*v
                    dq[right]+=f*k*v
                    dr[s]-=f*k*(r[left]+r[right])*dv
                else:
                    assert op=='mark'
                    val,deriv=self.local(q[left]+q[right]-v,s)
                    H=r[e]*val
                    dq[e]+=f*val
                    dr[left]-=f*r[e]*deriv
                    dr[right]-=f*r[e]*deriv
                    dr[s]+=f*r[e]*deriv*dv
            dr[start+a]-=df*H
        return out

    def test(self,x,faults,tol=2e-12):
        n=self.n
        p=np.array(self.c.p)
        d=np.array(faults)
        init=np.zeros(2*self.size)
        init[:n]=((x+d)%p)/p
        y=self.evolve(init,tol=tol)
        z=self.evolve(y,True,tol)
        peak=lambda a:float(np.max(np.abs(a)))
        return dict(order=self.order,detune=(self.links/.625-1).tolist(),x=x,faults=faults,
                    tol=tol,sector=peak((y[:n]*p-x+p/2)%p-p/2),
                    record=peak(y[4*n:5*n]*p-d),work=peak(y[n:4*n]),
                    momenta=peak(y[self.size:]),reverse=peak(z-init),
                    clocks=peak(y[5*n:self.size]-(self.end-2.5*np.arange(len(self.g)))))


if __name__=='__main__':
    edge=[0]*7+[22,28]
    rows=[Echo(.001).test(0,edge),Echo(.025).test(0,edge),
          Echo([.025,-.025]*4).test(5005,[0]*6+[11,9,0]),
          Echo(-.025).test(10920,[2,4]+[0]*7)]
    # Keep the failed coarse integration. Score the boundary case only
    # after two refinements, against the independent modal prediction.
    for tol in (2e-13,3e-14):
        rows.append(Echo(-.025).test(10920,[2,4]+[0]*7,tol))
    print(json.dumps(rows,indent=2))
    for row in rows[:3]+rows[4:]:
        assert max(row[k] for k in ('sector','record','work','momenta','reverse','clocks'))<1e-4
