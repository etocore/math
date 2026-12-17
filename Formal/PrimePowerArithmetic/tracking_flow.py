"""Cartesian Hamilton equations for a moving oscillator and its local reference."""
import json
from math import sin, cos, sqrt, pi, tau
import numpy as np
from scipy.integrate import quad, solve_ivp

DURATION = 3.
PILOT = 5.
SEED = np.array([.73,-.12,.35,-.15,.7,.44,3.,4.,0.,0.])


def peak(x):
    return float(np.max(np.abs(x)))


def rotate(q,p,t):
    return q*np.cos(t)+p*np.sin(t),p*np.cos(t)-q*np.sin(t)


SIGNS = {1:(1,), 2:(1,-1), 4:(1,-1,-1,1), 8:(1,-1,-1,1,1,-1,-1,1),
         12:(1,-1,-1,1,1,-1,-1,1,1,-1,-1,1)}
COEFFS = (1,-6,9,-4)


def path(t,orientation):
    # Normalized local time. Return the first two derivatives of Z.
    dx=dy=ddx=ddy=0.
    for n,c in enumerate(COEFFS,1):
        k=orientation*tau*n
        a=c/sqrt(380)
        x,y=a*cos(k*t),-a*sin(k*t)
        dx+=k*y
        dy-=k*x
        ddx-=k*k*x
        ddy-=k*k*y
    return dx,dy,ddx,ddy


def scale(action,loops,sign):
    if np.any(action>=7):
        raise ValueError("carrier action outside design range")
    if loops==1:
        a=np.sqrt(1+action)
        return a,.5/a
    a=np.sqrt(4+sign*action/loops)
    return a,sign/(2*loops*a)


def integrate(initial,loops=8,amplitude=2.,bias=0.,wobble=0.,slope=0.,cosine=0.,second=0.,third=0.,gain=1.,
              tol=2e-13,profile=None):
    # Normalized gate time t in [0,1]. Clock s is a separate coordinate.
    # The setting "bias" is the difference in rates in rad/physical time.
    v=initial.copy()
    trace=[]
    for stage in range(loops):
        sign=SIGNS[loops][stage]

        def rhs(t,z):
            x1,x2,p1,p2,X,Y,U,V,s,_=z
            q,p=(x1+x2)/2,(p1+p2)/2
            d,b=(x1-x2)/2,(p1-p2)/2
            j=d*d+b*b
            a,da=scale(j,loops,sign)
            radius=sqrt(U*U+V*V)
            if radius<.1:
                raise ValueError("reference too small")
            c,h=U/radius,V/radius
            u,v=c*X+h*Y,c*Y-h*X
            dx,dy,ddx,ddy=path(loops*(s-initial[8])-stage,sign)
            dx*=loops*gain
            dy*=loops*gain
            a0=tau
            a1=tau+da*(dx*v-dy*u)
            common=(5.3+amplitude*sin(tau*t)) if profile is None else profile(t)
            wb=DURATION*common
            wr=DURATION*(common-bias-wobble*sin(tau*t)-slope*(2*t-1)
                         -cosine*cos(tau*t)-second*cos(2*tau*t)-third*cos(3*tau*t))
            # The last radial force on the reference is reciprocal.
            radial=-a*(dx*u+dy*v)/radius
            return [a0*p+a1*b,a0*p-a1*b,-a0*q-a1*d,-a0*q+a1*d,
                    wb*Y+a*(c*dx-h*dy),-wb*X+a*(h*dx+c*dy),
                    wr*V+radial*c,-wr*U+radial*h,
                    1.,-a*loops**2*gain*(ddx*v-ddy*u)]

        grid=np.linspace(stage/loops,(stage+1)/loops,201)
        sol=solve_ivp(rhs,(grid[0],grid[-1]),v,method='DOP853',
                      rtol=tol,atol=tol/30,t_eval=grid)
        assert sol.success
        v=sol.y[:,-1].copy()
        trace.extend(sol.y.T if stage==0 else sol.y.T[1:])
    return np.array(trace)


def summary(seed,loops=8,amplitude=2.,bias=0.,wobble=0.,slope=0.,cosine=0.,second=0.,third=0.,gain=1.,tol=2e-13,profile=None):
    z=integrate(seed,loops,amplitude,bias,wobble,slope,cosine,second,third,gain,tol,profile)
    last=z[-1]
    # Independent free comparison only. Never passed to the gate.
    theta=DURATION*(5.3 if profile is None else quad(profile,0,1,epsabs=1e-13,epsrel=1e-13)[0])
    env=rotate(*seed[4:6],theta)
    pilot=rotate(*seed[6:8],theta-DURATION*bias)
    energy=np.sum(z[:,4:8]**2,axis=1)/2
    return dict(loops=loops,amplitude=amplitude,bias=bias,wobble=wobble,slope=slope,cosine=cosine,second=second,third=third,gain=gain,
                swap=peak(last[:4]-seed[[1,0,3,2]]),
                identity=peak(last[:4]-seed[:4]),
                environment=peak(last[4:6]-env),reference=peak(last[6:8]-pilot),
                clock=peak(last[8:]-seed[8:]-[1.,0.]),
                joint_action_error=peak(energy-energy[0]),
                action_transferred=peak(np.sum(z[:,4:6]**2,axis=1)/2-np.sum(seed[4:6]**2)/2),
                min_reference=float(np.hypot(z[:,6],z[:,7]).min()))


def profiles():
    # Unseen by the interaction, defined only for the free environmental terms.
    yield 'constant',lambda t:5.3
    yield 'ramp',lambda t:4.8+4.8*(t-.5)
    yield 'rapid',lambda t:5.3+1.9*cos(17*tau*t)+.4*sin(23*tau*t)
    yield 'smooth_step',lambda t:5.3+2.3*np.tanh(70*(t-.5))


def run():
    rng=np.random.default_rng(71328)
    matched=[summary(SEED,amplitude=a) for a in (0.,.0053,.053,.53,2.)]
    cases=[]
    for label,profile in profiles():
        for j in range(6):
            seed=SEED.copy()
            seed[:4]=rng.uniform(-1,1,4)
            seed[4:6]=rotate(rng.uniform(0,1),0,rng.uniform(-pi,pi))
            seed[6:8]=rotate(PILOT,0,rng.uniform(-pi,pi))
            row=summary(seed,profile=profile)
            row['profile']=label
            cases.append(row)
    errors={k:max(row[k] for row in cases+matched) for k in
            ('swap','environment','reference','clock','joint_action_error')}
    assert max(errors.values())<1e-8
    off=summary(SEED,gain=0.)
    assert off['identity']<1e-9 and off['swap']>.5
    # A second positive gate with different drift, no rewind or reset.
    mid=integrate(SEED,amplitude=2.)[-1]
    end=integrate(mid,profile=dict(profiles())['ramp'])[-1]
    undo=dict(data=peak(end[:4]-SEED[:4]),
              environment=peak(end[4:6]-rotate(*SEED[4:6],DURATION*(5.3+4.8))),
              reference=peak(end[6:8]-rotate(*SEED[6:8],DURATION*(5.3+4.8))),
              clock=peak(end[8:]-[2,0]))
    assert max(undo.values())<1e-9
    stress=[summary(SEED,loops=m,**{kind:value}) for m in SIGNS
            for kind in ('bias','slope','wobble','cosine','second','third') for value in (.01,.001)]
    def error(m,kind,key='swap',size=.01):
        return next(r[key] for r in stress if r['loops']==m and r[kind]==size)
    # The ramp still deposits momentum in the clock to first order.
    assert abs(error(8,'slope','clock',.001)/.001-6*2*134/380)<1e-4
    assert error(4,'bias') < error(1,'bias')/100
    assert error(4,'slope') < error(2,'slope')/100
    assert error(8,'cosine') < error(4,'cosine')/100
    assert error(8,'second') > 100*error(8,'cosine')
    assert error(12,'second') < error(8,'second')/100
    assert error(12,'third') > 100*error(12,'second')
    return dict(matched=matched,control_off=off,additional=cases,maxima=errors,
                two_positive_gates=undo,differential=stress)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
