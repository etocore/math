"""A geometric swap using relative angle and action. Test all ten coordinates."""
import json
from math import atan2, cos, pi, sin, sqrt, tau
import numpy as np
from scipy.integrate import quad, solve_ivp
from tracking_flow import SEED, DURATION, peak, rotate

K = 12
CUT = 2.60
CASES = {
    'matched': (0.,0.,0.,0.,0.),
    'bias': (.001,0.,0.,0.,0.),
    'ramp': (0.,.01,0.,0.,0.),
    'mixed': (.001,.01,.01,3.,.74),
    'off_grid': (0.,0.,.01,2.5,.17),
    'resonant_cos': (0.,0.,.01,12.,0.),
    'resonant_sin': (0.,0.,.01,12.,-pi/2),
    'second_cos': (0.,0.,.01,24.,0.),
}


def mismatch(t,case):
    bias,ramp,size,n,phase = case
    return DURATION*(bias+ramp*(2*t-1)+size*cos(tau*n*t+phase))


def drive(s):
    h = tau*K
    c,d = cos(h*s),cos(2*h*s)
    a,b = sin(h*s),sin(2*h*s)
    x,y = (a-b/2)/2,(c-d)/K
    dx,dy = h*(c-d)/2,h*(-a+2*b)/K
    ddx,ddy = h*h*(-a+2*b)/2,h*h*(-c+4*d)/K
    return x,y,dx,dy,ddx,ddy


def chart(phi):
    # Periodic C2 extension, equal to the signed angle on the certified arc.
    if abs(phi)<=CUT:
        return phi,1.
    z = (abs(phi)-CUT)/(pi-CUT)
    w = 1-z**3*(10-15*z+6*z*z)
    return phi*w,w-abs(phi)*30*z*z*(1-z)**2/(pi-CUT)


def moments(case):
    # Independent endpoint integrals for testing, never fed to the ODE.
    def integral(f):
        return quad(f,0,1,epsabs=1e-13,epsrel=1e-13,limit=200)[0]
    return (integral(lambda t:mismatch(t,case)),
            integral(lambda t:mismatch(t,case)*drive(t)[1]),
            integral(lambda t:mismatch(t,case)*drive(t)[3]))


def start(phase=0.,pilot_phase=0.):
    z = SEED.copy()
    z[4:6] = rotate(1.,0.,pilot_phase+phase)
    z[6:8] = rotate(5.,0.,pilot_phase)
    return z


def integrate(initial,case,tol=3e-13,gain=1.,shift=0.):
    # Independent external time t. The pulse only depends on clock position s.
    def rhs(t,z):
        q1,q2,p1,p2,X,Y,U,V,s,_ = z
        d,b = (q1-q2)/2,(p1-p2)/2
        B,P = (X*X+Y*Y)/2,(U*U+V*V)/2
        if min(B,P)<1e-5:
            raise ValueError('phase undefined near a dark oscillator')
        f,df = chart(atan2(V*X-U*Y,U*X+V*Y))
        _,_,dx,dy,ddx,ddy = drive(s-initial[8])
        A = sqrt(1+d*d+b*b)
        extra = gain*(dx*B-dy*f)/(2*A)
        rate = DURATION*(5.3+2*sin(tau*t+shift))
        wb,wr = rate+gain*A*dx,rate-mismatch(t,case)
        flux = gain*A*dy*df
        return [tau*p1+extra*b,tau*p2-extra*b,-tau*q1-extra*d,-tau*q2+extra*d,
                wb*Y+flux*X/(2*B),-wb*X+flux*Y/(2*B),
                wr*V-flux*U/(2*P),-wr*U-flux*V/(2*P),
                1.,-gain*A*(ddx*B-ddy*f)]
    sol = solve_ivp(rhs,(0.,1.),initial,rtol=tol,atol=tol/30,method='DOP853',
                    t_eval=np.linspace(0,1,2401))
    assert sol.success
    return sol.y.T


def predicted(z,case):
    angle,dy,work = moments(case)
    q,p = (z[0]+z[1])/2,(z[2]+z[3])/2
    d,b = (z[0]-z[1])/2,(z[2]-z[3])/2
    A = sqrt(1+d*d+b*b)
    x,y = rotate(d,b,pi+dy/(2*A))
    return np.array([q+x,q-x,p+y,p-y,*rotate(*z[4:6],3*5.3),
                     *rotate(*z[6:8],3*5.3-angle),z[8]+1,z[9]-A*work])


def trial(z,case,tol=3e-13,gain=1.):
    trace = integrate(z,case,tol,gain)
    last = trace[-1]
    X,Y,U,V = trace[:,4:8].T
    phi = np.arctan2(V*X-U*Y,U*X+V*Y)
    B,P = (X*X+Y*Y)/2,(U*U+V*V)/2
    end = predicted(z,case)
    row = dict(swap=peak(last[:4]-z[[1,0,3,2]]),identity=peak(last[:4]-z[:4]),
               bath=peak(last[4:6]-end[4:6]),pilot=peak(last[6:8]-end[6:8]),
               clock=peak(last[8:]-z[8:]-[1.,0.]),peak_clock=peak(trace[:,9]-z[9]),
               total_action_error=peak(B+P-B[0]-P[0]),min_bath_action=float(min(B)),
               max_abs_angle=peak(phi),transfer=peak(B-B[0]))
    if gain==1. and peak(phi)<=CUT:
        row['formula_error'] = peak(last-end)
    return row


def run():
    seed = start(.17,.8)
    trials = {name:trial(seed,case) for name,case in CASES.items()}
    for name,row in trials.items():
        assert row['formula_error']<1e-8
        if name in ('matched','bias','ramp','mixed'):
            assert max(row[k] for k in ('swap','bath','pilot','clock'))<1e-8
    assert trials['resonant_cos']['swap']>1e-5 and trials['resonant_cos']['clock']<1e-8
    assert trials['resonant_sin']['swap']<1e-8 and trials['resonant_sin']['clock']>.05
    rng = np.random.default_rng(8583)
    sweep = []
    for n in range(12):
        z = start(rng.uniform(-.2,.2),rng.uniform(-pi,pi))
        z[:4] = rng.uniform(-1,1,4)
        if n==0:
            z[:4] = [4.5,0.,0.,0.]
        case = (.001,.01,.01,float(n),rng.uniform(-pi,pi))
        row = trial(z,case)
        assert max(row[k] for k in ('swap','bath','pilot','clock','formula_error'))<1e-8
        sweep.append(row)
    off = trial(seed,CASES['mixed'],gain=0.)
    assert off['identity']<1e-9 and off['swap']>.5
    outside = trial(start(1.95),CASES['matched'])
    assert outside['max_abs_angle']>CUT and outside['swap']>.01
    mid = integrate(seed,CASES['mixed'])[-1]
    last = integrate(mid,CASES['ramp'],shift=.7)[-1]
    goal = seed.copy()
    goal[4:6] = rotate(*seed[4:6],6*5.3)
    goal[6:8] = rotate(*seed[6:8],6*5.3-.003)
    goal[8] += 2
    assert peak(last-goal)<1e-8
    refined = trial(seed,CASES['ramp'],tol=5e-14)
    return dict(trials=trials,sweep=sweep,control_off=off,outside_chart=outside,
                twice_vs_free=peak(last-goal),refined_ramp=refined)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
