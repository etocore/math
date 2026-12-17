"""Action-preserving carrier control. Integrate both oscillator recoils and the clock."""
import json
from math import cos, pi, sin, tau
import numpy as np
from scipy.integrate import quad, solve_ivp

K = .37
NU = 1.5*pi
SEED = np.array([.73,-.12,.35,-.15,.7,.44,3.,4.,0.,0.])


def rates(t):
    """Independent external rates over normalized time. Duration is three."""
    return (3*(4.7+1.2*sin(tau*2.7*t)+.43*t),
            3*(6.2+.85*cos(tau*(.7*t+2*t*t))-.8*t))


def peak(a):
    return float(np.max(np.abs(a)))


def rotate(x,y,a):
    return x*np.cos(a)+y*np.sin(a), y*np.cos(a)-x*np.sin(a)


def free_angles(t):
    # For comparison only. Neither integral is used by the controlled dynamics.
    return [quad(lambda u: rates(u)[i],0,t,epsabs=1e-12,epsrel=1e-12)[0]
            for i in (0,1)]


def integrate(initial, mode='axes', area_error=0., gates=1):
    """One or two forward gates. All ten coordinates persist across the boundary."""
    assert mode in ('axes','frozen','off','direct')
    k = K if mode=='axes' else 0.
    current = initial.copy()
    trajectory = [current]
    for stage in range(2*gates):
        j = stage%2
        def rhs(t,z):
            q,r,p,b,X,Y,U,V,s,_ = z
            wb,wr = rates(t)
            if mode=='direct':
                f = pi*sin(pi*s)**2
                df = pi*pi*sin(tau*s)
                a = q*r+p*b
                dq,dr,dp,db = b,p,-r,-q
                torque = 0.
            else:
                alpha = k*(X*X+Y*Y-U*U-V*V)/2 if mode=='axes' else .29
                c,h = cos(alpha+j*pi/2),sin(alpha+j*pi/2)
                gain = 0. if mode=='off' else 1.+j*area_error
                f = gain*tau*sin(tau*s)**2
                df = gain*tau*tau*sin(2*tau*s)
                zaxis,yaxis = (q*q+p*p-r*r-b*b)/2,q*b-r*p
                a = c*zaxis+h*yaxis
                torque = k*f*(c*yaxis-h*zaxis)
                dq,dr = c*p-h*r,-c*b+h*q
                dp,db = -c*q-h*b,c*r+h*p
            return [NU*p+f*dq,NU*b+f*dr,-NU*q+f*dp,-NU*r+f*db,
                    (wb+torque)*Y,-(wb+torque)*X,(wr-torque)*V,-(wr-torque)*U,
                    1.,-df*a]

        start,end = stage/2,(stage+1)/2
        sol = solve_ivp(rhs,(start,end),current,method='DOP853',
                        t_eval=np.linspace(start,end,101),rtol=2e-13,atol=1e-14)
        assert sol.success
        trajectory.extend(sol.y.T[1:])
        current = sol.y[:,-1].copy()
    return np.array(trajectory)


def measure(initial,mode='axes',area_error=0.,gates=1):
    path = integrate(initial,mode,area_error,gates)
    last = path[-1]
    target = initial[[1,0,3,2]] if gates%2 else initial[:4]
    theta,phi = free_angles(gates)
    def departure(state,t):
        a,b = free_angles(t)
        return (peak(state[4:6]-rotate(*initial[4:6],a)),
                peak(state[6:8]-rotate(*initial[6:8],b)))
    mid = departure(path[100],.5)
    B = np.sum(path[:,4:6]**2,axis=1)/2
    P = np.sum(path[:,6:8]**2,axis=1)/2
    return dict(carrier=peak(last[:4]-target),
                bath=peak(last[4:6]-rotate(*initial[4:6],theta)),
                pilot=peak(last[6:8]-rotate(*initial[6:8],phi)),
                clock=peak(last[8:]-initial[8:]-[gates,0.]),
                bath_action=peak(B-B[0]),pilot_action=peak(P-P[0]),
                midpoint_bath=mid[0],midpoint_pilot=mid[1],
                peak_clock_momentum=peak(path[:,9]-initial[9]))


def run():
    rng = np.random.default_rng(4721)
    seeds = [SEED]
    for bath,pilot in [(0.,5.),(1.,0.),(0.,0.)]:
        seeds.append(np.array([4.5,0.,0.,0.,bath,0.,pilot,0.,0.,0.]))
    for _ in range(12):
        seeds.append(np.r_[rng.uniform(-1.,1.,4),rotate(rng.uniform(0.,1.),0.,rng.uniform(-pi,pi)),
                           rotate(rng.uniform(0.,5.),0.,rng.uniform(-pi,pi)),0.,rng.uniform(-1.,1.)])
    records = [measure(seed) for seed in seeds]
    keys = ('carrier','bath','pilot','clock','bath_action','pilot_action')
    maxima = {k:max(r[k] for r in records) for k in keys}
    controls = {mode:measure(SEED,mode) for mode in ('off','frozen','direct')}
    controls['second_area_plus_1pct'] = measure(SEED,area_error=.01)
    twice = measure(SEED,gates=2)
    assert max(maxima.values())<1e-8
    assert min(records[0]['midpoint_bath'],records[0]['midpoint_pilot'])>.01
    for r in (twice,controls['frozen'],controls['direct']):
        assert max(r[k] for k in keys)<1e-8
    assert controls['off']['carrier']>.1
    bad = controls['second_area_plus_1pct']
    assert min(bad[k] for k in ('carrier','bath','pilot'))>1e-5
    return dict(cases=len(records),maxima=maxima,example=records[0],
                dark=records[1:4],controls=controls,two_positive=twice)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
