"""Finite dynamic environment. Cartesian Hamilton equations and modal coefficients."""
import json
from math import cos, sin, pi, tau, sqrt
import numpy as np
from scipy.integrate import solve_ivp

W = 4*pi/sqrt(7)
C = 4*pi*pi
R = 1.5
G = 2.0


def pulse(t, w):
    # h=sin(pi*t)^4, f=(h''+w^2 h)/C and its derivative.
    h = sin(pi*t)**4
    dh = pi*sin(tau*t)-pi/2*sin(2*tau*t)
    d2 = 2*pi*pi*(cos(tau*t)-cos(2*tau*t))
    d3 = 2*pi*pi*tau*(-sin(tau*t)+2*sin(2*tau*t))
    return (d2+w*w*h)/C, (d3+w*w*dh)/C


def compensator(w, g):
    return g*g*w*(w*w-W*W)*(35/128)/(C*C)


def rotate(q,p,t):
    return q*np.cos(t)+p*np.sin(t), p*np.cos(t)-q*np.sin(t)


def peak(x):
    return float(np.max(np.abs(x)))


def spring_control():
    # Ordinary potential coupling with dynamic back-action on one mode.
    # Both channels share a bounded, coordinate-dependent spring.
    def evolve(initial,sign):
        def rhs(_,v):
            q,p = v[:5],v[5:]
            k = .625*(1+.025*sin(q[4]))
            d = q[:4:2]-q[1:4:2]
            out = np.empty(10)
            out[:4] = sign*tau*p[:4]
            out[5:9] = -sign*tau*(q[:4]+k*np.array([d[0],-d[0],d[1],-d[1]]))
            out[4] = W*p[4]
            out[9] = -W*q[4]-sign*pi*.625*.025*cos(q[4])*(d@d)
            return out
        sol = solve_ivp(rhs,(0,1),initial,method='DOP853',rtol=2e-13,atol=5e-15,
                        t_eval=np.linspace(0,1,1001))
        assert sol.success
        return sol.y.T
    seed = np.array([.73,0.,1.,0.,.7,0.,0.,0.,0.,.44])
    trace = evolve(seed,1)
    end = trace[-1]
    signal,pilot = trace[-101:,[1,6]],trace[-101:,[3,8]]
    obs = np.sum(signal*pilot,axis=1)/np.sum(pilot*pilot,axis=1)
    # Invert just the carrier and interaction Hamiltonian. Bath runs forward.
    local = evolve(end,-1)[-1]
    flip = np.r_[np.ones(5),-np.ones(5)]
    only = flip.copy()
    only[-1] = 1
    result = dict(read_error=peak(obs-.73),raw_error=abs(end[1]-.73),
                  bath_change=peak(end[[4,9]]-rotate(.7,.44,W)),
                  partial_inverse=peak((local-seed)[[0,1,2,3,5,6,7,8]]))
    for name,mask in [('carrier_flip',only),('full_flip',flip)]:
        z = evolve(end*mask,1)[-1]*mask
        result[name] = peak((z-seed)[[0,1,2,3,5,6,7,8]])
        result[name+'_bath'] = peak((z-seed)[[4,9]])
    assert result['partial_inverse']>1e-4 and result['full_flip']<1e-9
    return result


def cartesian(seed, modes, compensate=True, tol=2e-13, periods=2):
    # Each mode is (design frequency, actual frequency, coupling).
    # State = q1,q2,p1,p2, Q1,P1,...,clock angle, clock momentum.
    k = sum(compensator(w,g) for w,_,g in modes) if compensate else 0.
    def rhs(_,z):
        v = np.empty_like(z)
        q,d = (z[0]+z[1])/2,(z[0]-z[1])/2
        p,b = (z[2]+z[3])/2,(z[2]-z[3])/2
        J = R*d*d+b*b/R
        F = J/(1+J)
        u = 3*pi+k*F/(1+J)**2
        v[-2],v[-1] = 1.,0.
        for l,(w,actual,g) in enumerate(modes):
            i = 4+2*l
            f,df = pulse(z[-2],w)
            u += g*z[i]*f/(1+J)**2
            v[i] = actual*z[i+1]
            v[i+1] = -actual*z[i]-g*f*F
            v[-1] -= g*z[i]*df*F
        v[0],v[1] = tau*p+u*b/R,tau*p-u*b/R
        v[2],v[3] = -tau*q-u*R*d,-tau*q+u*R*d
        return v
    times = np.linspace(0.,periods,200*periods+1)
    sol = solve_ivp(rhs,(0.,periods),seed,method='DOP853',rtol=tol,atol=tol/30,t_eval=times)
    assert sol.success
    return sol.y.T,times


def trial(seed,modes,compensate=True,tol=2e-13):
    trace,t = cartesian(seed,modes,compensate,tol)
    free = np.empty((len(t),2*len(modes)))
    for l,(_,actual,_) in enumerate(modes):
        i = 4+2*l
        free[:,i-4],free[:,i-3] = rotate(seed[i],seed[i+1],actual*t)
    delta = trace[:,4:-2]-free
    return dict(compensated=compensate,modes=modes,tol=tol,
                swap=peak(trace[200,:4]-seed[[1,0,3,2]]),
                data_after_two=peak(trace[-1,:4]-seed[:4]),
                transient=peak(delta),bath_at_one=peak(delta[200]),bath_at_two=peak(delta[-1]),
                clock_error=peak(trace[200::200,-2:]-np.array([[1.,0.],[2.,0.]])))


def coefficients(w,actual,g=G,compensate=True):
    # Driven unit response r and integrals of f against free and forced motion.
    def rhs(t,z):
        f,_ = pulse(t,w)
        return (actual*z[1],-actual*z[0]-f, f*cos(actual*t),
                f*sin(actual*t),f*z[0])
    sol = solve_ivp(rhs,(0.,1.),np.zeros(5),method='DOP853',rtol=5e-14,atol=2e-16)
    assert sol.success
    a,b,l,m,h = sol.y[:,-1]
    return (g*a,g*b,g*l,g*m,g*g*h+(compensator(w,g) if compensate else 0.))


def run():
    rng = np.random.default_rng(413)
    modes = [(W,W,G)]
    extra = [(W,W,G),(sqrt(2)*W,sqrt(2)*W,1.7)]
    z = np.array([.73,0.,.35,-.15,.7,.44,0.,0.])
    y = np.r_[z[:6],-.43,.67,0.,0.]
    primary = trial(z,modes)
    refined = trial(z,modes,tol=4e-14)
    two = trial(y,extra)
    incomplete = trial(y,extra,False)
    assert incomplete['bath_at_one']<1e-9 and incomplete['swap']>1e-4
    trials = [primary,refined,two]
    for _ in range(40):
        tests = modes if len(trials)%2 else extra
        trials.append(trial(np.r_[rng.normal(size=4+2*len(tests)),0.,0.],tests))
    worst = {name:max(row[name] for row in trials) for name in
             ('swap','data_after_two','bath_at_one','bath_at_two','clock_error')}
    assert max(worst.values())<1e-9 and primary['transient']>.01
    dw = 1e-5
    slope = (coefficients(W,W+dw,1.)[-1]-coefficients(W,W-dw,1.)[-1])/(2*dw)
    assert abs(slope-5/(64*pi*pi))<1e-9
    return dict(spring=spring_control(),primary=primary,refined=refined,
                two_modes=two,uncorrected_phase=incomplete,integrations=len(trials),
                worst=worst,phase_derivative=slope,analytic_derivative=5/(64*pi*pi))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
