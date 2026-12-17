"""Canonical phase measurement, paired carrier pulses and cleanup."""
import json
from math import cos, sin, pi, tau
import numpy as np
from scipy.integrate import solve_ivp
from environment_flow import G, W, R, peak, pulse, compensator

T = .25
A = 2.
C = tau**4
B0,B1,B2 = 231/1024,189*pi**2/256,441*pi**4/64
# State: two carrier positions, two momenta, bath Q,P, estimate nu,Pi,
# snapshot Yq,Yp and their momenta, pulse clock s,L.
B = slice(4,6)
Y = slice(8,10)
PY = slice(10,12)


def rot(v, angle):
    a,b = v
    return np.array([a*np.cos(angle)+b*np.sin(angle), b*np.cos(angle)-a*np.sin(angle)])


def J(v):
    return np.array([v[1],-v[0]])


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def shift(z, m, scale):
    # Exact flow of P b_Q - Q b_P, with b depending on nu.
    b = rot((scale*A,0.),m*T*z[6])
    z[7] -= m*T*dot(b,z[B]+b/2)
    z[B] += b


def snapshot(z, m, scale):
    # Exact flow of scale * P_Y . Rot(m*T*nu) X, including both kicks.
    angle = m*T*z[6]
    dx = scale*J(rot(z[PY],-angle))
    dy = scale*rot(z[B]+dx/2,angle)
    z[7] -= m*T*dot(z[PY],J(dy))
    z[B] += dx
    z[Y] += dy


def angle_shear(z):
    # H = Pi * signed_angle(Y,X) / T on a nonsingular chart.
    x,y = z[B],z[Y]
    if np.any(np.minimum(dot(x,x),dot(y,y)) < 1e-16):
        raise ValueError('zero phase vector')
    angle = np.arctan2(dot(x,J(y)),dot(x,y))
    if np.any(abs(angle) >= pi-1e-10):
        raise ValueError('phase branch boundary')
    z[6] += angle/T
    z[PY] += (z[7]/T)*J(y)/dot(y,y)
    ratio = 1-2*z[7]/(T*dot(x,x))
    if np.any(ratio<=0):
        raise ValueError("angle shear crosses the origin")
    z[B] *= np.sqrt(ratio)


def sense(z, w):
    shift(z,0,1)
    snapshot(z,0,1)
    z[B] = rot(z[B],w*T)
    angle_shear(z)
    snapshot(z,-1,-1)
    shift(z,1,-2)
    z[B] = rot(z[B],w*T)
    shift(z,2,1)
    z[7] -= T*A*A


def erase(z, w):
    shift(z,-2,1)
    z[B] = rot(z[B],w*T)
    shift(z,-1,-2)
    z[7] -= T*A*A
    snapshot(z,1,1)
    angle_shear(z)
    z[B] = rot(z[B],w*T)
    snapshot(z,0,-1)
    shift(z,0,1)


def kick(v):
    return 4*G**2*v*v*(B2-2*v*v*B1+v**4*B0)/C**2


def shape(s,v):
    # b=sin^6(pi*s). h=(D²+v²)b/C, f=(D²+v²)h.
    h,f,df = 0.,0.,0.
    for n,c in enumerate((10,-15,6,-1)):
        k = tau*n
        r = v*v-k*k
        b = c/(32*C)
        h += r*b*cos(k*s)
        f += r*r*b*cos(k*s)
        df -= r*r*b*k*sin(k*s)
    return f,df,4*v*h


def integrate(z,w,which,tol=3e-13):
    # w is the physical parameter only. The controller uses the measured v.
    def rhs(_,u):
        a,d = (u[0]+u[1])/2,(u[0]-u[1])/2
        p,b = (u[2]+u[3])/2,(u[2]-u[3])/2
        action = R*d*d+b*b/R
        q,m,v = u[4:7]
        s = u[12]
        if which=='old':
            # Environment.md with the design frequency now canonical.
            F,der = action/(1+action),1/(1+action)**2
            f,df = pulse(s,v)
            dv = 2*v*sin(pi*s)**4/(4*pi*pi)
            k = compensator(v,G)
            dk = G*G*(3*v*v-W*W)*(35/128)/(4*pi*pi)**2
            plus,minus = tau,3*pi
        else:
            F,der = ((cos(action),-sin(action)) if which==0
                     else (sin(action),cos(action)))
            f,df,dv = shape(s,v)
            k,dk = 0.,0.
            plus,minus = pi,1.5*pi
        speed = minus+(G*q*f+k*F)*der
        r = np.zeros_like(u)
        r[0],r[1] = plus*p+speed*b/R,plus*p-speed*b/R
        r[2],r[3] = -plus*a-speed*R*d,-plus*a+speed*R*d
        r[4],r[5] = w*m,-w*q-G*F*f
        r[7] = -G*F*q*dv-dk*F*F/2
        r[12],r[13] = 1.,-G*F*q*df
        if len(u)==15:
            # Optional passive quadrature for the integrated action check.
            r[14] = (q*q+m*m)/2
        return r
    sol = solve_ivp(rhs,(0.,1.),z,method='DOP853',rtol=tol,atol=tol/30)
    assert sol.success
    z[:] = sol.y[:,-1]


def start(pair,bath):
    return np.r_[pair,bath,np.zeros(8)]


def run_gate(seed,w,mode='paired',tol=3e-13,rate=None,erase_rate=None):
    z = seed.copy()
    sense(z,w)
    estimate = z[6]
    measured = z.copy()
    actual = w if rate is None else rate
    if mode=='old':
        integrate(z,actual,'old',tol)
        length=1
    else:
        integrate(z,actual,0,tol)
        integrate(z,actual,1,tol)
        length=2
    prior = z[7]
    if mode=='paired':
        z[7] -= kick(z[6])
    after = z.copy()
    final = actual if erase_rate is None else erase_rate
    erase(z,final)
    info = dict(physical=w,during=actual,erasing=final,estimate=estimate,mode=mode,
                acquisition_error=peak(np.r_[measured[B]-rot(seed[B],2*T*w),
                                             measured[7:12],estimate-w]),
                raw_meter_momentum=prior,corrected_momentum=after[7],
                swap=peak(z[:4]-seed[[1,0,3,2]]),
                bath=peak(z[B]-rot(seed[B],2*T*(w+final)+actual*length)),
                meter=peak(z[6:12]),clock=peak(z[12:]-seed[12:]-[length,0.]))
    return z,info


def pilot_test(seed, w, error):
    """Run the same sensing blocks on a separate physical reference."""
    v = w*(1+error)
    z = seed.copy()
    bath = z[B].copy()
    pilot = np.array([.3,-.4])
    z[B] = pilot
    sense(z,v)
    measured = z[6]
    # During each interval the other oscillator simply advances freely.
    after = rot(z[B],2*v)
    z[B] = rot(bath,2*T*w)
    for idx in (0,1):
        integrate(z,w,idx)
    z[7] -= kick(z[6])
    final = rot(z[B],2*T*w)
    z[B] = after
    erase(z,v)
    return dict(relative_bias=error,estimate=measured,
                swap=peak(z[:4]-seed[[1,0,3,2]]),
                bath=peak(final-rot(bath,(2+4*T)*w)),
                pilot=peak(z[B]-rot(pilot,(2+4*T)*v)),meter=peak(z[6:12]))


def check_sensor():
    """Finite-difference symplectic test off the blank initialization slice."""
    def sensor(x):
        z = np.r_[np.zeros(4),x,0.,0.]
        sense(z,5.1)
        erase(z,5.1)
        return z[4:12]
    x = np.array([.5,.25,.015,-.004,.01,-.005,.003,-.005])
    symp = np.zeros((8,8))
    for i,j in ((0,1),(2,3),(4,6),(5,7)):
        symp[i,j],symp[j,i] = 1.,-1.
    h = 1e-5
    D = np.column_stack([(sensor(x+h*e)-sensor(x-h*e))/(2*h) for e in np.eye(8)])
    return peak(D.T@symp@D-symp)


def exposure_test():
    """Verify the free-subtracted bath action on two complementary pulses."""
    w = 5.3
    j = np.arange(4)
    h = (w*w-(j*tau)**2)*np.array([10.,-15.,6.,-1.])/(32*C)
    expected = G**2/2*(w*w*h[0]**2 + np.sum((w*w+(j[1:]*tau)**2)*h[1:]**2)/2)
    rows = []
    for x in (0.,.2,1.,2.,3.):
        z = np.r_[start([x,0.,0.,0.],[.7,.44]),0.]
        sense(z,w)
        base = z[B]@z[B]/2
        integrate(z,w,0)
        first = z[14]-base
        integrate(z,w,1)
        rows.append(dict(input=x,first=first,combined=z[14]-2*base))
    assert max(abs(row['combined']-expected) for row in rows)<1e-10
    return dict(expected=expected,examples=rows)


def run():
    rng = np.random.default_rng(169)
    seed = start([.73,-.12,.35,-.15],[.7,.44])
    controls = [run_gate(seed,5.3,mode)[1] for mode in ('old','uncleared','paired')]
    assert controls[0]['meter']>1e-4 and controls[1]['meter']>1e-4
    cases = []
    for j in range(40):
        a = rng.uniform(-pi,pi)
        amp = 0 if j<4 else rng.uniform(0,1)
        v = start(rng.normal(size=4),[amp*cos(a),amp*sin(a)])
        w = [2.,4.,6.,8.][j] if j<4 else rng.uniform(2,8)
        end,r = run_gate(v,w)
        back,_ = run_gate(end,w)
        r['return_data'] = peak(back[:4]-v[:4])
        r['return_bath'] = peak(back[B]-rot(v[B],2*w*(2+4*T)))
        r['return_meter'] = peak(back[6:12])
        r['return_clock'] = peak(back[12:]-[4,0])
        cases.append(r)
    maxima = {k:max(abs(r[k]) for r in cases) for k in (
        'acquisition_error','corrected_momentum','swap','bath','meter','clock',
        'return_data','return_bath','return_meter','return_clock')}
    assert max(maxima.values())<1e-8
    stress = [run_gate(seed,5.3,rate=5.3*(1+e))[1] for e in (1e-5,.001,.01)]
    # Outside the promised band the phase wrap is observable in the harness.
    alias = start([0]*4,[0,0])
    sense(alias,5.3+tau/T)
    pilot = [pilot_test(seed,5.3,e) for e in (0.,1e-5,.001,.01)]
    assert max(pilot[0][k] for k in ('swap','meter','pilot','bath'))<1e-9
    defect = check_sensor()
    assert defect<1e-7
    return dict(controls=controls,random_and_rest_cases=len(cases),maxima=maxima,
                separate_pilot=pilot,sensor_symplectic_defect=defect,exposure=exposure_test(),
                rest_example=cases[0],changed_after_sensing=stress,
                alias=dict(physical=5.3+tau/T,estimate=alias[6]))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))

