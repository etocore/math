"""Paced five-pulse BB1 swap with both recoils, a clock and free comparators."""
import json
from math import acos, cos, pi, sin, sqrt, tau
import numpy as np
from scipy.integrate import quad, solve_ivp
from axis_flow import K, SEED, peak, rates
from paced_flow import ETA, wave

G = 3*pi
NU = 3*pi/10
PHI = acos(-.25)
PULSES = ((.5,0.),(1.,PHI),(2.,3*PHI),(1.,PHI),(.5,0.))
ZERO = (0.,)*5


def schedule(errors,gates,adjoint):
    for gate in range(gates):
        inverse = adjoint and gate==1
        for i in (reversed(range(5)) if inverse else range(5)):
            width,phase = PULSES[i]
            yield width,phase+(pi if inverse else 0.),errors[i],inverse


def product(seed,errors,gates,speed,ripple,offset,plane,adjoint):
    # Independently integrate each area in clock coordinates. For variable
    # gain, elapsed time is the exact primitive of the clock shape.
    X,Y,U,V = seed[4:8]
    alpha = K*(X*X+Y*Y-U*U-V*V)/2
    eta = ETA*speed
    def primitive(x):
        r = tau*x
        u = sin(r)-sin(2*r)/2
        v = sin(3*r)/3-sin(4*r)/4
        return (cos(alpha)*u+sin(alpha)*v)/(tau*sqrt(2))
    a = seed[:2]+1j*seed[2:4]
    left = 0.
    for width,phase,err,inverse in schedule(errors,gates,adjoint):
        angle = G*width*(1+err)*eta/2
        if ripple:
            def integrand(x):
                t = left+width*(x+eta*primitive(x))
                f = wave(x,alpha)[0]
                return sin(tau*t/5+offset)*f*(1+eta*f)
            angle += G*width*ripple*quad(integrand,0,1,epsabs=1e-13,epsrel=1e-13)[0]
        axis = np.array([[0.,np.exp(-1j*phase)],[np.exp(1j*phase),0.]])
        if plane=='xz':
            axis = np.array([[sin(phase),cos(phase)],[cos(phase),-sin(phase)]])
        a = (cos(angle)*np.eye(2)-1j*sin(angle)*axis)@a
        left += width
    a *= 1. if adjoint else np.exp(-1j*NU*left)
    return np.r_[a.real,a.imag]


def measure(seed=SEED,errors=ZERO,gates=1,speed=1.,ripple=0.,offset=0.,
            plane='xy',adjoint=False,tol=3e-13):
    """Advance across each clock crossing with no state reset.

    A ripple denotes an externally imposed sinusoidal gain of one period
    per gate. The last coordinate integrates work from this source.
    """
    assert seed[8]==0 and len(errors)==5 and speed in (0.,1.)
    assert plane in ('xy','xz') and (not adjoint or gates==2)
    state = np.r_[seed,seed[4:8],0.]
    eta = speed*ETA
    elapsed = left = 0.
    stats = {}
    def record(**values):
        for k,x in values.items():
            stats[k] = max(stats.get(k,0.),peak(x))

    for width,phase,err,inverse in schedule(errors,gates,adjoint):
        c = cos(phase)
        d,w = (sin(phase),0.) if plane=='xy' else (0.,sin(phase))
        # The fifth harmonic is orthogonal to both clock shapes. It gives
        # mean frequency pi/10 on the inverse with no boundary jump.
        change = pi/10-NU if inverse else 0.
        gain = 1+err
        right = left+width
        def rhs(t,z):
            q,r,p,b,X,Y,U,V,s,L,x,y,u,v,_ = z
            alpha = K*(X*X+Y*Y-U*U-V*V)/2
            local = (s-left)/width
            f,fx,fa = wave(local,alpha)
            nu = NU+change*(1-cos(5*tau*local))
            nux = change*5*tau*sin(5*tau*local)
            norm = (q*q+r*r+p*p+b*b)/2
            h = 1+eta*f
            g = G*(gain+ripple*sin(tau*t/5+offset))
            dg = G*ripple*(tau/5)*cos(tau*t/5+offset)
            A = c*(q*r+p*b)+d*(q*b-r*p)+w*(q*q+p*p-r*r-b*b)/2
            D = g*A-eta*L/(h*h)
            torque = K*D*fa
            wb,wr = rates(t)
            return (nu*p+g*f*(c*b-d*r+w*p),nu*b+g*f*(c*p+d*q-w*b),
                    -nu*q-g*f*(c*r+d*b+w*q),-nu*r-g*f*(c*q-d*p-w*r),
                    (wb+torque)*Y,-(wb+torque)*X,(wr-torque)*V,-(wr-torque)*U,
                    1/h,-(D*fx+nux*norm)/width,wb*y,-wb*x,wr*v,-wr*u,dg*f*A)

        def crossing(t,z):
            return z[8]-right
        crossing.terminal = True
        sol = solve_ivp(rhs,(elapsed,elapsed+2*width),state,events=crossing,
                        method='DOP853',rtol=tol,atol=tol/30,dense_output=True)
        assert sol.success and sol.status==1
        time = np.linspace(elapsed,sol.t[-1],401)
        z = sol.sol(time).T
        elapsed = float(sol.t[-1])
        state = z[-1]
        q,r,p,b,X,Y,U,V,s,L,x,y,u,v,work = z.T
        A = c*(q*r+p*b)+d*(q*b-r*p)+w*(q*q+p*p-r*r-b*b)/2
        shift = change*(1-np.cos(5*tau*(s-left)/width))
        norm = np.sum(z[:,:4]**2,axis=1)/2
        B,P = (X*X+Y*Y)/2,(U*U+V*V)/2
        f = np.array([wave(a,K*w)[0] for a,w in zip((s-left)/width,B-P)])
        g = G*(gain+ripple*np.sin(tau*time/5+offset))
        # The internal clock-plus-drive Hamiltonian changes by the work
        # supplied by the gain ripple. Rate sources act only on B and P.
        record(bath_action=B-seed[4:6]@seed[4:6]/2,
               pilot_action=P-seed[6:8]@seed[6:8]/2,
               carrier_action=(np.sum(z[:,:4]**2,axis=1)-seed[:4]@seed[:4])/2,
               generator_error=A-A[0],balance=L/(1+eta*f)+g*f*A+shift*norm-seed[9]-work,
               peak_bath=z[:,4:6]-z[:,10:12],peak_pilot=z[:,6:8]-z[:,12:14],
               peak_momentum=L-seed[9],peak_clock_offset=s-time,
               peak_mixing=g*f,peak_axis_boundary_momentum=L[-1]-seed[9])
        left = right

    target = seed[[1,0,3,2]] if gates%2 else seed[:4]
    stats.update(data=peak(state[:4]-target),bath=peak(state[4:6]-state[10:12]),
                 pilot=peak(state[6:8]-state[12:14]),elapsed_error=abs(elapsed-left),
                 momentum=abs(float(state[9]-seed[9])),source_work=float(state[14]),
                 clock_position=abs(float(state[8]-left)),
                 product_error=peak(state[:4]-product(seed,errors,gates,speed,ripple,offset,plane,adjoint)))
    return stats


def run():
    dark = SEED.copy()
    dark[4:8] = 0.
    dark[9] = .73
    loaded = np.array([4.5,0.,0.,0.,1.,0.,3.,4.,0.,-.37])
    rows = dict(ideal=measure(),dark=measure(dark),loaded=measure(loaded),
                shared_1pct=measure(errors=(.01,)*5),
                shared_5pct=measure(errors=(.05,)*5),
                alternating_1pct=measure(errors=(.01,-.01,.01,-.01,.01)),
                centre_1pct=measure(errors=(0.,0.,.01,0.,0.)),
                flat_clock=measure(speed=0.),two=measure(gates=2),
                two_shared_1pct=measure(errors=(.01,)*5,gates=2),
                xz_ideal=measure(plane='xz'),
                xz_shared_1pct=measure(plane='xz',errors=(.01,)*5),
                adjoint_1pct=measure(errors=(.01,)*5,gates=2,adjoint=True),
                xz_adjoint_1pct=measure(plane='xz',errors=(.01,)*5,gates=2,adjoint=True),
                ripple_1pct=measure(ripple=.01),
                shifted_ripple_1pct=measure(ripple=.01,offset=.7))
    keys = ('balance','product_error','generator_error','carrier_action',
            'bath_action','pilot_action','elapsed_error','clock_position')
    for name,row in rows.items():
        assert max(row[k] for k in keys)<1e-8, (name,row)
        if 'ripple' not in name:
            assert max(row[k] for k in ('bath','pilot','momentum',
                                         'peak_axis_boundary_momentum'))<1e-8
    assert max(rows[k]['data'] for k in ('ideal','dark','loaded','two','xz_ideal',
                                          'adjoint_1pct','xz_adjoint_1pct'))<1e-8
    assert min(rows['ideal'][k] for k in ('peak_momentum','peak_bath','peak_pilot'))>.01
    assert rows['shared_1pct']['data'] < rows['shared_5pct']['data'] < .001
    assert rows['centre_1pct']['data']>.001 and rows['flat_clock']['data']>.5
    assert rows['ripple_1pct']['data']<1e-8 and rows['ripple_1pct']['momentum']>.01
    assert min(rows['shifted_ripple_1pct'][k] for k in ('momentum','bath','pilot'))>1e-5
    return rows


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
