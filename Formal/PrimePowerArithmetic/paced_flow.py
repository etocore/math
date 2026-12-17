"""Test a swap whose phase comes from a nonuniform canonical clock."""
import json
from math import cos, pi, sin, sqrt, tau
import numpy as np
from scipy.integrate import solve_ivp
from axis_flow import K, SEED, peak, rates, rotate

ETA = 1/3
GAIN = tau/ETA


def wave(s,alpha):
    a,b = cos(alpha),sin(alpha)
    x = tau*s
    u,v = (cos(x)-cos(2*x))/sqrt(2),(cos(3*x)-cos(4*x))/sqrt(2)
    du = tau*(-sin(x)+2*sin(2*x))/sqrt(2)
    dv = tau*(-3*sin(3*x)+4*sin(4*x))/sqrt(2)
    return a*u+b*v,a*du+b*dv,a*v-b*u


def simulate(seed=SEED,gates=1,speed=1.,gain=1.,link=K,stiffness=0.,
             tol=2e-13,profile=rates):
    # The final four coordinates are independent free comparators.
    # Terminate on clock crossings, so no duration is imposed on the flow.
    def rhs(t,z):
        q,r,p,b,X,Y,U,V,s,L,x0,y0,u0,v0 = z
        d,e = (q-r)/2,(p-b)/2
        J = d*d+e*e
        alpha = link*(X*X+Y*Y-U*U-V*V)/2
        f,fs,fa = wave(s,alpha)
        eta = speed*ETA
        h = 1+eta*f
        g = gain*GAIN
        D = g*J-eta*L/(h*h)
        torque = link*D*fa
        wb,wr = profile(t)
        # Optional symmetry-breaking control, applied to both bath copies.
        spring = stiffness*(1+.5*sin(3*tau*t))
        return (tau*p+g*f*e,tau*b-g*f*e,-tau*q-g*f*d,-tau*r+g*f*d,
                (wb+torque)*Y,-(wb+torque+spring)*X,
                (wr-torque)*V,-(wr-torque)*U,
                1/h,-D*fs,wb*y0,-(wb+spring)*x0,wr*v0,-wr*u0)

    def stop(t,z):
        return z[8]-gates
    stop.terminal = True
    assert seed[8]==0
    out = solve_ivp(rhs,(0.,2.*gates),np.r_[seed,seed[4:8]],events=stop,
                    method='DOP853',rtol=tol,atol=tol/30,dense_output=True)
    assert out.success and out.status==1
    t = out.t[-1]
    z = out.sol(np.linspace(0,t,1000*gates+1)).T
    end = z[-1]
    target = seed[[1,0,3,2]] if gates%2 else seed[:4]
    B,P = (z[:,4]**2+z[:,5]**2)/2,(z[:,6]**2+z[:,7]**2)/2
    q,r,p,b = seed[:4]
    x,y = rotate((q-r)/2,(p-b)/2,gates*pi*speed*gain)
    predicted = [(q+r)/2+x,(q+r)/2-x,(p+b)/2+y,(p+b)/2-y]
    row = dict(data=peak(end[:4]-target),identity=peak(end[:4]-seed[:4]),
               bath=peak(end[4:6]-end[10:12]),pilot=peak(end[6:8]-end[12:]),
               clock_position=abs(float(end[8]-gates)),elapsed_error=abs(t-gates),
               momentum=abs(float(end[9]-seed[9])),
               bath_action=peak(B-B[0]),pilot_action=peak(P-P[0]),
               peak_bath=peak(z[:,4:6]-z[:,10:12]),peak_pilot=peak(z[:,6:8]-z[:,12:]),
               peak_momentum=peak(z[:,9]-seed[9]),peak_clock_offset=peak(z[:,8]-np.linspace(0,t,len(z))))
    if not stiffness:
        row['formula_error'] = peak(end[:4]-predicted)
    return row


def run():
    rng = np.random.default_rng(45786)
    seeds = [SEED]
    for bath,pilot in ((0.,0.),(1.,0.),(0.,5.),(1.,5.)):
        seeds.append(np.array([4.5,0.,0.,0.,bath,0.,pilot,0.,0.,.73]))
    for _ in range(16):
        seeds.append(np.r_[rng.uniform(-1,1,4),
                            rotate(rng.uniform(0.,1.),0.,rng.uniform(-pi,pi)),
                            rotate(rng.uniform(0.,5.),0.,rng.uniform(-pi,pi)),
                            0.,rng.uniform(-2.,2.)])
    records = [simulate(seed) for seed in seeds]
    keys = ('data','bath','pilot','momentum','elapsed_error','clock_position',
            'bath_action','pilot_action','formula_error')
    maxima = {k:max(r[k] for r in records) for k in keys}
    assert max(maxima.values())<1e-8
    assert min(records[0][k] for k in ('peak_bath','peak_pilot','peak_clock_offset'))>.001
    controls = dict(flat_clock=simulate(speed=0.),no_force=simulate(gain=0.),
                    fixed_wave=simulate(link=0.),gain_high=simulate(gain=1.01),
                    speed_high=simulate(speed=1.01),reciprocal=simulate(speed=1.01,gain=1/1.01),
                    spring=simulate(stiffness=.05))
    for name in ('flat_clock','no_force'):
        assert controls[name]['identity']<1e-8 and controls[name]['data']>.5
    for name in ('gain_high','speed_high'):
        assert controls[name]['data']>.001 and controls[name]['momentum']<1e-8
    for name in ('fixed_wave','reciprocal'):
        assert max(controls[name][k] for k in keys)<1e-8
    assert controls['spring']['momentum']>1e-5
    twice = simulate(gates=2)
    long_run = simulate(gates=64,tol=5e-14)
    assert max(row[k] for row in (twice,long_run) for k in keys)<1e-7
    return dict(cases=len(records),maxima=maxima,example=records[0],dark=records[1:4],
                controls=controls,two=twice,sixty_four=long_run)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
