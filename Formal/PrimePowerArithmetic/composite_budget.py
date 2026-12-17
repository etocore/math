"""Equal peak traceless drive. Integrate the clock and carrier in wall time."""
import json
from math import cos, pi, sin, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from axis_flow import peak
from paced_flow import ETA, wave
from composite_chain import WIDTH, PHASE, matrix, X, Z


def test(label,error):
    # alpha = pi/4 attains the peak |f|=2 at local clock position 1/2.
    # Oscillator actions are conserved, so only the fixed shape enters here.
    paced = label=='paced_bb1'
    direct = label=='direct'
    schedule = [(1.,0.)] if direct else list(zip(WIDTH,PHASE))
    dilation = 6 if paced else 1
    duration = sum(d for d,_ in schedule)*dilation
    nu = 1.5*pi/duration
    state = np.r_[np.eye(2,dtype=complex).ravel(),0.]
    elapsed = start = 0.
    max_drive = 0.
    for d,angle in schedule:
        width = d*dilation
        axis = cos(angle)*X+sin(angle)*Z
        def rhs(t,z):
            u = (z[-1].real-start)/width
            if paced:
                f = wave(u,pi/4)[0]
                h,drive = 1+ETA*f,pi*f/2
            else:
                h,drive = 1.,pi*sin(pi*u)**2
            K = nu*np.eye(2)+(1+error)*drive*axis
            return np.r_[(-1j*K@z[:4].reshape(2,2)).ravel(),1/h]
        def stop(t,z):
            return z[-1].real-(start+width)
        stop.terminal = True
        sol = solve_ivp(rhs,(elapsed,elapsed+2*width),state,events=stop,
                        rtol=3e-13,atol=1e-14,method='DOP853')
        assert sol.status==1
        elapsed = sol.t[-1]
        state = sol.y[:,-1]
        start += width
        max_drive = max(max_drive,pi*abs(wave(.5,pi/4)[0])/2 if paced else pi)
    gate = state[:4].reshape(2,2)
    check = matrix('direct' if direct else 'xz',[error]*5)
    assert peak(gate-check)<1e-9 and abs(elapsed-duration)<1e-9
    return dict(model=label,gain_error=error,nominal_peak=max_drive,
                elapsed=float(elapsed),chain_time=36+32*duration,
                product_error=peak(gate-check),operator_error=float(np.linalg.norm(gate-X,2)))


if __name__=='__main__':
    print(json.dumps([test(m,e) for m in ('direct','uniform_bb1','paced_bb1')
                      for e in (0.,.01,.0448)],indent=2))
