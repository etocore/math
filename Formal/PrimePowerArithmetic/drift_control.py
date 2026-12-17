"""Finite-time frequency drift control for the previous paired calibration gate."""
import json
from math import cos, pi, sin, tau
import numpy as np
from scipy.integrate import solve_ivp
from calibration_flow import (A, B, G, R, T, angle_shear, kick, peak, rot,
                              run_gate, shape, shift, snapshot, start)
from calibration_reuse import phase

SEED = start([.73, -.12, .35, -.15], [.7, .44])
W = 5.3
RATE = tau/3


def accumulated(t, amp):
    """Integral of the physical frequency from zero to t."""
    return W*t + amp*(1-cos(RATE*t))/RATE


def pulse(z, amp, which, tol):
    # Paired branch of calibration_flow.integrate. Frequency affects only
    # the physical mode. External time is independent of the pulse clock.
    def rhs(t, u):
        w = W + amp*sin(RATE*t)
        a, d = (u[0]+u[1])/2, (u[0]-u[1])/2
        p, b = (u[2]+u[3])/2, (u[2]-u[3])/2
        action = R*d*d + b*b/R
        q, m, v = u[4:7]
        F, der = ((cos(action), -sin(action)) if which == 0
                  else (sin(action), cos(action)))
        f, df, dv = shape(u[12], v)
        speed = 1.5*pi + G*q*f*der
        r = np.zeros_like(u)
        r[0], r[1] = pi*p + speed*b/R, pi*p - speed*b/R
        r[2], r[3] = -pi*a - speed*R*d, -pi*a + speed*R*d
        r[4], r[5] = w*m, -w*q - G*F*f
        r[7] = -G*F*q*dv
        r[12], r[13] = 1., -G*F*q*df
        return r

    left = 2*T + which
    sol = solve_ivp(rhs, (left, left+1), z, method='DOP853', rtol=tol, atol=tol/30)
    assert sol.success
    z[:] = sol.y[:, -1]


def evolve(amp, compact, tol=3e-13, first_extra=0.):
    """Only the freely evolving mode in each wait knows its elapsed phase."""
    z = SEED.copy()

    def wait(t):
        z[B] = rot(z[B], accumulated(t+T, amp) - accumulated(t, amp)
                   + (first_extra if t == 0 else 0.))

    shift(z, 0, 1)
    if compact:
        phase(z, -1, 1)
    else:
        snapshot(z, 0, 1)
    wait(0)
    if compact:
        phase(z, 1, 1)
    else:
        angle_shear(z)
        snapshot(z, -1, -1)
    shift(z, 1, -2)
    wait(T)
    shift(z, 2, 1)
    z[7] -= T*A*A
    measured = z[6]

    for idx in (0, 1):
        pulse(z, amp, idx, tol)
    z[7] -= kick(z[6])

    shift(z, -2, 1)
    wait(2+2*T)
    shift(z, -1, -2)
    z[7] -= T*A*A
    if compact:
        phase(z, 1, -1)
    else:
        snapshot(z, 1, 1)
        angle_shear(z)
    wait(2+3*T)
    if compact:
        phase(z, -1, -1)
    else:
        snapshot(z, 0, -1)
    shift(z, 0, 1)
    return z, measured


def run():
    constant, _ = run_gate(SEED, W)
    rows = []
    for compact in (False, True):
        for amp in (0., .0053, .053, .53, 2.):
            z, estimate = evolve(amp, compact)
            check, _ = evolve(amp, compact, tol=5e-14)
            assert peak(z-check) < 1e-9
            assert abs(estimate-accumulated(T, amp)/T) < 1e-12
            if amp == 0:
                assert peak(z-constant) < 1e-10
            rows.append(dict(sensor='compact' if compact else 'snapshot',
                             amplitude=amp, estimate=estimate,
                             carrier=peak(z[:4]-SEED[[1, 0, 3, 2]]),
                             bath=peak(z[B]-rot(SEED[B], accumulated(3, amp))),
                             sensor_error=peak(z[6:12]), clock=peak(z[12:]-[2, 0]),
                             refinement=peak(z-check)))

    # Independent first-wait perturbation. A unit phase increment translates
    # the free-subtracted bath endpoint by R(3W) J (A,0) to first order.
    h = 1e-5
    def residual(e):
        z, _ = evolve(0., True, tol=5e-14, first_extra=e)
        return z[B]-rot(SEED[B], 3*W+e)
    slope = (residual(h)-residual(-h))/(2*h)
    predicted = rot((0., -A), 3*W)
    assert peak(slope-predicted) < 1e-7
    return dict(rows=rows, first_wait_slope=slope.tolist(),
                predicted_slope=predicted.tolist())


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
