"""Continuous and stroboscopic checks for Resonance.md. NumPy/SciPy, no GPU."""
import json
from math import tau
import numpy as np
from scipy.integrate import solve_ivp
from check_resonance import P, M, W, LIMIT, HALF, ERRORS, OFFSETS, word

p = np.array(P)
weights = np.array(W)/M
offsets = np.array(OFFSETS)
center = tau*(offsets+HALF)/M
low, high = np.cos(tau*np.array([7507.5,7000])/M)
steps = np.zeros((69,7),int)
for j,(i,d) in enumerate(ERRORS):
    steps[j,i] = d
rays = np.cumsum([0,*P[:-1]])
# Weighted action of each data rail for the seven-ring phase.
rail_weight = np.concatenate([w*np.arange(q) for w,q in zip(weights,P)])
perms = np.array([np.concatenate([r+(-np.arange(q)-k)%q
                  for r,q,k in zip(rays,P,delta)]) for delta in steps])
# Each permutation is a collection of disjoint pairs and fixed points.
assert np.all(np.take_along_axis(perms,perms,axis=1) == np.arange(75))


def smooth(x, a, b):
    u = np.clip((x-a)/(b-a),0,1)
    return u*u*(3-2*u), 6*u*(1-u)/(b-a)


def gates(phi):
    angle = np.expand_dims(phi,-1)-center
    g,h = smooth(np.cos(angle),low,high)
    return g,-np.sin(angle)*h


def exhaustive():
    worst = back = 0.0
    count = failures = 0
    for start in range(0,LIMIT+1,192):
        values = np.arange(start,min(start+192,LIMIT+1))
        clean = values[:,None] % p
        y = (clean[:,None,:]+steps) % p
        # 69 parallel cosine overlaps. No nearest-word lookup.
        g,_ = gates(tau*np.sum(y*weights,axis=-1))
        assert np.all(g == np.eye(69)[None,:,:])
        # Continuous A9 output phases, one period. Action J=1.
        omega = 1+(y-g@steps)/p
        out = np.exp(1j*tau*omega)
        target = np.exp(1j*tau*clean/p)[:,None,:]
        worst = max(worst,float(np.max(abs(out-target))))
        back = max(back,float(np.max(abs(out*np.exp(-1j*tau*omega)-1))))
        assert np.all(np.rint(np.angle(out)*p/tau).astype(int)%p == clean[:,None,:])
        # Without the cross-coupling the readout simply reproduces y.
        failures += int(np.sum(np.any(y != clean[:,None,:],axis=2)))
        count += y.shape[0]*y.shape[1]
    assert worst < 1e-12 and back < 1e-12 and count == 753549 and failures == 742628
    return dict(cases=count,uncoupled_wrong=failures,max_phasor_error=worst,
                max_reverse_phasor_error=back)


def autonomous(t,z):
    # Complex coordinate q - i momentum, action |z|^2/2.
    I,J = (np.abs(z.reshape(2,7))**2)/2
    g,dg = gates(tau*(weights@I))
    omega = 1+(I-g@steps)/p
    feedback = (J-1)/p
    freq = 1+feedback-tau*weights*((dg@steps)@feedback)
    return 1j*np.r_[freq,omega]*z


def pulsed(stage, detune=0.0):
    # Full Hamilton equations. Includes derivatives w.r.t. control actions.
    k = .625*(1+detune)
    def rhs(t,z):
        q,m = z.real,-z.imag
        dq,dm = m.copy(),-q.copy()
        if stage == 0:
            phi = tau*(rail_weight@(np.abs(z[:75])**2/2))
            g,dg = gates(phi)
            delta = q[75]-q[76:]
            force = k*g[1:]*delta
            dm[75] -= force.sum()
            dm[76:] += force
            slope = k/2*(dg[1:]@(delta**2))*tau*rail_weight
            dq[:75] += slope*m[:75]
            dm[:75] -= slope*q[:75]
        elif stage == 1:
            dm[:75] -= k*(q[:75]-q[perms[0]])
        else:
            g,dg = smooth(np.abs(z[75:])**2/2, .25,.75)
            delta = q[:75]-q[perms]
            dm[:75] -= k*(g@delta)
            # Each unordered edge was counted twice in delta.
            slope = k/4*dg*np.sum(delta**2,axis=1)
            dq[75:] += slope*m[75:]
            dm[75:] -= slope*q[75:]
        return dq-1j*dm
    return rhs


def evolve(rhs,z,sign):
    r = solve_ivp(rhs,(0,sign*tau),z,method='DOP853',rtol=2e-12,atol=2e-14)
    assert r.success
    return r.y[:,-1]


def rails(x,j):
    z = np.zeros(144,complex)
    z[rays+x] = z[75+j] = np.sqrt(2)
    return z


def integrate(n,j,detune=0.0,clock=1.0):
    clean = n%p
    y = (clean+steps[j])%p
    z0 = rails(y,0)
    z = z0.copy()
    for stage in range(3):
        z = evolve(pulsed(stage,detune),z,clock)
    error = float(max(abs(z-rails(clean,j))))
    selected = [int(np.argmax(abs(z[r:r+q]))) for r,q in zip(rays,P)]
    good = bool(np.array_equal(selected,clean) and np.argmax(abs(z[75:]))==j)
    for stage in reversed(range(3)):
        z = evolve(pulsed(stage,detune),z,-clock)
    back = float(max(abs(z-z0)))
    if clock==1 and detune==0:
        assert good and max(error,back)<1e-8
    return [error,back,good]


def continuous():
    # All 69 error labels plus both sides of the tightest boundary.
    runs = [(int((7919*j+5460) % (LIMIT+1)),j) for j in range(69)]
    runs += [(n,j) for n in (0,LIMIT) for j,e in enumerate(ERRORS)
             if e in [(0,0),(5,13),(6,5)]]
    aerr = berr = 0.0
    checks = []
    for n,j in runs:
        y = (n%p+steps[j])%p
        z0 = np.sqrt(2.*np.r_[y,np.ones(7)]).astype(complex)
        z = evolve(autonomous,z0,1)
        expected = z0.copy()
        expected[7:] *= np.exp(1j*tau*(n%p)/p)
        aerr = max(aerr,float(max(abs(z-expected))))
        berr = max(berr,float(max(abs(evolve(autonomous,z,-1)-z0))))
        checks.append(integrate(n,j))
    assert max(aerr,berr)<1e-8
    return dict(cases=runs,autonomous_max=[aerr,berr],
                pulsed_max=[max(t) for t in zip(*[r[:2] for r in checks])])


def controls():
    # Closest pair of error centers. Sweep cumulative phase bias in lattice units.
    j = ERRORS.index((5,13))
    h = ERRORS.index((6,5))
    assert offsets[h]-offsets[j] == 15015
    sweep = {}
    for bias in [0,1540,1800,2047.5,2300,2555,4095]:
        g,_ = gates(tau*(LIMIT+offsets[j]+bias)/M)
        sweep[str(bias)] = [round(float(g[a]),9) for a in (j,h)]
    assert sweep["1540"]==[1,0] and sweep["2555"]==[0,1]
    drift = {str(e):integrate(LIMIT,j,detune=e) for e in (.001,.01,.05,.1,.25,.5)}
    timing = {str(c):integrate(LIMIT,j,clock=c) for c in (1.01,1.05,1.1,1.2,1.3)}
    assert not timing['1.3'][2]
    return dict(near_boundary_gains=sweep,relative_coupling_errors=drift,
                clock_factors=timing)


if __name__ == '__main__':
    print(json.dumps(dict(endpoint=exhaustive(),ode=continuous(),controls=controls()),indent=2))
