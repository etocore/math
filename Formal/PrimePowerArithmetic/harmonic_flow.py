"""Seven-channel interference experiment. Run with NumPy and SciPy."""
import json
from math import tau
import numpy as np
from scipy.integrate import solve_ivp
from check_resonance import P, W, M, LIMIT, HALF, OFFSETS, ERRORS
from resonance_flow import gates, steps, weights

p = np.array(P)
b = (M//p+p//2)%p-p//2
q = np.array([max(set(P)-{v}) for v in P])
cut = 1-np.cos(np.pi/q)
lo = np.cos(tau*p*7507.5/M)
hi = np.cos(tau*p*7000/M)


def response(theta, depth=5, derivative=False):
    """Return relative correction phasors and optionally d/dtheta.
    No access to the 69 error labels, message or true error."""
    t = np.asarray(theta)[...,None]
    z = np.exp(1j*t)
    modes = z**p
    # Powers of the shared carrier are implemented with complex products.
    carrier = z**(-b)
    if depth == 'exact':
        r = np.clip((modes.real-lo)/(hi-lo), 0, 1)
        g = r*r*(3-2*r)
        h = carrier*np.exp(1j*(b/p)*np.angle(modes))
        if derivative:
            dg = -6*r*(1-r)*p*modes.imag/(hi-lo)
            dh = 0  # piecewise constant; cut lies inside a zero-gain region
    else:
        # Bounded arithmetic for (1 + R^(2^depth))^-1.
        R = (1-modes.real)/cut
        g = 1/(1+R)
        if derivative:
            dg = -p*modes.imag/cut*g*g
        for _ in range(depth):
            den = g*g+(1-g)**2
            if derivative:
                dg = dg*2*g*(1-g)/(den*den)
            g = g*g/den
        h = carrier*(1+1j*(b/p)*modes.imag)
        if derivative:
            dh = -1j*b*h+carrier*(1j*b*modes.real)
    out = 1+g*(h-1)
    if derivative:
        return out, dg*(h-1)+g*dh
    return out


def evaluate():
    keys = ['bank','exact',0,1,2,3,4,5]
    results = {str(k):dict(wrong_words=0,worst_sector_error=0.,max_complex_error=0.,
                            min_magnitude=2.) for k in keys}
    total = 0
    for j in range(0,LIMIT+1,180):
        n = np.arange(j,min(j+180,LIMIT+1))
        x = n[:,None]%p
        y = (x[:,None,:]+steps)%p
        # Only the test generator sees the error labels.
        phi = tau*np.sum(y*weights,axis=-1)
        theta = phi-tau*HALF/M
        target = np.exp(1j*tau*x[:,None,:]/p)
        source = np.exp(1j*tau*y/p)
        for k in keys:
            if k == 'bank':
                gain,_ = gates(phi)
                out = np.exp(1j*tau*(y-gain@steps)/p)
            else:
                out = source*response(theta,k)
            rec = results[str(k)]
            err = np.abs(np.angle(out*target.conj())*p/tau)
            rec['wrong_words'] += int(np.any(err>=.5,axis=-1).sum())
            rec['worst_sector_error'] = max(rec['worst_sector_error'],float(err.max()))
            rec['max_complex_error'] = max(rec['max_complex_error'],float(abs(out-target).max()))
            rec['min_magnitude'] = min(rec['min_magnitude'],float(abs(out).min()))
        total += n.size*len(ERRORS)
    assert total == 753549
    for k in ('bank','exact','5'):
        assert results[k]['wrong_words']==0
    assert results['exact']['max_complex_error']<1e-11
    assert results['0']['wrong_words']>0 and results['1']['wrong_words']>0
    assert results['2']['wrong_words']==0 and results['5']['worst_sector_error']<.001
    return dict(cases=total,models=results)


def force(I,depth):
    theta = tau*(weights@I-HALF/M)
    c,dc = response(theta,depth,True)
    local = .5*np.exp(1j*tau*I/p)
    F = local*c
    DF = np.diag(1j*tau*F/p)+np.outer(local*dc,tau*weights)
    return F,DF


def rhs(depth,cartesian):
    # z = q - i momentum. Feedback is the gradient w.r.t. input actions.
    def flow(t,z):
        a,r = z[:7],z[7:]
        F,DF = force(abs(a)**2/2 if cartesian else a.real,depth)
        w = 2-(r.conj()@DF).real
        return 1j*np.r_[w*a if cartesian else w,r-F]
    return flow


def rk(z,flow,sign):
    run = solve_ivp(flow,(0,sign*np.pi),z,method="DOP853",rtol=2e-12,atol=2e-14)
    assert run.success
    return run.y[:,-1]


def continuous(depth,cartesian=False):
    samples = [(int((7919*j+5460)%(LIMIT+1)),j) for j in range(69)]
    samples += [(n,j) for n in (0,LIMIT) for j,e in enumerate(ERRORS)
                if e in [(0,0),(5,13),(6,5)]]
    peak = np.zeros(4)
    flow = rhs(depth,cartesian)
    if cartesian:
        samples = [(5460,0),(8443,7),(0,55),(LIMIT,47)]
    peakphase = 0.
    for n,j in samples:
        y = (n%p+steps[j])%p
        a = np.sqrt(2*y).astype(complex)
        z = np.r_[a if cartesian else y,np.zeros(7,complex)]
        F,DF = force(y,depth)
        phase = tau-((np.pi+2j)*(F.conj()@DF)).real
        peakphase = max(peakphase, float(max(abs(phase-tau))))
        predicted = np.r_[a*np.exp(1j*phase) if cartesian else y+1j*phase,2*F]
        out = rk(z,flow,1)
        back = rk(out,flow,-1)
        diff = abs(np.angle(out[7:]*np.exp(-1j*tau*(n%p)/p))*p/tau)
        assert diff.max()<.5
        peak = np.maximum(peak,[max(abs(out-predicted)),max(abs(back-z)),
                                max(diff),max(abs((out[:7] if cartesian else a*np.exp(1j*out[:7].imag))-a))])
    assert max(peak[:2])<1e-6, (depth,peak)
    return dict(cases=len(samples),max_flow_error=peak[0],max_reverse_error=peak[1],
                worst_sector_error=peak[2],max_input_change=peak[3],max_phase_kick=peakphase)


def fringe():
    # Bias in shared phase only. For every amount, try every label and both
    # endpoints moving outward. A first failing endpoint is a counterexample.
    s = np.arange(HALF, HALF+2050)[:,None,None]*np.array([-1,1])[None,:,None]
    phi = tau*(np.array(OFFSETS)+s+HALF)/M
    expected = np.exp(1j*tau*steps/p)
    data={}
    for k in ['bank','exact',3,4,5]:
        if k == 'bank':
            gain,_ = gates(phi)
            corr = np.exp(-1j*tau*(gain@steps)/p)
        else:
            corr = response(phi-tau*HALF/M,k)
        err = abs(np.angle(corr*expected)*p/tau)
        bad = np.argwhere(err>=.5)
        if len(bad):
            a,d,j,i = map(int,bad[0])
            data[str(k)] = dict(abs_bias=a,sign=2*d-1,label=j,output_prime=P[i])
    assert all(data[str(k)]["abs_bias"]>1540 for k in ["bank","exact",5])
    return data


if __name__ == '__main__':
    print(json.dumps(dict(endpoint=evaluate(),fringe=fringe(),
                          cartesian={str(k):continuous(k,True) for k in ['exact',5]},
                          continuous={str(k):continuous(k) for k in ['exact',5]}),indent=2))
