"""Complex-phasor checks and paired synthetic local jitter. NumPy only."""
import json
from itertools import combinations, product
from math import prod, tau
import numpy as np
from check_scaling import Rings, lift


def direct(c,local):
    # Complex product and argument of product harmonics. Return -1 for no match.
    z = np.prod(local**np.array(c.taps[0]),axis=1)*np.exp(-1j*np.pi*c.B/c.M)
    h = np.array([prod(s) for s in combinations(c.p,c.t)],dtype=np.int64)
    phase = np.angle(z)/tau
    ok = np.abs(np.angle(z[:,None]**h)) < np.pi*h*c.K/c.M
    chosen = h[ok.argmax(axis=1)]
    winding = np.rint(chosen*phase).astype(np.int64)
    shift = (winding*(c.M//chosen))%c.M
    corrected = local*np.exp(-1j*tau*(shift[:,None]%c.p)/c.p)
    digits = np.rint(np.angle(corrected)*c.p/tau).astype(np.int64)%c.p
    return np.where(ok.any(axis=1)[:,None],digits,-1)


def mixed(c,local,phase_bias=0):
    # Local phase readings are combined with reduced signed exponents.
    # Matrix evaluation is equivalent to multiplying integer powers of phasors.
    angles = np.angle(local) @ np.asarray(c.taps).T
    taps = np.exp(1j*(angles+tau*phase_bias))
    bins = np.rint(8*np.angle(taps)/tau).astype(np.int64)%8
    return [lift(row,c.M) for row in bins.tolist()]


def all_offsets():
    c = Rings(9,2,10920)
    offsets = [(0,)*9]
    for k in (1,2):
        for indices in combinations(range(9),k):
            for err in product(*(range(1,c.p[i]) for i in indices)):
                row = [0]*9
                for i,d in zip(indices,err):
                    row[i]=d
                offsets.append(row)
    assert len(offsets)==c.V
    for n in [0,5460,10920]:
        local = np.exp(1j*tau*((np.array(offsets)+n)%c.p)/c.p)
        assert np.all(direct(c,local)==np.array(c.word(n)))
    return 3*c.V


def trial(n,t,B,seed):
    c = Rings(n,t,B)
    rng = np.random.default_rng(seed)
    m = 1000
    values = rng.integers(0,c.B+1,size=m)
    y = values[:,None]%np.asarray(c.p)
    for row in y:
        for j in rng.choice(n,t,replace=False):
            row[j] = (row[j]+rng.integers(1,c.p[j]))%c.p[j]
    truth = [int(v) for v in values]
    packed = [c.crt(row) for row in y.tolist()]
    def correct(raw):
        return sum(c.prefixes(z)[0]==x for z,x in zip(raw,truth))
    result = dict(n=n,t=t,frames=m,gaussian=[])
    # Simultaneous signed input errors at the design limit and 1/32 turn per tap.
    endpoints = rng.choice([-1,1],size=y.shape)/c.D
    bias = rng.choice([-1,1],size=(m,c.L))/32
    assert mixed(c,np.exp(1j*tau*(y/c.p+endpoints)),bias)==packed
    base = rng.normal(size=y.shape)
    for sigma in (0.,1e-7,1e-5,1e-4,1e-3,.01):
        local = np.exp(1j*tau*(y/c.p+sigma*base))
        taps = mixed(c,local)
        nearest = np.rint(np.angle(local)*c.p/tau).astype(int)%c.p
        row = dict(sigma_turns=sigma,mixed_correct=correct(taps),
                   local_correct=correct([c.crt(v) for v in nearest.tolist()]))
        if n==9:
            digits = direct(c,local)
            row["direct_correct"] = int(np.sum(np.all(digits==values[:,None]%c.p,axis=1)))
        result['gaussian'].append(row)
    return result


if __name__ == '__main__':
    print(json.dumps(dict(phasor_checks=all_offsets(),trials=[
        trial(n,t,10920,914+n) for n,t in [(9,2),(15,5),(31,13),(63,29)]]),indent=2))
