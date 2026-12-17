"""Eliminate the snapshot by using two phase charts and opposite shears."""
import json
import numpy as np
from calibration_flow import B, T, A, rot, dot, shift, peak, sense, erase


def phase(z, sign, axis):
    # H = sign * Pi * angle(X) / T. Use the positive or negative Q-axis.
    x = z[B]
    rho = dot(x,x)
    if np.any(rho < 1e-16):
        raise ValueError('zero phase vector')
    angle = np.arctan2(-axis*x[1],axis*x[0])
    if np.any(np.abs(angle)>=np.pi-1e-10):
        raise ValueError('phase branch boundary')
    scale = 1-2*sign*z[7]/(T*rho)
    if np.any(scale<=0):
        raise ValueError('phase crosses origin')
    z[6] += sign*angle/T
    z[B] *= np.sqrt(scale)


def acquire(z,w):
    shift(z,0,1)
    phase(z,-1,1)
    z[B] = rot(z[B],w*T)
    phase(z,1,1)
    shift(z,1,-2)
    z[B] = rot(z[B],w*T)
    shift(z,2,1)
    z[7] -= T*A*A


def release(z,w):
    shift(z,-2,1)
    z[B] = rot(z[B],w*T)
    shift(z,-1,-2)
    z[7] -= T*A*A
    phase(z,1,-1)
    z[B] = rot(z[B],w*T)
    phase(z,-1,-1)
    shift(z,0,1)


def repeat(compact,number=4096,cycles=1024,seed=9820):
    get,clear = (acquire,release) if compact else (sense,erase)
    rng = np.random.default_rng(seed)
    z = np.zeros((14,number))
    theta = rng.uniform(0,2*np.pi,number)
    z[B] = np.array([np.cos(theta),np.sin(theta)])
    baseline = z[B].copy()
    stats = dict(compact=compact,states=number,seed=seed,samples=[])
    worst = np.zeros(3)
    for i in range(1,cycles+1):
        w = rng.uniform(2,8,number)
        try:
            get(z,w)
            error = peak(z[6]-w)
            clear(z,w)
        except ValueError as failure:
            stats.update(failed=i,reason=str(failure))
            break
        baseline = rot(baseline,4*T*w)
        worst = np.maximum(worst,[error,peak(z[6:12]),peak(z[B]-baseline)])
        if i in (1,8,16,32,48,60,64,128,256,512,1024):
            stats['samples'].append(dict(cycle=i,estimate=worst[0],work=worst[1],mode=worst[2]))
    stats['completed']=i if 'failed' not in stats else i-1
    return stats


if __name__=='__main__':
    rows=[repeat(False),repeat(True)]
    print(json.dumps(rows,indent=2))
    assert rows[1]['completed']==1024 and rows[1]['samples'][-1]['work']<1e-7
