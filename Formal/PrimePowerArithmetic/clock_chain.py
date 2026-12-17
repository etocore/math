"""Nine-ring schedule using the in-chart action-angle solution or a paced swap."""
import json
from math import pi, tau
import numpy as np
from chain_flow import Flow, switch
from check_chain import faults
from clock_flow import CASES, CUT, DURATION, K, moments
from environment_chain import writes
from tracking_flow import peak, rotate


def partial_bound(case):
    # Uniform bound on |integral_0^t delta| within one slot.
    # |t^2-t| <= 1/4 and the harmonic primitive is a sine difference.
    bias,ramp,size,n,_ = case
    harmonic = min(1.,2/(tau*abs(n))) if n else 1.
    return DURATION*(abs(bias)+abs(ramp)/4+abs(size)*harmonic)


def experiment(name,area_gain=1.):
    paced = name=='paced'
    if not paced and area_gain!=1.:
        raise ValueError('area gain applies only to the paced gate')
    flow = Flow(2)
    primes = np.array(flow.c.p)
    offsets = np.array(list(faults(primes,2)))
    x = np.repeat([0,5460,10920],len(offsets))
    changes = np.tile(offsets,(3,1))
    y = ((x[:,None]+changes)%primes)/primes
    data = y.copy()
    tag,q,p = [np.zeros_like(y) for _ in range(3)]
    clock = np.zeros((len(x),len(primes)-1))
    row = dict(model=name,cases=len(x),slots_per_pass=len(flow.c.gates))
    if paced:
        # The action-preserving endpoint factors out both free rotations.
        # Vary the area even on the second positive traversal.
        row['area_gain'] = area_gain
    else:
        delta,angle_work,clock_work = moments(CASES[name])
        partial = partial_bound(CASES[name])
        phase = np.linspace(-.2,.2,len(primes)-1)
        row['moments'] = [delta,angle_work,clock_work]
        row['partial_drift_bound'] = partial
        chart_bound = max_amp = 0.
    for inverse in (False,True):
        sign = -1 if inverse else 1
        for op,i,k in reversed(flow.c.gates) if inverse else flow.c.gates:
            if not paced:
                chart_bound = max(chart_bound,peak(phase)+partial)
            if op=='swap':
                j = i+k
                link = min(i,j)
                a,b = (q[:,i]+q[:,j])/2,(p[:,i]+p[:,j])/2
                d,h = (q[:,i]-q[:,j])/2,(p[:,i]-p[:,j])/2
                if paced:
                    theta = area_gain*pi
                else:
                    amp = np.sqrt(1+d*d+h*h)
                    # |x| <= 3/4, |y| <= 2/K during the entire gate.
                    max_amp = max(max_amp,peak(amp))
                    chart_bound = max(chart_bound,abs(float(phase[link]))+partial+.75*peak(amp))
                    assert chart_bound < CUT and max_amp*2/K < .5
                    theta = pi + angle_work/(2*amp)
                    clock[:,link] -= amp*clock_work
                u,v = rotate(d,h,theta)
                q[:,i],q[:,j],p[:,i],p[:,j] = a+u,a-u,b+v,b-v
            elif op=='load':
                centers,weights = flow.loads[i]
                g,dg = switch(data[:,i,None]-centers,.25/primes[i],.5/primes[i])
                assert not np.any(dg)
                q[:,i] += sign*k*(g@weights)
            elif op=='mark':
                tag[:,i] += sign*writes(flow,i,q[:,i])
            else:
                data[:,i] -= sign*tag[:,i]
            if not paced:
                # The very same waveform recurs in every slot on every link.
                # Both actions return and both angles advance as in free motion.
                phase += delta
        target = y if inverse else (x[:,None]%primes)/primes
        err = abs(((data-target+.5)%1-.5)*primes)
        record = tag*primes if inverse else tag*primes-changes
        row['undo' if inverse else 'forward'] = dict(
            wrong_words=int(np.sum(np.max(err,axis=1)>=.5)),
            max_sector=peak(err),max_record=peak(record),
            max_bus=max(peak(q),peak(p)),max_clock_momentum=peak(clock))
    if not paced:
        assert chart_bound < CUT
        row['bounds'] = dict(abs_angle_upper=chart_bound,
                             bath_action_lower=.5-2*max_amp/K,
                             pilot_action_lower=12.5-2*max_amp/K,
                             final_max_abs_free_angle=peak(phase))
    if name in ('matched','bias','ramp','mixed','paced') and area_gain==1.:
        assert max(row['forward'].values())<1e-8 and max(row['undo'].values())<1e-8
    return row


def run():
    rows = {key:experiment(key) for key in CASES}
    rows['paced'] = experiment('paced')
    rows['paced_gain'] = experiment('paced',1.01)
    assert rows['resonant_sin']['forward']['wrong_words']==0
    assert rows['resonant_sin']['undo']['max_clock_momentum']>.1
    assert rows['resonant_cos']['forward']['wrong_words']>0
    assert rows['paced_gain']['forward']['wrong_words']>0
    return rows


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
