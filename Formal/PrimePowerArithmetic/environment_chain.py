"""Scheduled nine-ring test. All bath clocks advance on both paths."""
import json
import numpy as np
from environment_flow import W, G, R, cartesian, coefficients, rotate, peak
from chain_flow import Flow, switch
from check_chain import faults


def exchange(q0,q1,p0,p1,Q,P,w,co):
    """One positive unit of evolution. Sum mode makes a full turn."""
    q,p = (q0+q1)/2,(p0+p1)/2
    d,b = (q0-q1)/2,(p0-p1)/2
    J = R*d*d+b*b/R
    F = J/(1+J)
    dx,dp,l,m,h = co
    phase = (l*Q+m*P+h*F)/(1+J)**2
    # Rotate by 3 pi plus phase in the scaled difference coordinates.
    u,v = rotate(d,b/R,phase)
    x,y = rotate(Q,P,w)
    return q-u,q+u,p-R*v,p+R*v,x+dx*F,y+dp*F


def crosscheck():
    seed = np.array([.73,-.1,.15,.61,.3,-.6,0.,0.])
    errors = []
    for w in (W,W*1.001,W*.98):
        trace,_ = cartesian(seed,[(W,w,G)],periods=1)
        end = exchange(*seed[:6],w,coefficients(W,w))
        errors.append(peak(trace[-1,:6]-end))
    assert max(errors)<1e-10
    return errors


def writes(flow,i,carrier):
    m,centers,d = flow.banks[i]
    ans = np.empty_like(carrier)
    for j in range(0,len(carrier),1024):
        s = slice(j,j+1024)
        v = carrier[s,None,None]-5460/flow.c.M
        g,_ = switch(m*v-centers,7000*m/flow.c.M,7507.5*m/flow.c.M)
        ans[s] = (1-np.prod(1-g,axis=1))@d
    return ans


def experiment(epsilon):
    f = Flow(2)
    p = np.array(f.c.p)
    offsets = np.array(list(faults(p,2)))
    x = np.repeat([0,5460,10920],len(offsets))
    changes = np.tile(offsets,(3,1))
    y = ((x[:,None]+changes)%p)/p
    data = y.copy()
    tag,q,r = [np.zeros_like(y) for _ in range(3)]
    w = W*(1+epsilon)
    co = coefficients(W,w)
    # One oscillator per neighboring link, known frequency, unknown phase
    # to the gates. Use eight fixed phases across the sample.
    phases = np.arange(8)*.731+.19
    init = np.ones((len(y),1))
    Q,P = init*np.cos(phases),init*np.sin(phases)
    now = 0
    row = dict(detuning=epsilon,cases=len(x))
    for inverse in (False,True):
        sign = -1 if inverse else 1
        for op,i,v in reversed(f.c.gates) if inverse else f.c.gates:
            # Unit slot for every operation, including idle motion.
            qfree,pfree = rotate(Q,P,w)
            if op=='swap':
                j = i+v
                a = min(i,j)
                # Both forward and logical inverse use the SAME positive gate.
                end = exchange(q[:,i],q[:,j],r[:,i],r[:,j],Q[:,a],P[:,a],w,co)
                q[:,i],q[:,j],r[:,i],r[:,j],qfree[:,a],pfree[:,a] = end
            elif op=='load':
                centers,weights = f.loads[i]
                g,dg = switch(data[:,i,None]-centers,.25/p[i],.5/p[i])
                assert not np.any(dg)
                q[:,i] += sign*v*(g@weights)
            elif op=='mark':
                tag[:,i] += sign*writes(f,i,q[:,i])
            else:
                data[:,i] -= sign*tag[:,i]
            Q,P = qfree,pfree
            now += 1
        dq,dp = rotate(np.cos(phases),np.sin(phases),now*w)
        goal = y if inverse else (x[:,None]%p)/p
        err = abs(((data-goal+.5)%1-.5)*p)
        record = tag*p if inverse else tag*p-changes
        row['undo' if inverse else 'forward'] = dict(
            wrong_words=int(np.sum(np.max(err,axis=1)>=.5)),
            max_sector=peak(err),max_record=peak(record),
            max_bus=max(peak(q),peak(r)),max_bath=max(peak(Q-dq),peak(P-dp)))
    if not epsilon:
        for key in ('forward','undo'):
            assert max(row[key].values())<1e-8
    return row


if __name__=='__main__':
    print(json.dumps(dict(crosscheck=crosscheck(),rows=[experiment(e) for e in
                         (0.,1e-5,1e-4,1e-3,-1e-3,.01)]),indent=2))
