"""Independent normal-mode sweep on the zero-momentum input slice."""
from math import tau,cos,sin,sqrt
import json
import numpy as np
from chain_flow import Flow,switch
from check_chain import faults
from check_echo import program

flow=Flow(2)
n=flow.n
p=np.array(flow.c.p)
offsets=np.array(list(faults(p,2)))
messages=np.repeat([0,5460,10920],len(offsets))
changes=np.tile(offsets,(3,1))
values=(messages[:,None]+changes)%p
loads=np.column_stack([weights[values[:,i]] for i,(_,weights) in enumerate(flow.loads)])
edge=np.flatnonzero((messages==0)&(changes[:,7]==22)&(changes[:,8]==28)).item()


def pair(q,r,i,j,turns,detune):
    w=sqrt(2.25+1.25*detune)
    a,b=(q[i]+q[j])/2,(r[i]+r[j])/2
    u,h=(q[i]-q[j])/2,(r[i]-r[j])/2
    c,s=cos(tau*w*turns),sin(tau*w*turns)
    u,h=c*u+s*h/w,c*h-s*u*w
    q[i],q[j],r[i],r[j]=a+u,a-u,b+h,b-h


def matrices(order,detune,drift,model):
    # One column per site contribution. Work registers evolve linearly
    # because every record momentum is zero and all loads are on plateaus.
    q=np.zeros((4*n,n))
    r=np.zeros_like(q)
    eye=np.eye(n)
    marked=np.zeros_like(eye)
    if order<=0:
        count=0
        for op,i,v in flow.c.gates:
            if op=='load':
                q[i]+=v*eye[i]
            elif op=='swap':
                # Only the final two passes are inverted in the cleanup control.
                k=-1 if order==0 and count>=2*(n-1) else 1
                pair(q,r,i,i+v,k,detune[min(i,i+v)])
                count+=1
            elif op=='mark':
                marked[i]=q[i]
    else:
        gates=program(n,order)
        for step,(op,a,i,j,k) in enumerate(gates):
            if op=='load':
                q[n+a]+=k*eye[a]
                q[2*n+a]+=k*eye[a]
            elif op=='mark':
                marked[a]=q[n+a]+q[2*n+a]-eye[a]
            elif op=='add':
                q[j]+=k*q[i]
                r[i]-=k*r[j]
            elif op=='pair':
                eps=detune[min(i,j)-3*n]
                if model=='duration':
                    eps+=drift if abs(k)==2 else 0.
                elif model=='ramp':
                    eps+=drift*(step/(len(gates)-1)-.5)
                elif model=='reverse':
                    eps+=drift if k<0 else 0.
                else:
                    assert model=='unit'
                    # Only the duration-dependent bias disappears if all
                    # exchange segments are split into single periods.
                    for _ in range(abs(k)):
                        pair(q,r,i,j,1 if k>0 else -1,eps)
                    continue
                pair(q,r,i,j,k,eps)
    return marked,np.vstack((q,r))


def evaluate(order,eps,drift=0.,model='duration'):
    e=np.broadcast_to(eps,n-1)
    A,work=matrices(order,e,drift,model)
    bus=loads@A.T
    delta=loads@(A-1).T
    margin=np.max(abs(delta),axis=1)*flow.c.M
    error=np.zeros_like(margin)
    # Evaluate the same nonlinear write function at the transported positions.
    for i,(m,centers,d) in enumerate(flow.banks):
        use=np.arange(len(delta))
        for idx in range(0,len(use),1024):
            sel=use[idx:idx+1024]
            v=bus[sel,i,None,None]-5460/flow.c.M
            g,_=switch(m*v-centers,7000*m/flow.c.M,7507.5*m/flow.c.M)
            digits=(1-np.prod(1-g,axis=1))@d*p[i]
            err=abs((digits-changes[sel,i]+p[i]/2)%p[i]-p[i]/2)
            error[sel]=np.maximum(error[sel],err)
    return dict(order=order,detune=e.tolist(),model=model,drift=drift,
                cases=len(values),wrong=int(sum(error>=.5)),
                stress_error=float(error[edge]),max_grid_shift=float(max(margin)),
                max_work=float(abs(loads@work.T).max()),
                all_word_grid_bound=float(abs(A-1).sum(axis=1).max()*.5*flow.c.M))


def run():
    rows=[]
    for eps in (.001,.025):
        for order in (-1,0,1,2,3):
            rows.append(evaluate(order,eps))
        a,b=rows[-5:-3]
        assert a['wrong']==b['wrong'] and a['stress_error']==b['stress_error']
        assert b['max_work']<1e-12 and a['max_work']>1e-5
        assert rows[-1]['wrong']==0 and rows[-1]['max_work']<1e-12
    assert abs(rows[0]['stress_error']-3.5065428231574813)<1e-5
    for eps in (-.025,[.025,-.025]*4,.04,.05):
        rows.append(evaluate(3,eps))
    for drift in (1e-6,1e-5,1e-4,1e-3):
        rows.append(evaluate(3,.025,drift))
    rows.append(evaluate(3,.025,1e-6,'unit'))
    for model in ('reverse','ramp'):
        for drift in (1e-6,1e-5,1e-4):
            rows.append(evaluate(3,.025,drift,model))
    return rows


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
