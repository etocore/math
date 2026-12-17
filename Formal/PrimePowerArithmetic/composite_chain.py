"""Compare direct and composite exchanges in the original 68-operation schedule."""
import json
from pathlib import Path
from math import acos, cos, pi, sin, sqrt
import numpy as np
from check_chain import faults
from chain_flow import Flow, switch
from environment_chain import writes
from tracking_flow import peak

X = np.array([[0.,1.],[1.,0.]])
Y = np.array([[0.,-1j],[1j,0.]])
Z = np.diag([1.,-1.])
PHI = acos(-.25)
WIDTH = (.5,1.,2.,1.,.5)
PHASE = (0.,PHI,3*PHI,PHI,0.)


def matrix(mode,errors,back=False,axis_error=0.,common_error=0.):
    # Left-moving pulses reverse order and sign at fixed physical wire labels.
    # The same pulse-indexed fractional errors travel with that reversal.
    if mode=='direct':
        pulses = [(1.,0.,float(np.dot(WIDTH,errors))/5)]
    else:
        pulses = list(zip(WIDTH,PHASE,errors))
    total = np.eye(2,dtype=complex)
    for width,phase,e in (reversed(pulses) if back else pulses):
        theta = (-1 if back else 1)*width*pi*(1+e)/2
        phi = phase+(axis_error if phase else 0.)
        axis = cos(phi)*X + sin(phi)*(Y if mode=='xy' else Z)
        total = (cos(theta)*np.eye(2)-1j*sin(theta)*axis)@total
    # Positive common rotations, 3pi/2 or pi/2. For a control where the
    # common rotation also has a gain error, its endpoint need not invert.
    angle = (pi/2 if back else 3*pi/2)*(1+common_error)
    return np.exp(-1j*angle)*total


def formula(e,mode):
    a = pi*(1+e)/2
    s,c = sin(a),cos(a)
    w = c**3*(5+3*c*c)/8
    x = s*(1+c*c/2+3*c**4/8)
    y = sqrt(15)*c**3*s/8
    return 1j*w*np.eye(2)+x*X+y*(Y if mode=='xy' else Z)


def nearest(flow,i,carrier):
    # On each row, at most one center of spacing 1/p can have nonzero
    # weight. Evaluate that candidate using the original center array.
    p,M = flow.c.p[i],flow.c.M
    m,centers,weights = flow.banks[i]
    v = carrier[None,:]-5460/M
    assert np.all(2*7507.5*m*p<M)
    k = np.rint(p*m*v).astype(int)
    digit = (k*(M//(p*m)))%p
    diff = m*v-centers[np.arange(len(m))[:,None],digit-1]
    g,_ = switch(diff,7000*m/M,7507.5*m/M)
    remain = np.ones((p,len(carrier)))
    cols = np.arange(len(carrier))
    for j in range(len(m)):
        remain[digit[j],cols] *= 1-g[j]
    return (1-remain[1:]).T@weights


class Test:
    def __init__(self,witness=None):
        self.f = Flow(2)
        c = self.f.c
        self.p = np.array(c.p)
        errors = np.array(list(faults(c.p,2)))
        self.changes = np.tile(errors,(3,1))
        self.words = np.repeat([0,5460,10920],len(errors))
        if witness:
            self.words = np.array([witness['message']])
            self.changes = (np.array([witness['received']])-self.words[:,None])%self.p
        self.received = (self.words[:,None]+self.changes)%self.p
        self.loads = np.column_stack([w[self.received[:,i]] for i,(_,w) in enumerate(self.f.loads)])

    def test(self,mode,bias=0.,pattern=None,link_factor=None,policy='adjoint',
             shift=0.,axis_error=0.,common_error=0.,cross=False):
        c = self.f.c
        pattern = np.zeros(5) if pattern is None else np.array(pattern)
        scale = np.ones(8) if link_factor is None else np.array(link_factor)
        matrices = {}
        for j in range(8):
            for back in (False,True):
                e = bias*scale[j]+pattern+(shift if back else 0.)
                matrices[j,back] = matrix(mode,e,back and policy=='adjoint',axis_error,common_error)
        row = dict(mode=mode,bias=bias,policy=policy,shift=shift,axis_error=axis_error,
                   common_error=common_error,pattern=pattern.tolist(),link_factor=scale.tolist())
        basis = np.eye(9)
        bus = np.zeros((9,9),dtype=complex)
        data = self.received/self.p
        tag = np.zeros_like(data)
        for inverse in (False,True):
            direction = -1 if inverse else 1
            grid = 0.
            marked = np.empty_like(bus)
            for op,i,k in reversed(c.gates) if inverse else c.gates:
                if op=='swap':
                    left = min(i,i+k)
                    bus[left:left+2] = matrices[left,k*direction<0]@bus[left:left+2]
                elif op=='load':
                    # Repair is undone before each corresponding inverse load.
                    assert peak((data[:,i]-self.received[:,i]/self.p[i]+.5)%1-.5)<1e-10
                    bus[i] += direction*k*basis[i]
                elif op=='mark':
                    marked[i] = bus[i]
                    coord = self.loads@bus[i].real
                    grid = max(grid,c.M*peak(self.loads@(bus[i].real-1)))
                    record = nearest(self.f,i,coord)
                    if cross and not inverse:
                        assert peak(record-writes(self.f,i,coord))<1e-10
                    tag[:,i] += direction*record
                else:
                    data[:,i] -= direction*tag[:,i]
            goal = self.received/self.p if inverse else (self.words[:,None]%self.p)/self.p
            errors = np.max(abs(((data-goal+.5)%1-.5)*self.p),axis=1)
            row['undo' if inverse else 'forward'] = dict(
                wrong=int(np.sum(errors>=.5)),max_sector=peak(errors),grid=grid,
                max_bus=peak(self.loads@bus.T),
                max_record=peak(tag*self.p-(0 if inverse else self.changes)),
                all_word_grid_bound=c.M/2*float(np.max(np.sum(abs(marked.real-1),axis=1))))
            # For fixed adjoints the mark map factors as a path product.
            if not inverse and shift==0 and common_error==0 and policy=='adjoint':
                assert peak(bus)<1e-11
                target = np.eye(9,dtype=complex)
                for i in range(9):
                    for j in range(i):
                        target[i,j] = target[i-1,j]*matrices[i-1,False][1,0]
                        target[j,i] = target[i,j].conjugate()
                assert peak(marked-target)<1e-11
            if len(self.words)==1 and not inverse:
                row['expected_shifts'] = self.changes[0].tolist()
                row['recorded_shifts'] = (tag*self.p)[0].tolist()
                row['position_shift'] = (c.M*(self.loads@(marked.real-1).T))[0].tolist()
        return row


def run():
    probe = Test()
    formula_errors = []
    for e in np.linspace(-.8,.8,41):
        for mode in ('xy','xz'):
            u = matrix(mode,[e]*5)
            formula_errors.append(peak(u-formula(e,mode)))
            assert peak(matrix(mode,[e]*5,True)@u-np.eye(2))<1e-12
    assert max(formula_errors)<1e-12
    rows = [probe.test(mode,e,cross=(mode=='xz' and e==.06))
            for mode in ('direct','xy','xz')
            for e in (0.,.0001,.0002,.0005,.001,.005,.01,.02,.03,.04,.042,.0448,.045,.047,.05,.055,.06,.07,.08,.1)]
    scenarios = {}
    for mode in ('direct','xy','xz'):
        def case(name,bias=.01,**args):
            scenarios[mode+'_'+name] = probe.test(mode,bias,**args)
        case('repeat',policy='repeat')
        case('alternating',.042,link_factor=[-1,1]*4)
        case('ramp',0.,pattern=[-.02,-.012,0,.012,.02])
        case('mixed',pattern=[-.02,-.012,0,.012,.02])
        case('common_phase',common_error=.0001)
        case('return_shift',shift=.0001)
        if mode!='direct':
            case('axis',axis_error=.001)
            case('center',pattern=[0,0,.001,0,0])
            case('unequal',pattern=[1e-5,-1e-5,1e-5,-1e-5,1e-5])
    assert scenarios['xz_alternating']['forward']['wrong']==0
    assert scenarios['xz_repeat']['forward']['max_bus']>1e-8
    assert all(r['undo']['max_bus']<1e-10 for r in rows)
    assert max(r['undo']['max_record'] for r in rows)<1e-5
    # Guard the certified interval separately from the steep transitions.
    assert all(max(r['undo']['max_record'],r['forward']['max_record'])<1e-10
               for r in rows if r['mode']=='xz' and r['bias']<=.0448)
    worst = json.loads(Path(__file__).with_name('composite_bound.json').read_text())
    single = Test(worst)
    witness = [single.test('xz',v,cross=True) for v in (.0448,.045,.046,.047,.05)]
    assert witness[0]['forward']['max_record']<1e-10
    assert witness[3]['forward']['wrong']==1
    assert next(r for r in rows if r['mode']=='xz' and r['bias']==.047)['forward']['wrong']==0
    for row in rows:
        for arg in ('pattern','link_factor','policy','axis_error','common_error','shift'):
            del row[arg]
    return dict(cases=len(probe.words),formula_error=max(formula_errors),
                uniform=rows,controls=scenarios,witness=witness)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
