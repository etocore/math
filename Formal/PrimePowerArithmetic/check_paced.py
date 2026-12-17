"""Exact rational checks and archived regression tests, with no SciPy dependency."""
from fractions import Fraction as F
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT/name).read_text())


def check():
    # Cosine coefficients before division by sqrt(2). Each cosine has
    # squared norm 1/2. Sweep a rational parametrization of the unit circle.
    def inner(x,y):
        return sum(a*b for a,b in zip(x,y))/4
    for i in range(-60,61):
        t = F(i,13)
        c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
        f = [c,-c,s,-s]
        df = [-s,s,c,-c]
        assert sum(f)==sum(df)==0
        assert inner(f,f)==F(1,2) and inner(f,df)==0
        for speed in (F(1),F(101,100),F(99,100)):
            eta,g_over_pi = speed/3,6/speed
            assert 1-2*eta>0 and g_over_pi*eta*inner(f,f)==1
            for l0 in (0,-1,11):
                for a in (2,17):
                    # Integral of the recoil divided by the action sensitivity.
                    assert 2*eta*a*inner(f,df)==0
                    h = 1+eta*c
                    l = h*(l0-a*c)
                    assert l/h+a*c==l0
                    assert h*(a-eta*l/h**2)==a-eta*l0+2*eta*a*c
    # In the action-angle gate, x'/pi and y have only harmonics 12 and 24.
    dx = {12:12,24:-12}
    y = {12:F(1,12),24:F(-1,12)}
    assert sum(dx.values())==sum(y.values())==0
    assert sum(dx[n]*y[n] for n in y)/2==1
    assert not set(y).intersection(range(12))
    path_cost = sum(i*i for i in range(8,17))
    assert path_cost==1356
    for ppm,scale in ((11,1),(23,2)):
        assert 3234846615*path_cost*F(22*ppm,7*scale*10**6)**2/4 < 1540

    paced = read('paced_results.json')
    assert paced['cases']==21 and max(paced['maxima'].values())<1e-8
    for key in ('two','sixty_four'):
        assert max(paced[key][k] for k in ('data','bath','pilot','elapsed_error','momentum'))<1e-7
    assert paced['controls']['flat_clock']['identity']<1e-8
    assert paced['controls']['gain_high']['data']>.01
    assert paced['controls']['spring']['momentum']>.001
    axis = read('axis_results.json')
    assert max(axis['maxima'].values())<1e-8 and axis['controls']['direct']['carrier']<1e-8
    chart = read('clock_ode.json')
    assert max(chart['trials']['mixed'][k] for k in ('swap','clock','bath','pilot'))<1e-8
    assert chart['outside_chart']['swap']>.1
    chain = read('clock_results.json')
    for name in ('matched','bias','ramp','mixed','paced'):
        assert chain[name]['cases']==18021
        assert max(chain[name]['forward'].values())<1e-8
        assert max(chain[name]['undo'].values())<1e-8
    assert chain['resonant_sin']['undo']['max_clock_momentum']>1
    assert chain['resonant_cos']['forward']['wrong_words']==4434
    gain = read('clock_gain.json')
    counts = {(r['mode'],r['ppm']):r['wrong'] for r in gain['rows']}
    assert counts['paced',100]==892 and counts['direct',100]==0
    assert counts['paced',10000]==chain['paced_gain']['forward']['wrong_words']==17989
    print('Paced clock identities, gain margins and archived results passed')


if __name__=='__main__':
    check()
