"""Exact coefficient and witness checks, followed by archived regressions."""
from fractions import Fraction as F
from pathlib import Path
import json
import shutil
import subprocess
import tempfile
from check_chain import Chain, faults

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT/('composite_'+name+'.json')).read_text())


def mul(left,right):
    # Store quaternion components as a, b, sqrt(15)c, sqrt(15)d.
    a,b,c,d = left
    e,f,g,h = right
    return (a*e-b*f-15*(c*g+d*h),a*f+b*e+15*(c*h-d*g),
            a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)


def pulse_checks():
    for i in range(-20,21):
        t = F(i,13)
        a,b = (1-t*t)/(1+t*t),2*t/(1+t*t)
        c,s = a*a-b*b,2*a*b
        half = (a,b,0,0)
        side = (c,-s/4,s/4,0)
        mid = (c*c-s*s,11*2*c*s/16,-3*2*c*s/16,0)
        q = (1,0,0,0)
        for pulse in (half,side,mid,side,half):
            q = mul(pulse,q)
        assert q==(c**3*(5+3*c*c)/8,s*(1+c*c/2+3*c**4/8),c**3*s/8,0)
        assert 1-q[1]**2==c**6*(40+15*c*c+9*c**4)/64


def squared(z):
    return (1-z)*(1+z/2+3*z*z/8)**2


def bound_checks():
    loss = F(382,10**10)
    z = (F(11,7)*F(448,10000))**2
    assert squared(z)>(1-loss)**2
    assert (F(11,7)*F(175,10**6))**2/2 < loss
    worst = read('bound')
    interval = read('interval')
    assert worst['cases']==interval['cases']==10921*6007
    assert worst['mass']*loss<worst['slack']
    assert F(interval['loss_numerator'],interval['loss_denominator'])==loss
    assert interval['minimum_remaining_units']>0
    c = Chain(2)
    # Independently verify the 15015 exclusion distance to every wrong digit.
    for changes in faults(c.p,2):
        offset = sum(c.contribution(i,r) for i,r in enumerate(changes))
        for i,bank in enumerate(c.banks):
            exact = False
            for m,centers in bank:
                for digit,center in enumerate(centers,1):
                    dist = abs((m*offset-center+c.M//2)%c.M-c.M//2)
                    if digit!=changes[i]:
                        assert dist>=m*15015
                    elif dist==0:
                        exact = True
            assert not changes[i] or exact
    # Uniform +4.7%, ring 0 of the exact extremal input. All suffixes
    # are positive. Bound the true displacement by an interval.
    assert (worst['site'],worst['message'],worst['sign'])==(0,90,-1)
    loads = [c.contribution(i,r) for i,r in enumerate(worst['received'])]
    shifts = [(r-90)%p for r,p in zip(worst['received'],c.p)]
    assert shifts==[1,0,0,0,0,0,0,14,0]
    assert min(loads[1:])>=0 and sum(i*v for i,v in enumerate(loads))==worst['mass']
    lo,hi = F(504,10**10),F(510,10**10)
    theta_lo,theta_hi = F(31415,10000)*47/2000,F(11,7)*47/1000
    assert squared((theta_lo-theta_hi**3/6)**2)<(1-lo)**2
    assert squared(theta_hi**2)>(1-hi)**2
    assert 5370+worst['mass']*lo*(1-hi)**7 > F(15015,2)
    assert 5370+worst['mass']*hi < 7600
    for m,centers in c.banks[0]:
        for center in centers:
            d = abs((m*(sum(loads)-90)-center+c.M//2)%c.M-c.M//2)
            assert d==0 or d>m*16000
    # Independent extra pulse errors of 10 ppm on top of 1% common gain.
    assert squared((F(11,700))**2)>(1-F(31,10**7)**2/2)**2
    d = F(55,7*100000)
    assert c.M*(9*(F(31,10**7)+d)**2+42*d*d)<1540
    if shutil.which('g++'):
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp)/'bounds'
            subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'composite_bound.cpp'),
                            '-o',str(binary)],check=True)
            assert json.loads(subprocess.check_output([str(binary)]))==worst
        print('Recomputed the full composite grid bound')


def check():
    pulse_checks()
    bound_checks()
    ode = read('ode')
    assert max(r['product_error'] for r in ode.values())<1e-8
    assert ode['xz_adjoint_1pct']['data']<1e-8
    assert ode['ripple_1pct']['data']<1e-8<ode['ripple_1pct']['momentum']
    results = read('results')
    assert results['cases']==18021 and results['formula_error']<1e-12
    for r in results['uniform']:
        if r['mode']=='xz' and r['bias']<=.0448:
            for stage in ('forward','undo'):
                assert all(r[stage][k]<1e-9 for k in ('wrong','max_bus','max_record'))
    counts = {(r['mode'],r['bias']):r['forward']['wrong'] for r in results['uniform']}
    assert counts['direct',.01]==17902 and counts['xz',.047]==0
    assert results['witness'][3]['forward']['wrong']==1
    budget = read('budget')
    assert len(budget)==9 and max(r['product_error'] for r in budget)<1e-9
    print('Composite identities, independent error margin and counterexample passed')


if __name__=='__main__':
    check()
