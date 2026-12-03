"""Optional numerical cross-check, NOT part of interval acceptance (requires mpmath).

Integrates the original energy variable after analytically integrating the angle
using logarithms, independently of the rational tensor Gauss quadrature.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import mpmath as mp
from light_cut import benchmark_model

mp.mp.dps=70

def m(q):
    q=F(q);return mp.mpf(q.numerator)/q.denominator

model=benchmark_model()
m2=m(model.m2);Omega=m(model.cutoff)
M2=[m(p.delta+2*model.m2)for p in model.mediators]
deltas=[m(p.delta)for p in model.mediators]
GG=[mp.matrix([[m(p.gram[0]),m(p.gram[1])],[m(p.gram[1]),m(p.gram[2])]])for p in model.mediators]
cache={}

def integrated_angle(omega):
    if omega in cache:return cache[omega]
    s=2*m2+omega;q=s-4*m2
    H=mp.matrix(2)
    for G,a,d in zip(GG,M2,deltas):H+=G*(1/(a-s)-2/d)
    # Stable log1p and exact threshold limit.
    ii=[2/a if q==0 else 2*mp.log1p(q/a)/q for a in M2]
    jj=[[2/(a*(a+q))if i==j else (ii[i]-ii[j])/(b-a)
         for j,b in enumerate(M2)]for i,a in enumerate(M2)]
    total=2*H*H
    for i,G in enumerate(GG):total+=(H*G+G*H)*ii[i]
    for i,G in enumerate(GG):
        for j,K in enumerate(GG):total+=G*K*jj[i][j]
    cache[omega]=total
    return total

stored=json.loads(Path(__file__).with_name('light_cut_results.json').read_text())
results={};largest=mp.mpf(0)
for r in range(7):
    vals=[]
    for a,b in ((0,0),(0,1),(1,1)):
        def integrand(omega):
            s=2*m2+omega;beta=mp.sqrt(1-4*m2/s)
            return Omega**(2*r+2)*beta/(32*mp.pi**2*omega**(2*r+3))*integrated_angle(omega)[a,b]
        value=mp.quad(integrand,[2*m2,(2*m2+Omega)/2,Omega])
        vals.append(value)
    rows=[]
    for value,(lo,hi) in zip(vals,stored['quadrature']['entry_enclosures'][str(r)]):
        lo,hi=m(F(lo)),m(F(hi));inside=lo<=value<=hi
        if not inside:raise AssertionError('independent numerical value outside rigorous enclosure')
        difference=abs(value-(lo+hi)/2);largest=max(largest,difference)
        rows.append({'value':str(value),'inside_rational_enclosure':inside,'difference_from_midpoint':str(difference)})
    results[str(r)]=rows
out={'status':'all 21 numerical values inside rational enclosures; this cross-check is not a proof',
     'method':'analytic angular logarithms, original omega integration, mpmath 70 decimal digits',
     'max_difference_from_midpoint':str(largest),'results':results}
Path(__file__).with_name('independent_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status']);print('max difference',largest)
