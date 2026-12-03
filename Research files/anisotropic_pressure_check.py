"""Exact arithmetic and numerical upper-bound checks for anisotropic Wilson lemma.
No simulation of isotropic 4D Yang-Mills is performed.
"""
from fractions import Fraction as F
from math import log, log10, log1p, exp, expm1
from scipy.special import ive

# e > 8/3 from a finite Taylor sum. Uniform bound for T >= 1012.
assert sum(F(1,1 if k<2 else __import__('math').factorial(k)) for k in range(5)) > F(8,3)
certificate = 672*31**6*F(3,8)**41
assert certificate < F(1,4097)
assert F(1,4097)-F(1,28390) == F(1429,6841990)
print('Exact rational uniform bound:',float(certificate))
print('T | temporal b | upper spatial s | log10 pressure bound | log10 curvature bound')
for T in (1012, 2048, 4096, 16384):
    b=log(T); P=24*T**3
    r=2*b/(2*b+3)
    assert ive(2,b)/ive(1,b) <= r
    logq=-3*T/(2*b+3)
    s=3/(4*P*(2*b+3))
    logpsi=(log(672*T**3)+logq/2)/log(10)
    # D <= 14 P exp(logq); A <= (1+r^4)/(4*(1-r^4)).
    A=(1+r**4)/(4*(1-r**4))
    logcurv=(log(2*T*P*(2*A*(1+14*P)+3*T*14*P))+logq)/log(10)
    print(f'{T:5} | {b:.6f} | {s:.6e} | {logpsi:.3f} | {logcurv:.3f}')

# Exact base certificate for the independent temporal Ising-chain countermodel.
assert F(16*1012**3,3**1012) < F(1,28390)
assert F(1013,1012)**3/3 < 1
print('Ising countermodel: exact strong-coupling bound verified for T>=1012.')
print('Tuned pressure per spatial site tends to',2*log1p(exp(-2))-log1p(exp(-4)))
