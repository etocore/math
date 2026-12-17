"""Exact coefficient and kick checks for the adaptive gate (stdlib only)."""
from fractions import Fraction as F


def check():
    c = [F(k,32) for k in (10,-15,6,-1)]
    # Endpoint zeros of b, b'' and b''''. Odd derivatives vanish by symmetry.
    assert all(sum(v*i**k for i,v in enumerate(c))==0 for k in (0,2,4))
    def inner(a,b):
        return a[0]*b[0]+sum(x*y/2 for x,y in zip(a[1:],b[1:]))
    moment = [inner(c,[v*i**(2*k) for i,v in enumerate(c)]) for k in range(3)]
    assert moment==[F(231,1024),F(189,1024),F(441,1024)]
    # Dimensionless frequency d=nu/(2*pi). Clear the scale in h and df.
    for j in range(10):
        d = F(j,7)
        h = [v*(d*d-i*i) for i,v in enumerate(c)]
        df = [v*(4*d**3-4*d*i*i) for i,v in enumerate(c)]
        assert df==[4*d*v for v in h]
        assert inner(h,h)==moment[2]-2*d*d*moment[1]+d**4*moment[0]
    # Independent action partitions and displacement kick bookkeeping.
    for j in range(-20,21):
        t = F(j,10)
        a,b = (1-t*t)/(1+t*t),2*t/(1+t*t)
        assert a*a+b*b==1 and a*(-b)+b*a==0
        # x is the projection of the unknown bath onto the reference.
        x,S = t,F(4)
        assert 2*x-2*(x-S/2)-S == 0
        assert 2*(x+S/2)-2*x-S == 0
    print('Calibration: endpoint zeros, moments, complementary drives and kicks passed')


if __name__=='__main__':
    check()
