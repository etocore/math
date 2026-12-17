"""Rational checks for Environment.md, including multi-mode phase cancellation."""
from fractions import Fraction as F
from check_chain import layout


def check():
    # Cosine coefficients of sin^4(pi t) at 0, 2pi, 4pi.
    h = [F(3,8),-F(1,2),F(1,8)]
    assert sum(h)==0 and sum(i*i*x for i,x in enumerate(h))==0
    norm = h[0]**2+sum(a*a/2 for a in h[1:])
    gradient = sum((2*i*a)**2/2 for i,a in enumerate(h))
    assert norm==F(35,128) and gradient==F(5,8)
    design = gradient/norm
    assert design==F(16,7)
    # Arbitrary squared frequencies in units of pi^2.
    for w2 in [design,F(1,9),F(3),2*design,F(16)]:
        force = [a*(w2-(2*i)**2)/4 for i,a in enumerate(h)]
        assert sum(force)==0
        integral = h[0]*force[0]+sum(a*b/2 for a,b in zip(h[1:],force[1:]))
        assert integral == (w2-design)*norm/4
        assert (integral==0)==(w2==design)
    # Sensitivity of the normalized forced phase, times pi^2.
    assert (design*norm+gradient)/16==F(5,64)
    gates = layout(9)
    assert len(gates)==68 and sum(op=='swap' for op,_,_ in gates)==32
    # Track bus labels through all positive exchanges, including undo.
    bus = list(range(9))
    elapsed = [0]*8
    for step in (gates,reversed(gates)):
        for op,i,k in step:
            if op=='swap':
                j = i+k
                bus[i],bus[j] = bus[j],bus[i]
            elapsed = [t+1 for t in elapsed]
    assert bus==list(range(9)) and elapsed==[136]*8
    print('Environment: exact pulse moments, phase response and 136 forward slots passed')


if __name__=='__main__':
    check()
