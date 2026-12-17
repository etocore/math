"""Layout and exact certificates for matched-reference transport. Stdlib."""
from fractions import Fraction as F
from check_chain import Chain


def schedule(n):
    # Tuple fields: operation, initiating site, receiving site, scratch index,
    # direction in time. Each directed link has private scratch until undone.
    g = []

    def edge(i, j, undo=False):
        a = min(i, j) + (n-1 if j < i else 0)
        if undo:
            g.extend([('send', i, j, a, -1), ('init', i, j, a, -1)])
        else:
            g.extend([('init', i, j, a, 1), ('send', i, j, a, 1)])

    for i in range(n):
        g.append(('load', i, i, 0, 1))
        if i+1 < n:
            edge(i, i+1)
    for i in reversed(range(1, n)):
        edge(i, i-1)
    for i in range(n):
        g.append(('mark', i, i, 0, 1))
        if i+1 < n:
            edge(i+1, i, True)
    for i in reversed(range(n)):
        g.extend([('load', i, i, 0, -1), ('repair', i, i, 0, 1)])
        if i:
            edge(i-1, i, True)
    assert all(abs(x[1]-y[1]) <= 1 for x,y in zip(g,g[1:]))
    return g


def check():
    # In normalized difference-mode coordinates the growth exponent is
    # at most A. Bound exp(A) by 1/(1-A) without floating point.
    A = 2*F(22,7)*F(5,4)*F(1,40)/F(3,2)
    assert F(13,20) - A/(2*(1-A)) > F(1,2)
    # Nominal receiver is bounded below via cos(t) >= 1 - t^2/2.
    assert 1-((F(22,35))**2 + F(33,35)**2)/4 > F(13,20)
    c = Chain(2)
    # Path gain error for at most eight hops and half-turn local inputs.
    eta = F(26,10**9)
    assert 18*c.M*eta*(1+eta)**7 < 1540
    # Worst-case differential detuning <= 2 parts in 10^9.
    assert 2*F(22,7)*F(5,4)*F(2,10**9)/(1-A) < eta
    # Reciprocal averaging gives a quadratic bound when roles are exchanged.
    C = F(22,7)*F(5,4)/(1-A)
    assert 2*(C*F(25,10**6))**2 < eta
    # Check all basis columns of the linear transfer before nonlinear marking.
    n = c.n
    g = schedule(n)
    assert len(g) == 100
    for b in range(n):
        v = [int(i==b) for i in range(n)]
        L, R, saved = [0]*n, [0]*n, {}
        for op,i,j,a,k in g:
            side = L if i<j else R
            if op=='load':
                L[i] += k*v[i]
                R[i] += k*v[i]
            elif op=='init':
                if k==1:
                    assert a not in saved
                    saved[a] = side[i]
                else:
                    assert saved.pop(a)==side[i]
            elif op=='send':
                # Arbitrary nonzero receiver vectors, distinct on each edge.
                x,y = F(3+a,5),F(1-a,7)
                s,t = saved[a]*x,saved[a]*y
                side[j] += k*(s*x+t*y)/(x*x+y*y)
            elif op=='mark':
                assert L[i]+R[i]-v[i]==1
        assert not saved and not any(L+R)
    print('Reference: 100 operations, 9 basis columns, gain and guard bounds passed')


if __name__=='__main__':
    check()
