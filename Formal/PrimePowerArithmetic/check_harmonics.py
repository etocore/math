"""Integer implementation, exact rational bounds and exhaustive inverse test."""
from fractions import Fraction as F
from check_resonance import P, M, LIMIT, HALF, ERRORS, W, word

B = tuple((M//p+p//2)%p-p//2 for p in P)


def selector(y, bias=0):
    # u/M turns. No error centers or table of received words.
    u = (sum(w*r for w,r in zip(W,y))-HALF+bias) % M
    for i,(p,b) in enumerate(zip(P,B)):
        k = (p*u+M//2)//M
        if abs(p*u-k*M) <= 7000*p:
            return i,(b*k)%p  # all candidates here are zero on clean input
    return 0,0


def toggle(y,record):
    i,d = selector(y)
    return record ^ (sum(p-1 for p in P[:i])+d if d else 0)


def move(y,record,direction):
    a = list(y)
    if 1 <= record <= 68:
        for i,p in enumerate(P):
            if record < p:
                a[i] = (a[i]+direction*record)%p
                break
            record -= p-1
    return tuple(a)


def repair(y,record):
    r = toggle(y,record)
    return move(y,r,-1),r


def undo(z,record):
    y = move(z,record,1)
    return y,toggle(y,record)


def bounds():
    # See Harmonics.md for the inequalities linking these rational constants.
    u = F(14000*17*19,M)
    pi_upper = F(22,7)
    assert u/(1-(pi_upper/34)**2/6) < F(94,100)
    assert (2-u)*(1-(pi_upper/17)**2/6) > F(106,100)
    assert F(94,100)**64 < F(2,100)
    assert 1/(1+F(106,100)**64) < F(24,1000)
    assert 2*pi_upper*19*7000/M < F(173,1000)
    x = F(173,1000)
    local = x**3/12+x**2/8
    assert local + F(4,100) < F(52,1000)
    assert F(212,100)*F(24,1000) < F(52,1000)
    assert F(3,19)-(pi_upper/19)**3/6 > F(52,1000)
    assert all(2*abs(b)<p and (b*(w//(M//p)))%p==1 for p,b,w in zip(P,B,W))


def main():
    bounds()
    count = 0
    for n in range(LIMIT+1):
        clean = word(n)
        for j,(i,d) in enumerate(ERRORS):
            y = list(clean)
            y[i] = (y[i]+d)%P[i]
            y = tuple(y)
            z = repair(y,0)
            assert z == (clean,j)
            assert undo(*z) == (y,0)
            if n in (0,LIMIT):
                for bias in (-1540,1540):
                    assert selector(y,bias) == (i,d)
            count += 1
    for r in range(128):
        for n in (0,105,10920,M-1):
            y = word(n)
            assert undo(*repair(y,r)) == (y,r)
    assert count == 753549
    # As before, a double fault can imitate a different single-fault word.
    bad = (0,0,0,0,0,16,15)
    assert repair(bad,0)[0] == word(1155)
    assert undo(*repair(bad,0)) == (bad,0)
    print("Harmonics passed.",count,"exact corrections and inversions; rational bounds passed.")


if __name__ == "__main__":
    main()
