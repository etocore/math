"""Rational enclosure for the ideal Pass D statistic, independent of Node."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial

# Fractional parts of 256 * sigLam, in units of 2^-17.
TAGS = (104571, 65904, 46550, 63880, 1532, 92181, 5394, 61574,
        77776, 126063, 81974, 72564, 126812)
N = 2**17
D = 10**12
PI = F(3141592653589793, 10**15)


def atan_sum(q):
    return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(16))


def ray(k):
    # In increasing vessel order the horizontal angle is const - lambda.
    x = 2*PI*((-k+N//2) % N - N//2)/N
    c = sum((-1)**(i//2)*x**i/factorial(i) for i in range(0, 25, 2))
    s = sum((-1)**(i//2)*x**i/factorial(i) for i in range(1, 25, 2))
    return round(D*c), round(D*s)


def moment_score(points):
    x = sum(a for a, b in points)
    y = sum(b for a, b in points)
    h = sum(a*a-b*b for a, b in points)
    k = sum(2*a*b for a, b in points)
    return F(2*x*y*h - (x*x-y*y)*k, len(points)**3*D**4)


def main():
    # Machin identity with alternating series remainders.
    assert abs(16*atan_sum(5)-4*atan_sum(239)-PI) + F(20, 33*5**33) < F(1,10**15)
    component = F(2,10**15) + F(315,100)**25/factorial(25) + F(1,2*D)
    err = (1+2*component)**4-1
    assert err < F(1,10**10)
    pts = list(map(ray, TAGS))
    score = moment_score(pts)
    assert F(-302642,10**7) < score-err < score+err < F(-302640,10**7)
    assert moment_score([(a,-b) for a,b in pts]) == -score
    assert moment_score([(D,0)]*13) == 0
    # Every reflection of the cyclic tag set would send its first tag to a tag.
    assert all({(TAGS[0]+t-x) % N for x in TAGS} != set(TAGS) for t in TAGS)
    limits = (F(30,1000), F(16,1000), F(3,1000))
    checked = 0
    for lost, limit in enumerate(limits):
        for remaining in combinations(pts, len(pts)-lost):
            assert moment_score(remaining) + err < -limit
            checked += 1
    assert checked == 92
    assert moment_score([p for i,p in enumerate(pts) if i not in (3,8,11)])-err > F(9,1000)
    # Angle error in radians before taking the 256th harmonic.
    assert score+err + 4*256*F(28,10**6) < -F(1,1000)
    print("DistanceFrame passed. Ideal score %.10f, 92 complete/erased cases, "
          "three-loss reversal." % float(score))


if __name__ == "__main__":
    main()
