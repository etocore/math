"""Independent controls. The upstream FP32 replay is in replay_pass_d.mjs."""
from itertools import product
from math import gcd, pi, sin, cos, sqrt


def det(p, q):
    return p[0]*q[1] - p[1]*q[0]


def flip(p):
    return p[0], -p[1]


def cycle(q):
    return [(cos(2*pi*x/q), sin(2*pi*x/q)) for x in range(q)]


def static_control():
    # Choose zero poloidal phase and initial azimuth on the radial axis.
    # Reflection in that axis maps the unsigned-height cloud to itself.
    for n in range(12, 17):
        phases = {((n*t) % 900, 6*t % 900) for t in range(900)}
        assert {((-p) % 900, (-a) % 900) for p, a in phases} == phases
        folded = {(min(p, 900-p), a) for p, a in phases}
        assert {(p, (-a) % 900) for p, a in folded} == folded
        # The same reflection with signed height now changes the observation.
        assert {(p, (-a) % 900) for p, a in phases} != phases
        # Check the chord filter uniformly for every time offset.
        for t in range(900):
            h = 2*abs(sin(pi*6*t/900))
            residue = n*t % 900
            turns = min(residue, 900-residue) / 900
            period = 900 // gcd(n, 6)
            near = t % period in (1, period-1)
            if .02 < h < .06:
                if near:
                    assert turns == n/900
                    assert 2*sqrt(.955)*.08 < .20
                else:
                    assert turns >= 1/6 - 16/900
                    lower = 2*sqrt(.045) * (72/n) * turns
                    assert lower > .28
                    assert 2*sin(.28/2) > .20
            else:
                assert not near


def ring_control(q):
    c = cycle(q)
    # Use a non-axis-aligned pair with opposite azimuth and poloidal senses.
    p, r, m, n = (3, 4), (4, 3), (5, 2), (2, 5)
    def selected(points, a, b, u, v, i):
        score = det(a, b) * det(u, v)
        candidates = [(i-1) % q, (i+1) % q]
        return [j for j in candidates if score*det(points[i], points[j]) > 0]
    reflected = list(map(flip, c))
    for i in range(q):
        result = [(i-1) % q]
        assert selected(c, p, r, m, n, i) == result
        assert selected(c, r, p, n, m, i) == result
        assert selected(reflected, flip(p), flip(r), m, n, i) == result
        assert selected(c, p, r, flip(m), flip(n), i) == [(i+1) % q]
        assert not selected(c, p, p, m, n, i)
    for x, y in product(range(q), repeat=2):
        assert (-((-x)+(-y))) % q == (x+y) % q
        assert (-((-x)*(-y))) % q == (-x*y) % q
    assert 1 % q != (-1) % q


def split_control():
    # The eight possible choices of local signs all preserve addition.
    # Only two preserve the diagonal unordered unit displacement.
    roots = [s for s in range(105) if s*s % 105 == 1]
    assert len(roots) == 8
    assert {s for s in roots if s in (1, 104)} == {1, 104}
    tables = set()
    for s in roots:
        table = bytearray()
        for x, y in product(range(105), repeat=2):
            a, b = s*x % 105, s*y % 105
            assert s*(a+b) % 105 == (x+y) % 105
            table.append(s*a*b % 105)
        tables.add(bytes(table))
    assert len(tables) == 8


if __name__ == "__main__":
    static_control()
    for q in (3, 4, 5, 7, 12, 105):
        ring_control(q)
    split_control()
    print("Orientation passed. 4500 offsets, 6 rings, 8 CRT signs, unsigned control.")
