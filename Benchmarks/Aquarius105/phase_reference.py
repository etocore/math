"""Reversible common-input comparison on a 105-word model, Python 3.10+.

Source models:
https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/lean/Aquarius/TernaryAlgebra.lean#L23-L26
https://github.com/aquariuslab/computer/blob/51f27bfc7b54120299b654bf82c97b37ea8039d6/paper/paper.tex#L540-L547
https://github.com/etocore/math/blob/6bd8b0eda0d29fd9c4767ee1a9e0737f084ce88b/Formal/PrimePowerArithmetic/WeightedIncidence.md

This experiment assumes the child can evaluate the two maps on the same
chosen input before compression. The eight transferred ranks cannot give
this access. It is a classical simulation. No Aquarius or optical hardware.
"""
from collections import Counter
from itertools import product, combinations
from math import cos, gcd, isclose, tau

M = 105
Z = range(M)
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")


def unify(x, y):
    return y if x == 1 else x


def lift(x, y, z, sign=1):
    return (x, y, (z + sign*unify(x, y)) % 3)


def compare(a, b, z, sign=1):
    # At x=1 the forward and inverse lifts add and subtract a trit.
    z = lift(1, a % 3, z, sign)[2]
    z = lift(1, b % 3, z, -sign)[2]
    return a, b, z


def copy_restore(a, b, flag):
    # Start a scratch trit at zero and XOR the test into a separate bit.
    a, b, z = compare(a, b, 0)
    flag ^= int(z != 0)
    a, b, z = compare(a, b, z, -1)
    assert z == 0
    return a, b, flag


def rank(x, y):
    # The image of (t,s) -> (xt+2s,yt+2s) is specified by an arbitrary
    # second output and a difference in (x-y)Z_105. 2 is invertible.
    return M*M // gcd(x-y, M)


def phase_check(q):
    # For uniform independent i,j, encode the two words separately.
    # Offsets of the first two modes are +a and -b. The third has no data.
    # Every pair of phases is uniform. The triad offset is b-a modulo q.
    base = range(q)
    c = [cos(tau*k/q) for k in base]
    for a, b in ((0, 0), (1, 5), (1, 7)):
        phases = [((i+a) % q, (j-b) % q, (i+j) % q) for i,j in product(base, repeat=2)]
        for h, k in combinations(range(3), 2):
            assert len({(r[h],r[k]) for r in phases}) == q*q
        score = 4*sum(c[i]*c[j]*c[k] for i,j,k in phases)/(q*q)
        assert isclose(score, c[(b-a)%q], abs_tol=1e-11)
    # Opposite differences give the same cosine and the same image size.
    scores = [(cos(tau*d/q), q*q//gcd(q,d)) for d in range(q//2+1)]
    gap = min(abs(a-b) for a,r in scores for b,s in scores if r != s)
    print(f"Phase grid {q}: smallest normalized gap between distinct ranks {gap:.9f}")


def main():
    for a,b in product(Z, repeat=2):
        for z in range(3):
            assert compare(*compare(a,b,z), sign=-1) == (a,b,z)
        for flag in (0,1):
            assert copy_restore(*copy_restore(a,b,flag)) == (a,b,flag)
    for x,y in product((1,5), repeat=2):
        images = {((x*t+2*s)%M,(y*t+2*s)%M) for t,s in product(Z, repeat=2)}
        assert len(images) == rank(x,y)
        trials = [((x+2*s)%M,(y+2*s)%M) for s in Z]  # fixed t=1
        assert Counter(a for a,b in trials) == Counter(b for a,b in trials) == Counter(Z)
        assert all(copy_restore(a,b,0) == (a,b,int(x != y)) for a,b in trials)
        print(f"{x=}, {y=}: joint rank {len(images)}, all 105 masks correct")
    missed = 0
    by_flag = {0:set(),1:set()}
    for x,y in product(Z, repeat=2):
        # Common mask cancels for every pair, so use the zero mask.
        bit = copy_restore(x,y,0)[2]
        by_flag[bit].add(rank(x,y))
        missed += int(x != y and not bit)
        # An alternative using more internal access, fully resolved via CRT.
        zero_product = 1
        for p in (3,5,7):
            if x%p == y%p:
                zero_product *= p
        assert M*M//zero_product == rank(x,y)
    print("Ranks compatible with each bit:", {k:sorted(v) for k,v in by_flag.items()})
    print("Unequal pairs invisible to the mod-3 comparison:", missed, "of", M*(M-1))
    assert missed == 3570
    assert rank(1,7) == 3675 and rank(1,1) == 105
    assert rank(1,5) == 11025 and rank(1,11) == 2205
    for q in (3,5,7,105):
        phase_check(q)


if __name__ == "__main__":
    main()
