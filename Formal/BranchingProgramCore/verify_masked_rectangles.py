"""Exhaustive small affine rectangle and signed-answer cancellation tests.

These tests enumerate all binary mixed matrices with one or two rows and
columns, every pair of shore-local Boolean functions, both target values,
every deletion-mask pair, and all assignments on the deleted coordinates.
They supplement, but do not replace, the Lean proof.
"""
from itertools import product

def rank(rows):
    basis = {}
    for x in rows:
        while x:
            j = x.bit_length() - 1
            if j in basis:
                x ^= basis[j]
            else:
                basis[j] = x
                break
    return len(basis)

def max_rectangle(neighbors, width):
    common = [(1 << width) - 1]
    best = 0
    for mask in range(1, 1 << len(neighbors)):
        bit = mask & -mask
        common.append(common[mask ^ bit] & neighbors[bit.bit_length() - 1])
        best = max(best, mask.bit_count() * common[-1].bit_count())
    return best

checks = fibers = strict = 0
for p, q in product((1, 2), repeat=2):
    np, nq = 1 << p, 1 << q
    left, right = range(np), range(nq)
    for matrix in range(1 << (p*q)):
        rows = [(matrix >> (q*i)) & (nq-1) for i in range(p)]
        interaction = [[sum((rows[i]&b).bit_count()
                        for i in range(p) if a >> i & 1) & 1
                        for b in right] for a in left]
        for D, E in product(left, right):
            retained_rank = rank([a & ~E for i,a in enumerate(rows)
                                  if not D >> i & 1])
            cap = 1 << (p+q-D.bit_count()-E.bit_count()-retained_rank)
            total_cap = 1 << (p+q-retained_rank)
            shores = [(tuple(a for a in left if a&D==d),
                       tuple(b for b in right if b&E==e))
                      for d,e in product(left,right) if d&D==d and e&E==e]
            for g,k,c in product(range(1<<np),range(1<<nq),(0,1)):
                total = 0
                for A,B in shores:
                    nbr = [sum(1<<j for j,b in enumerate(B)
                               if ((g>>a&1)^(k>>b&1)^interaction[a][b])==c)
                           for a in A]
                    size = max_rectangle(nbr,len(B))
                    assert size <= cap,(p,q,matrix,D,E,g,k,c,size,cap)
                    total += size
                    fibers += 1
                assert total <= total_cap,(p,q,matrix,D,E,g,k,c,total,total_cap)
                checks += 1
                strict += total < total_cap
assert (fibers, checks, strict) == (691776,139520,134096)
print(f'{fibers} fixed-coordinate rectangle checks, {checks} signed-answer cancellation checks, {strict} strict instances passed.')
