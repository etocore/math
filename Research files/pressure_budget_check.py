"""Exact rational arithmetic only. No simulation or Wilson pressure proof."""
from fractions import Fraction as Q

original = Q(1,4097)-Q(1,28390)
relaxed = Q(1,2082)-Q(1,28390)
assert original == Q(1429,6841990)
assert relaxed == Q(6577,14776995)
assert relaxed/96 == Q(6577,1418591520)
d = Q(1,4161)
assert 1-Q(1,2082) > (1+d*d)/(1+d)**2

# For 0 <= z < 3, exp(z)-1 <= z+z^2/(2(1-z/3)),
# by bounding the factorial Taylor tail by a geometric series.
def upper_step(x):
    z = 64*x
    assert 0 <= z < 3
    return (z+z*z/(2*(1-z/3)))**2

M = 10**12
values = [240244233,240077822,239742786,239068977,237716757,
          235014827,229662931,219246697,199676592,165413205,113266637]
x = d
for i,k in enumerate(values,1):
    y = Q(k,M)
    assert upper_step(x) <= y
    x = y
    print(f'Iteration {i}: X <= {float(x):.12f}')
assert x < Q(1,8192)
print('All exact rational certificates passed.')
print('Budget multiplier:', float(relaxed/original))
