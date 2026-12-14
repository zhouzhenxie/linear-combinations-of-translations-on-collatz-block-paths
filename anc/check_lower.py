"""Check lower.tex constants and the finite union argument on small sets."""
from fractions import Fraction
from itertools import product

assert 2**7 < 3**5 and 3**200 < 2**317
gmax = Fraction(37,40)
assert (6-gmax)/(6+gmax) > Fraction(7328,10000)
assert 6/(6+gmax) > Fraction(8664,10000)
assert 2400*8 == 19200 and 32*8 == 256
tests = 0
for r in product(range(4), repeat=6):
    starts = [i for i,h in enumerate(r) if h]
    if not starts:
        continue
    k = max(starts)
    T = k+r[k]
    union = set()
    for i in starts:
        clipped = min(i+r[i],T)
        assert clipped-i >= min(r[i],r[k])
        union.update(range(i, clipped))
    assert len(union) >= len(starts)-1+r[k]
    tests += 1
print('lower density constants and variable cutoffs', tests)
print('PASS')
