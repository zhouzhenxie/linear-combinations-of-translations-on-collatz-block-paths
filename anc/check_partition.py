"""Deterministic finite stress tests for the partition step of copycost.tex.

Marked intervals model just the combinatorial inheritance of a property under
subwords. No number-theoretic assertion is deduced from the tests.
"""
from itertools import pairwise, product
from random import Random

def check(word, comparisons, marked, step):
    n = len(word)
    targets = []
    lost_bound = 0
    original = set()
    for left, right, shift in comparisons:
        assert 0 < shift <= left < right <= n
        mismatch = [j for j in range(left,right) if word[j] != word[j-shift]]
        original.update(range(left,right))
        d = ((step+shift-1)//shift)*shift
        lost_bound += len(mismatch)+(len(mismatch)+1)*(d-shift)
        for x,y in pairwise([left-1,*mismatch,right]):
            a = x+1 + d-shift
            if a < y:
                assert word[a:y] == word[a-d:y-d]
                targets.append((a,y,d))
    retained = {j for a,b,d in targets for j in range(a,b)}
    assert len(original-retained) <= lost_bound
    cuts = {0,n}
    for a,b in marked:
        cuts.update((a,b))
    for a,b,d in targets:
        cuts.update((a,b))
    for j in range(n):
        if j in cuts:
            cuts.update(j+d for a,b,d in targets if j+d <= n)
    atoms = list(pairwise(sorted(cuts)))
    terminal = {}
    for a,b in atoms:
        x,y = a,b
        while x in retained:
            assert all(j in retained for j in range(x,y))
            d = next(d for lo,hi,d in targets if lo<=x<y<=hi)
            x -= d
            y -= d
            assert not any(x<t<y for t in cuts)
            assert x>=0 and word[x:y] == word[a:b]
        assert not any(j in retained for j in range(x,y))
        terminal[a,b] = (x,y)
    fine = sorted(cuts | {v for pair in terminal.values() for v in pair})
    reps = {(a,b) for a,b in pairwise(fine) if a not in retained}
    partition = []
    for (a,b),(x,y) in terminal.items():
        for i,j in pairwise(t for t in fine if x<=t<=y):
            assert (i,j) in reps
            assert word[i:j] == word[i+a-x:j+a-x]
            partition.extend(range(i+a-x,j+a-x))
    assert partition == list(range(n))
    special = {j for a,b in marked for j in range(a,b)}
    assert all(not (a in special) or any(lo<=a<b<=hi for lo,hi in marked) for a,b in reps)
    ordinary = {word[a:b] for a,b in reps if a not in special}
    assert sum(len(w) for w in ordinary) <= n-len(special | original)+lost_bound
    return max((a-x for (a,b),(x,y) in terminal.items()),default=0)

def main():
    rng = Random(430216)
    tests = 0
    max_shift = 0
    for n in range(2,11):
        for w in product((0,1),repeat=n):
            for rep in range(3):
                comparisons = [(1,n,1)]
                for _ in range(3):
                    a,b = sorted(rng.sample(range(1,n+1),2))
                    comparisons.append((a,b,rng.randint(1,a)))
                marked = [sorted(rng.sample(range(n+1),2)) for _ in range(rep)]
                max_shift = max(max_shift,check(w,comparisons,marked,rep+1))
                tests += 1
    for n in (40,71,100):
        for period in range(1,6):
            base = [rng.randrange(2) for _ in range(period)]
            w = tuple(base[i%period] for i in range(n))
            for step in (1,n//9,n//4):
                max_shift = max(max_shift,check(w,[(period,n,period),(5,n-5,5)],[(2,n//2)],step))
                tests += 1
    print(tests, 'partition stress tests passed, largest total backward shift', max_shift)

if __name__ == '__main__':
    main()
